"""Common grid and calendar for SSS, sea ice and the region mask.

Common grid: 0.25 deg latitude x 1 deg longitude over the Beaufort box
(70-81 N, 130-170 W), 44 x 40 cells, about 28 x 29 km at 75 N. It is not
finer than any source (the sea ice records have a native resolution of
about 25 km), so regridding never presents interpolation as added
resolution, and its edges coincide with SSS cell edges.

Fields are moved onto it by conservative (area-weighted) averaging: each
common cell gets the mean of the source cells it overlaps, weighted by the
overlap area, ignoring missing values. The fraction of the cell covered by
valid source data is kept alongside, so coverage can be reported and
thresholded later.

Calendar: daily sea ice steps are labelled by their date (the CDR is
stamped at 12:00, the ICDR at 00:00); monthly fields are labelled by the
first day of the month.

Run ``uv run python -m arctic_proj.data.grid`` to write the common-grid files to
``data/processed/``. The raw files in ``data/raw/`` are left untouched.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
from tqdm.auto import tqdm

from arctic_proj.data.continuity import (
    SSS_END,
    find_breaks,
    usable_record,
    yearly_changes,
)
from arctic_proj.data.domain import BEAUFORT_GYRE, Region, box_mask, wrap_longitude
from arctic_proj.data.download import (
    BATHYMETRY,
    BEAUFORT_BBOX,
    DEFAULT_RAW_DIR,
    SEA_ICE_MAIN,
    SSS_MONTHLY,
)
from arctic_proj.data.quality import decode_sss

EARTH_RADIUS_KM = 6371.0
DEFAULT_PROCESSED_DIR = Path("data/processed")
MAJORITY = 0.5
"""A common cell belongs to the region if more than half of its area does."""


def regular_edges(start: float, stop: float, step: float) -> np.ndarray:
    """Cell edges from ``start`` to ``stop`` in steps of ``step``."""
    n = (stop - start) / step
    if n <= 0 or not np.isclose(n, round(n)):
        raise ValueError(f"{start}..{stop} is not a whole number of {step} steps")
    return start + step * np.arange(round(n) + 1)


@dataclass(frozen=True, eq=False)
class Grid:
    """A regular latitude/longitude grid defined by its cell edges (degrees)."""

    lat_edges: np.ndarray
    lon_edges: np.ndarray

    def __post_init__(self) -> None:
        for name in ("lat_edges", "lon_edges"):
            edges = getattr(self, name)
            if len(edges) < 2 or not np.all(np.diff(edges) > 0):
                raise ValueError(f"{name} must be increasing, with 2 or more values")

    @property
    def lat(self) -> np.ndarray:
        return (self.lat_edges[:-1] + self.lat_edges[1:]) / 2

    @property
    def lon(self) -> np.ndarray:
        return (self.lon_edges[:-1] + self.lon_edges[1:]) / 2

    @property
    def shape(self) -> tuple[int, int]:
        return len(self.lat), len(self.lon)

    def cell_area_km2(self) -> xr.DataArray:
        """True cell areas on a sphere of radius EARTH_RADIUS_KM."""
        d_sin = np.diff(np.sin(np.deg2rad(self.lat_edges)))
        d_lon = np.deg2rad(np.diff(self.lon_edges))
        area = EARTH_RADIUS_KM**2 * np.outer(d_sin, d_lon)
        return xr.DataArray(
            area,
            dims=("latitude", "longitude"),
            coords={"latitude": self.lat, "longitude": self.lon},
            name="cell_area",
            attrs={"units": "km2", "long_name": "Cell area"},
        )


COMMON_GRID = Grid(
    lat_edges=regular_edges(BEAUFORT_BBOX.min_lat, BEAUFORT_BBOX.max_lat, 0.25),
    lon_edges=regular_edges(BEAUFORT_BBOX.min_lon, BEAUFORT_BBOX.max_lon, 1.0),
)


def centres_to_edges(centres: np.ndarray) -> np.ndarray:
    """Cell edges of a regular, increasing coordinate given its centres."""
    c = np.asarray(centres, dtype=float)
    if c.size < 2:
        raise ValueError("Need at least two coordinate values")
    step = (c[-1] - c[0]) / (c.size - 1)
    # Coordinates stored as float32 deviate from a regular step by up to
    # about 1e-4 of the step; anything beyond 1e-3 is a real irregularity.
    if step <= 0 or not np.allclose(np.diff(c), step, rtol=0, atol=1e-3 * step):
        raise ValueError("Coordinate values must be regular and increasing")
    return np.concatenate([c - step / 2, [c[-1] + step / 2]])


def overlap_weights(src_edges: np.ndarray, dst_edges: np.ndarray) -> np.ndarray:
    """Overlap length between each destination and source interval.

    Returns an array of shape (n_dst, n_src).
    """
    lo = np.maximum(dst_edges[:-1, None], src_edges[None, :-1])
    hi = np.minimum(dst_edges[1:, None], src_edges[None, 1:])
    return np.clip(hi - lo, 0.0, None)


def _sin(degrees: np.ndarray) -> np.ndarray:
    # Area between two parallels is proportional to the difference of the
    # sines of their latitudes.
    return np.sin(np.deg2rad(degrees))


def regrid_conservative(
    da: xr.DataArray,
    grid: Grid = COMMON_GRID,
    chunk: int = 366,
    progress: bool = False,
) -> xr.Dataset:
    """Area-weighted mean of ``da`` on ``grid``, with its valid fraction.

    ``da`` must have regular ``latitude`` and ``longitude`` coordinates (any
    order, longitudes in -180..180 or 0..360). Missing values are ignored.
    The result holds ``<name>`` (the mean, NaN where no valid data overlaps
    the cell) and ``<name>_valid_fraction`` (share of the cell's area
    covered by valid source data, 0 to 1). Other dimensions, such as time,
    are processed ``chunk`` steps at a time.
    """
    name = da.name or "value"
    da = da.assign_coords(longitude=wrap_longitude(da["longitude"]))
    da = da.sortby("latitude").sortby("longitude")
    other = [d for d in da.dims if d not in ("latitude", "longitude")]
    da = da.transpose(*other, "latitude", "longitude")

    w_lat = overlap_weights(
        _sin(centres_to_edges(da["latitude"].values)), _sin(grid.lat_edges)
    )
    w_lon = overlap_weights(centres_to_edges(da["longitude"].values), grid.lon_edges)
    cell_size = np.outer(np.diff(_sin(grid.lat_edges)), np.diff(grid.lon_edges))

    def apply(block: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        valid = np.isfinite(block)
        total = w_lat @ np.where(valid, block, 0.0) @ w_lon.T
        covered = w_lat @ valid.astype(float) @ w_lon.T
        with np.errstate(invalid="ignore", divide="ignore"):
            mean = np.where(covered > 0, total / covered, np.nan)
        return mean, covered / cell_size

    if other:
        n = da.sizes[other[0]]
        starts = range(0, n, chunk)
        parts = [
            apply(da.isel({other[0]: slice(s, s + chunk)}).values.astype(float))
            for s in tqdm(starts, desc=f"Regrid {name}", disable=not progress)
        ]
        mean = np.concatenate([p[0] for p in parts])
        fraction = np.concatenate([p[1] for p in parts])
    else:
        mean, fraction = apply(da.values.astype(float))

    dims = (*other, "latitude", "longitude")
    coords = {d: da[d].values for d in other}
    coords.update(latitude=grid.lat, longitude=grid.lon)
    return xr.Dataset(
        {
            name: (dims, mean, dict(da.attrs)),
            f"{name}_valid_fraction": (
                dims,
                fraction,
                {"units": "1", "long_name": f"Area fraction of cell with valid {name}"},
            ),
        },
        coords=coords,
    )


def common_region(
    depth: xr.DataArray, region: Region = BEAUFORT_GYRE, grid: Grid = COMMON_GRID
) -> xr.Dataset:
    """Cell areas, ocean and deep-water fractions and the region mask.

    A common cell is in the region if its centre lies in the region's box
    and more than MAJORITY of its area is deeper than ``region.min_depth``
    (or is ocean, when the region has no depth limit).
    """
    ocean = depth.notnull().astype(float).rename("ocean")
    ocean_fraction = regrid_conservative(ocean, grid)["ocean"]
    if region.min_depth is None:
        deep_fraction = ocean_fraction
    else:
        deep = (depth > region.min_depth).astype(float).rename("deep")
        deep_fraction = regrid_conservative(deep, grid)["deep"]

    area = grid.cell_area_km2()
    in_box = box_mask(area["latitude"], area["longitude"], region.bbox)
    mask = (in_box & (deep_fraction > MAJORITY)).transpose("latitude", "longitude")
    return xr.Dataset(
        {
            "cell_area": area,
            "ocean_fraction": ocean_fraction.assign_attrs(units="1"),
            "deep_fraction": deep_fraction.assign_attrs(
                units="1",
                long_name=f"Area fraction deeper than {region.min_depth} m",
            ),
            "region_mask": mask.assign_attrs(
                long_name=f"{region.name} on the common grid",
                rule=f"centre in box and deep_fraction > {MAJORITY}",
            ),
        }
    )


def daily_calendar(obj: xr.Dataset | xr.DataArray) -> xr.Dataset | xr.DataArray:
    """Label daily steps by their date, dropping the time of day."""
    days = obj["time"].dt.floor("D")
    if pd.Index(days.values).has_duplicates:
        raise ValueError("Two steps fall on the same day")
    return obj.assign_coords(time=days)


def month_start_calendar(obj: xr.Dataset | xr.DataArray) -> xr.Dataset | xr.DataArray:
    """Label monthly steps by the first day of their month."""
    months = pd.DatetimeIndex(obj["time"].values).to_period("M").to_timestamp()
    if months.has_duplicates:
        raise ValueError("Two steps fall in the same month")
    return obj.assign_coords(time=months)


def monthly_mean(daily: xr.DataArray) -> xr.Dataset:
    """Monthly mean of a daily field and the number of valid days per cell.

    No minimum number of days is imposed here: the threshold is a protocol
    parameter, applied later using ``n_valid_days`` and ``days_in_month``.
    """
    name = daily.name or "value"
    resampled = daily.resample(time="MS")
    mean = resampled.mean(skipna=True)
    n_days = daily.notnull().resample(time="MS").sum().astype("int16")
    days_in_month = mean["time"].dt.days_in_month
    return xr.Dataset(
        {
            name: mean.assign_attrs(daily.attrs),
            "n_valid_days": n_days.assign_attrs(units="1"),
        },
        coords={"days_in_month": days_in_month},
    )


def require_same_grid(*objects: xr.Dataset | xr.DataArray) -> None:
    """Raise if the objects do not share exactly the same latitude/longitude.

    xarray would otherwise combine fields on slightly different grids by
    keeping only the shared cells, silently dropping the rest. Objects
    without latitude/longitude coordinates have no grid to compare.
    """
    grids = [
        xr.Dataset(coords={c: o[c] for c in ("latitude", "longitude") if c in o.coords})
        for o in objects
    ]
    try:
        xr.align(*grids, join="exact")
    except ValueError as error:
        raise ValueError(
            "Fields are not on the same latitude/longitude grid; "
            "regrid them to the common grid first"
        ) from error


def area_weighted_mean(
    field: xr.DataArray,
    area: xr.DataArray,
    mask: xr.DataArray,
    valid_fraction: xr.DataArray,
) -> xr.DataArray:
    """Mean of ``field`` over the masked cells, weighted by valid area.

    Each cell weighs ``area * valid_fraction``: a coastal cell whose mean
    comes from half its area counts for half. With this weighting the
    regional mean on the common grid equals the mean of the source data
    over the same area. Cells with missing values are left out; the result
    is NaN when no masked cell has a value.
    """
    weights = (area * valid_fraction).where(mask & field.notnull())
    total = (field * weights).sum(("latitude", "longitude"), min_count=1)
    return total / weights.sum(("latitude", "longitude"), min_count=1)


def build_sss(path: Path, grid: Grid = COMMON_GRID) -> xr.Dataset:
    """Monthly SSS fields on the common grid, decoded before regridding."""
    with xr.open_dataset(path) as ds:
        ds = decode_sss(ds.squeeze("depth", drop=True))
        parts = [regrid_conservative(ds[v], grid) for v in SSS_MONTHLY.variables]
    return month_start_calendar(xr.merge(parts))


def build_sea_ice(
    paths: list[Path], grid: Grid = COMMON_GRID, progress: bool = True
) -> xr.Dataset:
    """Daily sea ice concentration on the common grid, records joined in order."""
    records = []
    for path in paths:
        with xr.open_dataset(path) as ds:
            parts = [
                regrid_conservative(ds[v], grid, progress=progress)
                for v in ("ice_conc", "total_standard_uncertainty")
            ]
        records.append(daily_calendar(xr.merge(parts)))
    joined = xr.concat(records, dim="time")
    times = pd.DatetimeIndex(joined["time"].values)
    if not times.is_monotonic_increasing or times.has_duplicates:
        raise ValueError("Sea ice records overlap or are out of order")
    return joined


def _write(ds: xr.Dataset, path: Path) -> None:
    encoding = {}
    for v in ds.data_vars:
        if ds[v].dtype.kind == "f":
            # float32 keeps about 7 significant digits, ample for SSS and SIC.
            encoding[v] = {"zlib": True, "complevel": 1, "dtype": "float32"}
        elif ds[v].dtype.kind == "i":
            encoding[v] = {"zlib": True, "complevel": 1}
    partial = path.with_name(path.stem + ".partial.nc")
    ds.to_netcdf(partial, engine="h5netcdf", encoding=encoding)
    partial.replace(path)


def main(
    raw_dir: Path = DEFAULT_RAW_DIR, out_dir: Path = DEFAULT_PROCESSED_DIR
) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    steps = ["region", "sss", "sea ice"]
    with tqdm(total=len(steps), desc="Common grid", unit="step") as bar:
        with xr.open_dataset(raw_dir / BATHYMETRY.filename()) as ds:
            region = common_region(ds["deptho"].load())
        _write(region, out_dir / "region_common.nc")
        bar.update()

        sss = build_sss(raw_dir / SSS_MONTHLY.filename())
        changes = yearly_changes(sss["sos"], region)
        changes.to_csv(out_dir / "sss_continuity.csv")
        _write(usable_record(sss, region), out_dir / "sss_monthly_common.nc")
        bar.update()

        sic = build_sea_ice([raw_dir / r.filename() for r in SEA_ICE_MAIN])
        _write(sic, out_dir / "sic_daily_common.nc")
        _write(monthly_mean(sic["ice_conc"]), out_dir / "sic_monthly_common.nc")
        bar.update()

    print(f"Common grid: {grid_summary(COMMON_GRID)}")
    mask = region["region_mask"]
    print(f"Region cells: {int(mask.sum())} of {mask.size}")
    breaks = [f"{b:%Y-%m}" for b in find_breaks(changes["change"])]
    print(f"SSS used until {SSS_END}; breaks in the full record: {breaks or 'none'}")
    print(f"Files written to {out_dir}")


def grid_summary(grid: Grid) -> str:
    lat_step = grid.lat_edges[1] - grid.lat_edges[0]
    lon_step = grid.lon_edges[1] - grid.lon_edges[0]
    return f"{grid.shape[0]} x {grid.shape[1]} cells of {lat_step:g} x {lon_step:g} deg"


if __name__ == "__main__":
    main()
