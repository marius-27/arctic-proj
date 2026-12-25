"""Freshwater content (FWC) of the Beaufort Gyre from TOPAZ profiles (H4).

FWC is a volume, not a salinity, and is never compared numerically with
SSS. For each water column (protocol sections 7 and 8):

    FWC = integral of (S_REF - S(z)) / S_REF dz,  in metres of freshwater,

from the surface down to the depth where S first reaches S_REF = 34.8.
Salinity is linear between model levels, so each layer is integrated
exactly by the trapezoidal rule and the last one stops at the interpolated
crossing. Columns that never reach S_REF are integrated down to their
deepest valid level; their share of the volume is reported separately.

Columns are integrated on the TOPAZ grid, then moved to the common grid by
conservative averaging. The regional volume is the sum over the region's
cells of FWC x cell area x valid fraction: nothing is extrapolated to
places without a profile, and the area covered is reported.

Run ``uv run python -m arctic_proj.freshwater.fwc`` after ``arctic_proj.data.download
topaz`` and ``arctic_proj.data.grid`` to write ``fwc_monthly_common.nc`` and
``fwc_regional_monthly.csv``.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
from tqdm.auto import tqdm

from arctic_proj.data.download import DEFAULT_RAW_DIR, TOPAZ_SALINITY
from arctic_proj.data.grid import (
    COMMON_GRID,
    DEFAULT_PROCESSED_DIR,
    Grid,
    month_start_calendar,
    regrid_conservative,
    require_same_grid,
)
from arctic_proj.freshwater.topaz import S_REF, check_profiles

KM_PER_M = 1e-3
SALINITY_UNITS = ("1e-3", "0.001", ".001")
"""Spellings of the practical salinity scale used by Copernicus files."""

MONTHS_PER_READ = 12


def column_fwc(so: xr.DataArray, s_ref: float = S_REF) -> xr.Dataset:
    """Freshwater content of every column (m) and whether it reaches ``s_ref``.

    Columns without any valid level (land) give NaN. A missing level above
    a valid one is refused: skipping it would silently lose freshwater.
    Salinity must be on the same scale as ``s_ref``, so any other stated
    unit is refused too.
    """
    units = so.attrs.get("units")
    if units not in SALINITY_UNITS:
        raise ValueError(f"Salinity units {units!r}, expected one of {SALINITY_UNITS}")
    so = check_profiles(so).transpose(..., "depth")
    s = so.values.astype(float)
    dz = np.diff(so["depth"].values.astype(float))

    valid = np.isfinite(s)
    if np.any(~valid[..., :-1] & valid[..., 1:]):
        raise ValueError("Profile with a missing level above a valid one")

    f = (s_ref - s) / s_ref
    reached = np.logical_or.accumulate(valid & (s >= s_ref), axis=-1)
    upper, lower = f[..., :-1], f[..., 1:]
    whole = valid[..., 1:] & ~reached[..., 1:]
    crossing = ~reached[..., :-1] & reached[..., 1:]

    with np.errstate(divide="ignore", invalid="ignore"):
        # In the crossing layer f falls from upper > 0 to 0 part of the way.
        part = upper / (upper - lower)
        layers = np.where(whole, dz * (upper + lower) / 2, 0.0)
        layers = np.where(crossing, dz * part * upper / 2, layers)

    has_profile = valid[..., 0]
    dims = so.dims[:-1]
    coords = {d: so[d] for d in dims}
    fwc = np.where(has_profile, layers.sum(axis=-1), np.nan)
    return xr.Dataset(
        {
            "fwc": (
                dims,
                fwc,
                {
                    "units": "m",
                    "long_name": f"Freshwater content relative to S = {s_ref}",
                },
            ),
            "reaches_ref": (dims, reached[..., -1]),
        },
        coords=coords,
    )


def common_grid_fwc(so: xr.DataArray, grid: Grid = COMMON_GRID) -> xr.Dataset:
    """Column FWC averaged on the common grid.

    ``fwc_incomplete`` is the part of ``fwc`` that comes from columns that
    never reach S_REF; ``incomplete_fraction`` is their share of the valid
    area of the cell.
    """
    columns = column_fwc(so)
    fwc, reaches = columns["fwc"], columns["reaches_ref"]
    valid = fwc.notnull()
    incomplete = xr.where(reaches, 0.0, fwc).where(valid)
    share = (~reaches).astype(float).where(valid)
    out = regrid_conservative(fwc, grid)
    out["fwc_incomplete"] = regrid_conservative(
        incomplete.rename("fwc_incomplete"), grid
    )["fwc_incomplete"]
    out["incomplete_fraction"] = regrid_conservative(
        share.rename("incomplete_fraction"), grid
    )["incomplete_fraction"]
    out["fwc_incomplete"].attrs = {"units": "m"}
    out["incomplete_fraction"].attrs = {"units": "1"}
    return out


def regional_volume(fields: xr.Dataset, region: xr.Dataset) -> pd.DataFrame:
    """Monthly regional freshwater volume (km3), one row per month."""
    require_same_grid(fields, region)
    space = ("latitude", "longitude")
    mask = region["region_mask"].astype(bool)
    area = (region["cell_area"] * fields["fwc_valid_fraction"]).where(mask, 0.0)
    covered = area.sum(space)
    region_area = region["cell_area"].where(mask, 0.0).sum(space)

    def volume(name: str) -> xr.DataArray:
        # metres of freshwater x km2 -> km3
        return (fields[name] * KM_PER_M * area).sum(space)

    total = volume("fwc")
    table = xr.Dataset(
        {
            "fwc_km3": total,
            "mean_fwc_m": total / covered / KM_PER_M,
            "covered_area_km2": covered,
            "covered_share": covered / region_area,
            "incomplete_km3": volume("fwc_incomplete"),
            "incomplete_area_share": (fields["incomplete_fraction"] * area).sum(space)
            / covered,
        }
    )
    return table.to_dataframe().reset_index()


def build_fwc(ds: xr.Dataset, progress: bool = False) -> xr.Dataset:
    """Common-grid FWC of a TOPAZ file, read one year at a time."""
    starts = range(0, ds.sizes["time"], MONTHS_PER_READ)
    parts = [
        common_grid_fwc(ds["so"].isel(time=slice(i, i + MONTHS_PER_READ)).load())
        for i in tqdm(starts, desc="FWC", unit="year", disable=not progress)
    ]
    return month_start_calendar(xr.concat(parts, dim="time"))


def main(raw: Path = DEFAULT_RAW_DIR, processed: Path = DEFAULT_PROCESSED_DIR) -> None:
    path = raw / TOPAZ_SALINITY.filename()
    if not path.exists():
        raise SystemExit(
            f"{path} not found; run: uv run python -m arctic_proj.data.download topaz"
        )
    with xr.open_dataset(path) as ds:
        fields = build_fwc(ds, progress=True)
    with xr.open_dataset(processed / "region_common.nc") as region:
        table = regional_volume(fields, region.load())

    encoding = {
        v: {"zlib": True, "complevel": 1, "dtype": "float32"} for v in fields.data_vars
    }
    target = processed / "fwc_monthly_common.nc"
    partial = target.with_name(target.stem + ".partial.nc")
    fields.to_netcdf(partial, engine="h5netcdf", encoding=encoding)
    partial.replace(target)
    table.to_csv(processed / "fwc_regional_monthly.csv", index=False)

    print(f"TOPAZ freshwater content relative to S = {S_REF} (model, not observed)")
    print(f"Region covered: at least {table['covered_share'].min():.1%}")
    print("year  mean km3   min km3   max km3  mean m  incomplete columns")
    for year, g in table.groupby(table["time"].dt.year):
        share = g["incomplete_km3"].sum() / g["fwc_km3"].sum()
        print(
            f"{year}  {g['fwc_km3'].mean():8.0f}  {g['fwc_km3'].min():8.0f}"
            f"  {g['fwc_km3'].max():8.0f}  {g['mean_fwc_m'].mean():6.2f}"
            f"  {share:6.1%} of volume"
        )
    print(f"Files written to {processed}")


if __name__ == "__main__":
    main()
