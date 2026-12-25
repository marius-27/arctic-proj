"""Area-weighted aggregation: cell areas, regional means and conservation.

Synthetic cases are checked against closed-form results on the sphere. The
last test repeats the check on the real downloaded data; it is skipped
where ``data/`` is absent (as in CI).
"""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from arctic_proj.data.download import SEA_ICE_MAIN, SSS_MONTHLY
from arctic_proj.data.grid import (
    COMMON_GRID,
    EARTH_RADIUS_KM,
    Grid,
    area_weighted_mean,
    centres_to_edges,
    overlap_weights,
    regrid_conservative,
    regular_edges,
)


def on_grid(values, grid: Grid, name="x") -> xr.DataArray:
    values = np.asarray(values, dtype=float)
    dims = ("latitude", "longitude")
    coords = {"latitude": grid.lat, "longitude": grid.lon}
    if values.ndim == 3:
        dims = ("time", *dims)
        coords["time"] = pd.date_range("2010-01-01", periods=values.shape[0], freq="MS")
    return xr.DataArray(values, dims=dims, coords=coords, name=name)


def everywhere(grid: Grid) -> xr.DataArray:
    return xr.ones_like(grid.cell_area_km2(), dtype=bool)


def full_fraction(grid: Grid) -> xr.DataArray:
    return xr.ones_like(grid.cell_area_km2())


def zone_area(lat0, lat1, lon0, lon1) -> float:
    """Exact area of a latitude/longitude box on the sphere (km2)."""
    d_sin = np.sin(np.deg2rad(lat1)) - np.sin(np.deg2rad(lat0))
    return EARTH_RADIUS_KM**2 * np.deg2rad(lon1 - lon0) * d_sin


SSS_GRID = Grid(regular_edges(70.0, 81.0, 0.125), regular_edges(-170.0, -130.0, 0.125))


# --- Cell areas -------------------------------------------------------------------


def test_whole_sphere_area() -> None:
    globe = Grid(regular_edges(-90.0, 90.0, 1.0), regular_edges(-180.0, 180.0, 1.0))

    total = float(globe.cell_area_km2().sum())

    assert total == pytest.approx(4 * np.pi * EARTH_RADIUS_KM**2, rel=1e-12)


def test_common_grid_area_equals_box_area() -> None:
    total = float(COMMON_GRID.cell_area_km2().sum())

    assert total == pytest.approx(zone_area(70, 81, -170, -130), rel=1e-12)
    assert 1.35e6 < total < 1.37e6


def test_finer_grid_has_same_total_area() -> None:
    assert float(SSS_GRID.cell_area_km2().sum()) == pytest.approx(
        float(COMMON_GRID.cell_area_km2().sum()), rel=1e-12
    )


def test_cell_area_shrinks_with_cosine_of_latitude() -> None:
    area = COMMON_GRID.cell_area_km2()[:, 0].values
    ratio = area / area[0]

    expected = np.cos(np.deg2rad(COMMON_GRID.lat)) / np.cos(
        np.deg2rad(COMMON_GRID.lat[0])
    )
    np.testing.assert_allclose(ratio, expected, rtol=1e-4)


# --- Regional means ---------------------------------------------------------------


def mean_latitude(lat0_deg, lat1_deg):
    """Area-weighted mean latitude (radians) between two parallels.

    The integral of phi cos(phi) over the integral of cos(phi).
    """
    a, b = np.deg2rad(lat0_deg), np.deg2rad(lat1_deg)
    return ((b * np.sin(b) + np.cos(b)) - (a * np.sin(a) + np.cos(a))) / (
        np.sin(b) - np.sin(a)
    )


def test_mean_of_latitude_matches_closed_form() -> None:
    # Each cell holds its own exact mean latitude; the area-weighted mean of
    # the cells must then equal the exact mean over the whole box.
    edges = SSS_GRID.lat_edges
    per_cell = mean_latitude(edges[:-1], edges[1:])
    values = np.broadcast_to(per_cell[:, None], SSS_GRID.shape)

    mean = area_weighted_mean(
        on_grid(values, SSS_GRID),
        SSS_GRID.cell_area_km2(),
        everywhere(SSS_GRID),
        full_fraction(SSS_GRID),
    )

    assert mean.item() == pytest.approx(mean_latitude(70.0, 81.0), rel=1e-12)


def test_cell_centre_latitude_is_north_of_cell_mean() -> None:
    # On a sphere the southern part of a cell is larger, so its area-weighted
    # mean latitude lies slightly south of its centre.
    edges = COMMON_GRID.lat_edges
    centre = np.deg2rad(COMMON_GRID.lat)

    assert np.all(mean_latitude(edges[:-1], edges[1:]) < centre)


def test_area_weighting_differs_from_a_plain_mean() -> None:
    # Southern cells are larger, so the weighted mean of latitude lies south
    # of the plain mean (75.5 N).
    values = np.broadcast_to(COMMON_GRID.lat[:, None], COMMON_GRID.shape)

    weighted = area_weighted_mean(
        on_grid(values, COMMON_GRID),
        COMMON_GRID.cell_area_km2(),
        everywhere(COMMON_GRID),
        full_fraction(COMMON_GRID),
    ).item()

    assert weighted < values.mean() - 0.1


def test_mean_is_linear() -> None:
    rng = np.random.default_rng(3)
    x = on_grid(rng.uniform(0, 1, COMMON_GRID.shape), COMMON_GRID)
    area, mask = COMMON_GRID.cell_area_km2(), everywhere(COMMON_GRID)
    fraction = on_grid(rng.uniform(0.2, 1, COMMON_GRID.shape), COMMON_GRID)

    def mean(f):
        return area_weighted_mean(f, area, mask, fraction).item()

    assert mean(3 * x + 2) == pytest.approx(3 * mean(x) + 2, rel=1e-12)


def test_mask_restricts_the_mean_to_its_cells() -> None:
    rng = np.random.default_rng(4)
    x = on_grid(rng.uniform(0, 100, COMMON_GRID.shape), COMMON_GRID)
    area = COMMON_GRID.cell_area_km2()
    mask = area["latitude"] > 78

    mean = area_weighted_mean(x, area, mask, full_fraction(COMMON_GRID)).item()

    north = area["latitude"] > 78
    expected = float((x * area).where(north).sum() / area.where(north).sum())
    assert mean == pytest.approx(expected, rel=1e-12)


def test_cells_with_zero_valid_fraction_do_not_count() -> None:
    x = on_grid(np.full(COMMON_GRID.shape, 10.0), COMMON_GRID)
    x[0, 0] = 1000.0
    fraction = full_fraction(COMMON_GRID).copy()
    fraction[0, 0] = 0.0

    mean = area_weighted_mean(
        x, COMMON_GRID.cell_area_km2(), everywhere(COMMON_GRID), fraction
    )

    assert mean.item() == pytest.approx(10.0)


def test_time_series_reweights_each_step_on_its_own_gaps() -> None:
    values = np.full((2, *COMMON_GRID.shape), 5.0)
    values[0, :22, :] = 1.0  # southern half differs in step 0
    values[1, :22, :] = np.nan  # southern half missing in step 1

    series = area_weighted_mean(
        on_grid(values, COMMON_GRID),
        COMMON_GRID.cell_area_km2(),
        everywhere(COMMON_GRID),
        full_fraction(COMMON_GRID),
    )

    assert series.dims == ("time",)
    assert 1.0 < series[0].item() < 5.0
    assert series[1].item() == pytest.approx(5.0)


def test_dimension_order_does_not_matter() -> None:
    rng = np.random.default_rng(5)
    x = on_grid(rng.uniform(0, 1, COMMON_GRID.shape), COMMON_GRID)
    area, mask, fraction = (
        COMMON_GRID.cell_area_km2(),
        everywhere(COMMON_GRID),
        full_fraction(COMMON_GRID),
    )

    a = area_weighted_mean(x, area, mask, fraction).item()
    b = area_weighted_mean(x.T, area.T, mask.T, fraction.T).item()

    assert a == pytest.approx(b, rel=1e-12)


# --- Conservation across grids ------------------------------------------------------


def test_regional_mean_survives_successive_regridding() -> None:
    # SSS grid -> common grid -> a coarser grid: the mean over the box, with
    # a ragged coastline of missing values, stays the same at every step.
    rng = np.random.default_rng(6)
    values = rng.uniform(22, 34, SSS_GRID.shape)
    lat = SSS_GRID.lat[:, None]
    lon = SSS_GRID.lon[None, :]
    values[lat < 70.3 + 0.02 * (lon + 170)] = np.nan
    coarse = Grid(regular_edges(70.0, 81.0, 2.75), regular_edges(-170.0, -130.0, 10.0))

    src = on_grid(values, SSS_GRID)
    common = regrid_conservative(src, COMMON_GRID)
    coarser = regrid_conservative(
        common["x"].where(common["x_valid_fraction"] > 0), coarse
    )

    def box_mean(field, grid, fraction):
        return area_weighted_mean(
            field, grid.cell_area_km2(), everywhere(grid), fraction
        ).item()

    m0 = box_mean(src, SSS_GRID, full_fraction(SSS_GRID))
    m1 = box_mean(common["x"], COMMON_GRID, common["x_valid_fraction"])
    assert m1 == pytest.approx(m0, rel=1e-10)
    # The second step only sees cell means, not their partial coverage, so
    # it is exact up to how coverage is spread inside coastal cells.
    m2 = box_mean(coarser["x"], coarse, coarser["x_valid_fraction"])
    assert m2 == pytest.approx(m0, abs=0.05)


# --- Real data (skipped when data/ is absent) -----------------------------------------

RAW = Path("data/raw")
PROCESSED = Path("data/processed")
REAL_FILES = [
    RAW / SSS_MONTHLY.filename(),
    RAW / SEA_ICE_MAIN[0].filename(),
    PROCESSED / "sss_monthly_common.nc",
    PROCESSED / "sic_daily_common.nc",
]


def raw_mean_inside_box(da: xr.DataArray) -> float:
    """Mean of raw data over the part of each cell inside the common box."""
    lat_edges = np.sin(np.deg2rad(centres_to_edges(da["latitude"].values)))
    lon_edges = centres_to_edges(da["longitude"].values)
    box_lat = np.sin(np.deg2rad(COMMON_GRID.lat_edges[[0, -1]]))
    box_lon = COMMON_GRID.lon_edges[[0, -1]]
    w = np.outer(
        overlap_weights(lat_edges, box_lat).ravel(),
        overlap_weights(lon_edges, box_lon).ravel(),
    )
    v = da.values
    ok = np.isfinite(v)
    return float((np.where(ok, v, 0) * w).sum() / (ok * w).sum())


@pytest.mark.skipif(
    not all(p.exists() for p in REAL_FILES), reason="downloaded data not present"
)
@pytest.mark.parametrize(
    ("raw_name", "common_name", "variable", "raw_time", "common_time"),
    [
        ("sss", "sss_monthly_common.nc", "sos", "2015-08-01", "2015-08-01"),
        ("sic", "sic_daily_common.nc", "ice_conc", "2010-09-15T12:00", "2010-09-15"),
        ("sic", "sic_daily_common.nc", "ice_conc", "2020-12-31T12:00", "2020-12-31"),
    ],
)
def test_real_box_mean_is_conserved(
    raw_name, common_name, variable, raw_time, common_time
) -> None:
    raw_file = {"sss": REAL_FILES[0], "sic": REAL_FILES[1]}[raw_name]
    with (
        xr.open_dataset(raw_file) as raw,
        xr.open_dataset(PROCESSED / common_name) as c,
    ):
        raw_field = raw[variable].sel(time=raw_time).squeeze(drop=True)
        expected = raw_mean_inside_box(raw_field)
        field = c[variable].sel(time=common_time)
        fraction = c[f"{variable}_valid_fraction"].sel(time=common_time)
        mean = area_weighted_mean(
            field, COMMON_GRID.cell_area_km2(), everywhere(COMMON_GRID), fraction
        ).item()

    # Stored as float32 on the common grid: about 7 significant digits.
    assert mean == pytest.approx(expected, rel=1e-5)
