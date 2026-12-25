"""Common grid, conservative regridding and calendar, on synthetic data."""

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from arctic_proj.data.domain import BEAUFORT_GYRE, Region
from arctic_proj.data.download import BoundingBox
from arctic_proj.data.grid import (
    COMMON_GRID,
    Grid,
    area_weighted_mean,
    centres_to_edges,
    common_region,
    daily_calendar,
    month_start_calendar,
    monthly_mean,
    overlap_weights,
    regrid_conservative,
    regular_edges,
    require_same_grid,
)


def field(values, lat_step, lon_step, lat0=70.0, lon0=-170.0, name="x"):
    """A field on a regular grid whose cell edges start at (lat0, lon0)."""
    values = np.asarray(values, dtype=float)
    ny, nx = values.shape[-2:]
    lat = lat0 + lat_step * (np.arange(ny) + 0.5)
    lon = lon0 + lon_step * (np.arange(nx) + 0.5)
    dims = ("latitude", "longitude")
    coords = {"latitude": lat, "longitude": lon}
    if values.ndim == 3:
        dims = ("time", *dims)
        coords["time"] = pd.date_range("2010-01-01", periods=values.shape[0])
    return xr.DataArray(values, dims=dims, coords=coords, name=name)


def source_area(da: xr.DataArray) -> np.ndarray:
    grid = Grid(
        centres_to_edges(da["latitude"].values),
        centres_to_edges(da["longitude"].values),
    )
    return grid.cell_area_km2().values


# --- Grid ---------------------------------------------------------------------


def test_common_grid_is_quarter_by_one_degree_over_the_box() -> None:
    assert COMMON_GRID.shape == (44, 40)
    assert COMMON_GRID.lat_edges[0] == 70.0 and COMMON_GRID.lat_edges[-1] == 81.0
    assert COMMON_GRID.lon_edges[0] == -170.0 and COMMON_GRID.lon_edges[-1] == -130.0
    np.testing.assert_allclose(np.diff(COMMON_GRID.lat_edges), 0.25)
    np.testing.assert_allclose(np.diff(COMMON_GRID.lon_edges), 1.0)


def test_common_grid_edges_are_sss_cell_edges() -> None:
    # SSS cells are 0.125 deg wide with edges at 70 N and 170 W.
    for edges, origin in [
        (COMMON_GRID.lat_edges, 70.0),
        (COMMON_GRID.lon_edges, -170.0),
    ]:
        steps = (edges - origin) / 0.125
        np.testing.assert_allclose(steps, np.round(steps))


def test_cell_area_near_75_north() -> None:
    area = COMMON_GRID.cell_area_km2()

    # About 27.8 km (0.25 deg of latitude) by 28.8 km (1 deg of longitude).
    assert 780 < float(area.sel(latitude=75.125)[0]) < 820
    assert float(area[0, 0]) > float(area[-1, 0])  # cells shrink poleward


def test_regular_edges_rejects_partial_steps() -> None:
    np.testing.assert_allclose(regular_edges(0, 1, 0.25), [0, 0.25, 0.5, 0.75, 1])
    with pytest.raises(ValueError):
        regular_edges(0, 1, 0.3)


def test_grid_rejects_decreasing_edges() -> None:
    with pytest.raises(ValueError):
        Grid(np.array([1.0, 0.0]), np.array([0.0, 1.0]))


def test_centres_to_edges() -> None:
    np.testing.assert_allclose(
        centres_to_edges([70.2, 70.4, 70.6]), [70.1, 70.3, 70.5, 70.7]
    )
    with pytest.raises(ValueError):
        centres_to_edges([0.0, 1.0, 3.0])


def test_centres_to_edges_accepts_float32_rounding() -> None:
    centres = (70.0 + np.arange(133) / 12).astype(np.float32)

    edges = centres_to_edges(centres)

    np.testing.assert_allclose(np.diff(edges), 1 / 12, rtol=1e-3)


def test_overlap_weights() -> None:
    w = overlap_weights(np.array([0.0, 1.0, 2.0, 3.0]), np.array([0.5, 2.5]))

    np.testing.assert_allclose(w, [[0.5, 1.0, 0.5]])


# --- Conservative regridding ----------------------------------------------------


def test_constant_field_stays_constant() -> None:
    src = field(np.full((88, 320), 31.5), 0.125, 0.125)

    out = regrid_conservative(src)

    np.testing.assert_allclose(out["x"], 31.5)
    np.testing.assert_allclose(out["x_valid_fraction"], 1.0)


def test_area_weighted_total_is_conserved() -> None:
    rng = np.random.default_rng(0)
    src = field(rng.uniform(25, 35, (88, 320)), 0.125, 0.125)

    out = regrid_conservative(src)

    before = (src.values * source_area(src)).sum()
    after = (out["x"].values * COMMON_GRID.cell_area_km2().values).sum()
    assert after == pytest.approx(before, rel=1e-10)


def test_missing_values_are_ignored_and_reported() -> None:
    # One common cell (0.25 x 1 deg) holds 2 x 8 SSS cells; blank one half.
    values = np.full((2, 8), 30.0)
    values[:, 4:] = np.nan
    values[:, :4] = [[28.0, 29.0, 31.0, 32.0]] * 2
    src = field(values, 0.125, 0.125)
    grid = Grid(np.array([70.0, 70.25]), np.array([-170.0, -169.0]))

    out = regrid_conservative(src, grid)

    assert out["x"].item() == pytest.approx(30.0)
    assert out["x_valid_fraction"].item() == pytest.approx(0.5)


def test_cell_without_data_is_nan_with_zero_fraction() -> None:
    src = field(np.full((2, 8), np.nan), 0.125, 0.125)
    grid = Grid(np.array([70.0, 70.25]), np.array([-170.0, -169.0]))

    out = regrid_conservative(src, grid)

    assert np.isnan(out["x"].item())
    assert out["x_valid_fraction"].item() == 0.0


def test_partially_covered_cell_reports_fraction() -> None:
    # Source covers only 70.0-70.2 N of a cell spanning 70.0-70.25 N.
    src = field(np.full((2, 10), 50.0), 0.1, 0.1)
    grid = Grid(np.array([70.0, 70.25]), np.array([-170.0, -169.0]))

    out = regrid_conservative(src, grid)

    assert out["x"].item() == pytest.approx(50.0)
    assert 0.79 < out["x_valid_fraction"].item() < 0.81


def test_descending_latitudes_and_east_longitudes_are_handled() -> None:
    src = field(np.arange(16.0).reshape(2, 8), 0.125, 0.125)
    flipped = src.isel(latitude=slice(None, None, -1))
    flipped = flipped.assign_coords(longitude=flipped["longitude"] + 360.0)
    grid = Grid(np.array([70.0, 70.25]), np.array([-170.0, -169.0]))

    np.testing.assert_allclose(
        regrid_conservative(flipped, grid)["x"], regrid_conservative(src, grid)["x"]
    )


def test_time_is_kept_and_chunks_give_the_same_result() -> None:
    rng = np.random.default_rng(1)
    src = field(rng.uniform(0, 100, (5, 55, 200)), 0.2, 0.2, lat0=70.1)

    whole = regrid_conservative(src, chunk=10)
    chunked = regrid_conservative(src, chunk=2)

    assert whole["x"].dims == ("time", "latitude", "longitude")
    assert whole.sizes["time"] == 5
    np.testing.assert_allclose(chunked["x"], whole["x"])


def test_attributes_are_kept() -> None:
    src = field(np.ones((2, 8)), 0.125, 0.125).assign_attrs(units="%")

    assert regrid_conservative(src)["x"].attrs["units"] == "%"


# --- Region on the common grid --------------------------------------------------


def test_region_mask_uses_majority_of_cell_area() -> None:
    # One common cell: 3 of 4 bathymetry rows deep (75 %), next cell 1 of 4.
    depth = np.full((4, 24), 1000.0)
    depth[3, :12] = 100.0  # first cell: 3/4 deep
    depth[:3, 12:] = 100.0  # second cell: 1/4 deep
    bathy = field(depth, 0.0625, 1 / 12)
    grid = Grid(np.array([70.0, 70.25]), np.array([-170.0, -169.0, -168.0]))

    out = common_region(bathy, BEAUFORT_GYRE, grid)

    np.testing.assert_allclose(out["deep_fraction"], [[0.75, 0.25]], atol=0.01)
    np.testing.assert_array_equal(out["region_mask"], [[True, False]])


def test_land_counts_as_not_deep() -> None:
    depth = np.full((4, 12), 2000.0)
    depth[:3, :] = np.nan  # three quarters land
    bathy = field(depth, 0.0625, 1 / 12)
    grid = Grid(np.array([70.0, 70.25]), np.array([-170.0, -169.0]))

    out = common_region(bathy, BEAUFORT_GYRE, grid)

    assert out["ocean_fraction"].item() == pytest.approx(0.25, abs=0.01)
    assert not out["region_mask"].item()


def test_region_without_depth_limit_uses_ocean_fraction() -> None:
    bathy = field(np.full((4, 12), 50.0), 0.0625, 1 / 12)
    grid = Grid(np.array([70.0, 70.25]), np.array([-170.0, -169.0]))
    box_only = Region("box", BoundingBox(-180.0, 180.0, 60.0, 90.0), None)

    out = common_region(bathy, box_only, grid)

    assert out["region_mask"].item()


# --- Calendar ---------------------------------------------------------------------


def test_daily_calendar_drops_time_of_day() -> None:
    times = pd.to_datetime(["2020-12-30T12:00", "2020-12-31T12:00"])
    da = xr.DataArray([1.0, 2.0], dims="time", coords={"time": times})

    out = daily_calendar(da)

    assert list(pd.DatetimeIndex(out["time"].values)) == list(
        pd.to_datetime(["2020-12-30", "2020-12-31"])
    )


def test_daily_calendar_rejects_two_steps_on_one_day() -> None:
    times = pd.to_datetime(["2021-01-01T00:00", "2021-01-01T12:00"])
    da = xr.DataArray([1.0, 2.0], dims="time", coords={"time": times})

    with pytest.raises(ValueError, match="same day"):
        daily_calendar(da)


def test_month_start_calendar() -> None:
    times = pd.to_datetime(["2010-01-16", "2010-02-15T12:00"], format="ISO8601")
    da = xr.DataArray([1.0, 2.0], dims="time", coords={"time": times})

    out = month_start_calendar(da)

    assert list(pd.DatetimeIndex(out["time"].values)) == list(
        pd.to_datetime(["2010-01-01", "2010-02-01"])
    )


def test_monthly_mean_counts_valid_days() -> None:
    # December 2000 with 1 December missing, as in the main SIC record.
    times = pd.date_range("2000-11-29", "2000-12-31")
    values = np.full(times.size, 80.0)
    values[times.month == 11] = 20.0
    da = xr.DataArray(values, dims="time", coords={"time": times}, name="ice_conc")
    da = da.drop_sel(time=pd.Timestamp("2000-12-01"))

    out = monthly_mean(da)

    assert list(out["n_valid_days"].values) == [2, 30]
    assert list(out["days_in_month"].values) == [30, 31]
    np.testing.assert_allclose(out["ice_conc"], [20.0, 80.0])


# --- Area-weighted mean -----------------------------------------------------------


def grid2d(values) -> xr.DataArray:
    return xr.DataArray(np.array(values, dtype=float), dims=("latitude", "longitude"))


def test_area_weighted_mean_weights_by_area_and_skips_gaps() -> None:
    area = grid2d([[1.0, 3.0, 5.0]])
    values = grid2d([[10.0, 20.0, np.nan]])
    mask = grid2d([[1, 1, 1]]).astype(bool)

    mean = area_weighted_mean(values, area, mask, xr.ones_like(area))

    assert mean.item() == pytest.approx(17.5)


def test_area_weighted_mean_uses_valid_fraction() -> None:
    # Second cell has a mean from only half its area (coast).
    area = grid2d([[1.0, 1.0]])
    values = grid2d([[10.0, 40.0]])
    fraction = grid2d([[1.0, 0.5]])
    mask = grid2d([[1, 1]]).astype(bool)

    mean = area_weighted_mean(values, area, mask, fraction)

    assert mean.item() == pytest.approx((10.0 * 1 + 40.0 * 0.5) / 1.5)


def test_area_weighted_mean_is_nan_without_valid_cells() -> None:
    area = grid2d([[1.0, 1.0]])
    values = grid2d([[np.nan, 5.0]])
    mask = grid2d([[1, 0]]).astype(bool)

    assert np.isnan(area_weighted_mean(values, area, mask, xr.ones_like(area)).item())


def test_regional_mean_on_common_grid_matches_source() -> None:
    # A field with land (NaN) along one edge: the mean over the box must be
    # the same before and after regridding.
    rng = np.random.default_rng(2)
    values = rng.uniform(20, 34, (88, 320))
    values[:5, :43] = np.nan  # not aligned with common cells: partial coast
    src = field(values, 0.125, 0.125)
    out = regrid_conservative(src)
    area = COMMON_GRID.cell_area_km2()
    everywhere = xr.ones_like(area, dtype=bool)

    common = area_weighted_mean(out["x"], area, everywhere, out["x_valid_fraction"])

    ok = np.isfinite(values)
    a = source_area(src)
    expected = (np.where(ok, values, 0) * a).sum() / (ok * a).sum()
    assert common.item() == pytest.approx(expected, rel=1e-10)


# --- Same-grid check --------------------------------------------------------------


def test_same_grid_passes_for_identical_coordinates() -> None:
    a = field(np.ones((2, 8)), 0.125, 0.125)
    b = field(np.zeros((3, 2, 8)), 0.125, 0.125)  # extra time dimension is fine

    require_same_grid(a, b, a.to_dataset())


def test_tiny_coordinate_shift_is_refused() -> None:
    a = field(np.ones((2, 8)), 0.125, 0.125)
    b = a.assign_coords(longitude=a["longitude"] + 1e-9)

    with pytest.raises(ValueError, match="same latitude/longitude grid"):
        require_same_grid(a, b)


def test_different_extent_is_refused() -> None:
    a = field(np.ones((2, 8)), 0.125, 0.125)

    with pytest.raises(ValueError, match="same latitude/longitude grid"):
        require_same_grid(a, a.isel(longitude=slice(0, 7)))


def test_objects_without_a_grid_are_not_compared() -> None:
    series = xr.DataArray([1.0, 2.0], dims="time")

    require_same_grid(series, field(np.ones((2, 8)), 0.125, 0.125))
