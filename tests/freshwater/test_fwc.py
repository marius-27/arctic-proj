"""Freshwater content on synthetic columns with known exact answers."""

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from arctic_proj.data.grid import COMMON_GRID
from arctic_proj.freshwater.fwc import column_fwc, common_grid_fwc, regional_volume
from arctic_proj.freshwater.topaz import S_REF

NAN = np.nan


def profiles(*columns, depths=(0.0, 100.0, 200.0, 400.0)) -> xr.DataArray:
    """Columns along longitude, one month, at 75 N."""
    return xr.DataArray(
        np.array(columns, dtype=float).T[None, :, None, :],
        dims=("time", "depth", "latitude", "longitude"),
        coords={
            "time": pd.to_datetime(["2016-09-01"]),
            "depth": ("depth", list(depths), {"units": "m", "positive": "down"}),
            "latitude": [75.0],
            "longitude": -150.0 + np.arange(len(columns)),
        },
        name="so",
        attrs={"units": "1e-3"},
    )


def fwc(*columns, **kwargs) -> np.ndarray:
    return column_fwc(profiles(*columns, **kwargs))["fwc"].values.ravel()


def test_linear_profile_is_a_triangle() -> None:
    # From half of S_REF at the surface to S_REF at 400 m: 0.5 * 400 / 2.
    s = S_REF * np.array([0.5, 0.625, 0.75, 1.0])
    assert fwc(s)[0] == pytest.approx(100.0)


def test_integration_stops_at_the_interpolated_crossing() -> None:
    # Constant 0.9 S_REF to 200 m, then a crossing halfway to 400 m.
    s = S_REF * np.array([0.9, 0.9, 0.9, 1.1])
    assert fwc(s)[0] == pytest.approx(0.1 * 200 + 0.1 * 100 / 2)


def test_water_below_the_first_crossing_does_not_count() -> None:
    above = S_REF * np.array([0.9, 1.0, 1.05, 1.05])
    fresh_again = S_REF * np.array([0.9, 1.0, 0.5, 0.5])
    np.testing.assert_allclose(fwc(above, fresh_again), [5.0, 5.0])


def test_column_never_reaching_ref_uses_its_deepest_valid_level() -> None:
    out = column_fwc(profiles(S_REF * np.array([0.9, 0.9, 0.9, NAN])))
    assert out["fwc"].item() == pytest.approx(0.1 * 200)
    assert not out["reaches_ref"].item()


def test_salty_surface_gives_zero_and_land_gives_nan() -> None:
    out = fwc([35.0, 30.0, 30.0, 35.0], [NAN] * 4)
    assert out[0] == 0.0
    assert np.isnan(out[1])


def test_missing_level_inside_a_profile_is_refused() -> None:
    with pytest.raises(ValueError, match="missing level"):
        fwc([28.0, NAN, 34.0, 35.0])


def test_level_order_does_not_matter() -> None:
    so = profiles([28.0, 32.0, 34.0, 35.0])
    flipped = so.isel(depth=slice(None, None, -1))
    xr.testing.assert_allclose(column_fwc(so), column_fwc(flipped))


def uniform_box(column) -> xr.DataArray:
    """The same column everywhere on a 0.125 degree grid over the box."""
    lat, lon = np.arange(70, 81.01, 0.125), np.arange(-170, -129.99, 0.125)
    data = np.broadcast_to(
        np.array(column, dtype=float)[None, :, None, None],
        (1, len(column), len(lat), len(lon)),
    )
    template = profiles(column)
    return xr.DataArray(
        data,
        dims=template.dims,
        coords={
            "time": template["time"],
            "depth": template["depth"],
            "latitude": lat,
            "longitude": lon,
        },
        name="so",
        attrs={"units": "1e-3"},
    )


def whole_box_region() -> xr.Dataset:
    area = COMMON_GRID.cell_area_km2()
    return xr.Dataset({"cell_area": area, "region_mask": area > 0})


@pytest.mark.parametrize("last, incomplete", [(1.0, 0.0), (NAN, 1.0)])
def test_uniform_region_volume_is_fwc_times_area(last, incomplete) -> None:
    so = uniform_box(S_REF * np.array([0.9, 0.9, 1.0 if last == 1 else 0.9, last]))
    metres = 0.1 * 100 + 0.1 * 100 / 2 if last == 1 else 0.1 * 200
    row = regional_volume(common_grid_fwc(so), whole_box_region()).iloc[0]
    area = float(COMMON_GRID.cell_area_km2().sum())
    assert row["fwc_km3"] == pytest.approx(metres / 1000 * area)
    assert row["mean_fwc_m"] == pytest.approx(metres)
    assert row["covered_share"] == pytest.approx(1.0)
    assert row["incomplete_area_share"] == pytest.approx(incomplete)
    assert row["incomplete_km3"] == pytest.approx(incomplete * row["fwc_km3"])


def test_areas_without_profiles_are_not_extrapolated() -> None:
    so = uniform_box(S_REF * np.array([0.9, 0.9, 0.9, NAN]))
    so = so.where(so["longitude"] < -150.0)
    row = regional_volume(common_grid_fwc(so), whole_box_region()).iloc[0]
    assert row["covered_share"] == pytest.approx(0.5, abs=0.01)
    assert row["mean_fwc_m"] == pytest.approx(20.0)
    assert row["fwc_km3"] == pytest.approx(0.020 * row["covered_area_km2"])
