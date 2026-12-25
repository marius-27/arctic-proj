"""Units of the depth integration: metres per column, km3 for the region.

Expected values are worked out by hand or by an independent fine-step sum,
not with the functions under test. Tests on real data are skipped when the
files are missing (as in CI).
"""

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from arctic_proj.data.download import DEFAULT_RAW_DIR, TOPAZ_SALINITY
from arctic_proj.data.grid import DEFAULT_PROCESSED_DIR
from arctic_proj.freshwater.fwc import column_fwc, regional_volume
from arctic_proj.freshwater.topaz import S_REF

TOPAZ_FILE = DEFAULT_RAW_DIR / TOPAZ_SALINITY.filename()
VOLUMES = DEFAULT_PROCESSED_DIR / "fwc_regional_monthly.csv"


def column(salinity, depths, units="1e-3", depth_units="m") -> xr.DataArray:
    return xr.DataArray(
        np.asarray(salinity, dtype=float),
        dims="depth",
        coords={"depth": ("depth", depths, {"units": depth_units, "positive": "down"})},
        attrs={"units": units},
        name="so",
    )


def metres(salinity, depths, **kwargs) -> float:
    return column_fwc(column(salinity, depths, **kwargs))["fwc"].item()


def fine_sum(salinity, depths, step=0.01) -> float:
    """Midpoint sum of (S_REF - S) / S_REF in thin slices, for comparison."""
    z = np.arange(step / 2, depths[-1], step)
    s = np.interp(z, depths, salinity)
    reached = np.flatnonzero(s >= S_REF)
    stop = reached[0] if len(reached) else len(s)
    return float(((S_REF - s[:stop]) / S_REF).sum() * step)


def test_fresh_layer_counts_with_its_full_thickness() -> None:
    # 10 m of pure freshwater hold 10 m of freshwater.
    assert metres([0.0, 0.0], [0.0, 10.0]) == pytest.approx(10.0)


def test_result_is_stated_in_metres() -> None:
    out = column_fwc(column([30.0, 35.0], [0.0, 400.0]))
    assert out["fwc"].attrs["units"] == "m"


def test_fwc_scales_with_depth() -> None:
    s = [28.0, 32.0, 35.0]
    assert metres(s, [0.0, 100.0, 400.0]) == pytest.approx(
        10 * metres(s, [0.0, 10.0, 40.0])
    )


def test_uneven_levels_match_a_fine_sum() -> None:
    depths = [0.0, 2.0, 10.0, 50.0, 100.0, 250.0, 400.0, 600.0, 1000.0]
    s = [27.7, 27.7, 28.2, 31.0, 32.5, 34.3, 34.68, 34.82, 34.9]
    assert metres(s, depths) == pytest.approx(fine_sum(s, depths), rel=1e-4)


def test_extra_levels_on_a_linear_profile_change_nothing() -> None:
    coarse = metres([28.0, 36.0], [0.0, 400.0])
    fine_depths = np.linspace(0.0, 400.0, 81)
    fine = metres(np.interp(fine_depths, [0.0, 400.0], [28.0, 36.0]), fine_depths)
    assert fine == pytest.approx(coarse)


@pytest.mark.parametrize("units", ["1", "kg kg-1", "g/kg", None])
def test_other_salinity_units_are_refused(units) -> None:
    with pytest.raises(ValueError, match="Salinity units"):
        metres([28.0, 35.0], [0.0, 400.0], units=units)


def test_depth_in_kilometres_is_refused() -> None:
    with pytest.raises(ValueError, match="metres"):
        metres([28.0, 35.0], [0.0, 0.4], depth_units="km")


def test_one_metre_over_a_million_km2_is_a_thousand_km3() -> None:
    coords = {"latitude": [75.0], "longitude": [-150.0, -149.0]}
    dims = ("latitude", "longitude")
    ones = xr.DataArray([[1.0, 1.0]], dims=dims, coords=coords)
    fields = xr.Dataset(
        {
            "fwc": ones,
            "fwc_valid_fraction": ones,
            "fwc_incomplete": 0 * ones,
            "incomplete_fraction": 0 * ones,
        }
    ).expand_dims(time=pd.to_datetime(["2016-09-01"]))
    region = xr.Dataset({"cell_area": 5e5 * ones, "region_mask": ones > 0})
    row = regional_volume(fields, region).iloc[0]
    assert row["fwc_km3"] == pytest.approx(1000.0)


@pytest.mark.skipif(not TOPAZ_FILE.exists(), reason="TOPAZ data not downloaded")
def test_real_columns_match_a_fine_sum() -> None:
    with xr.open_dataset(TOPAZ_FILE) as ds:
        so = ds["so"].sel(time="2016-09-01", longitude=-150.0).load()
    so = so.squeeze(drop=True).sel(latitude=[73.0, 75.0, 77.0, 79.0])
    result = column_fwc(so)["fwc"]
    for lat in so["latitude"].values:
        profile = so.sel(latitude=lat).dropna("depth").sortby("depth")
        expected = fine_sum(profile.values, profile["depth"].values, step=0.05)
        assert result.sel(latitude=lat).item() == pytest.approx(expected, rel=1e-3)


@pytest.mark.skipif(not VOLUMES.exists(), reason="FWC table not computed")
def test_real_volume_equals_mean_metres_times_area() -> None:
    table = pd.read_csv(VOLUMES)
    np.testing.assert_allclose(
        table["fwc_km3"], table["mean_fwc_m"] / 1000 * table["covered_area_km2"]
    )
    assert len(table) == 264
