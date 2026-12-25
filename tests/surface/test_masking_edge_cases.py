"""Edge cases of decoding, ice masking and coverage."""

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from arctic_proj.data.quality import decode_status_flag, fraction_to_percent
from arctic_proj.surface.coverage import coverage_table
from arctic_proj.surface.masking import (
    MAIN_RULE,
    IceMaskRule,
    build_ice_masks,
    ice_free,
    mask_sss,
    monthly_sic_statistic,
)

COORDS = {"latitude": [75.0], "longitude": [-150.0, -149.0]}
SPATIAL = ("latitude", "longitude")


def daily_cells(times, values) -> xr.DataArray:
    """Daily SIC on a 1 x 2 grid; ``values`` has one [cell1, cell2] per day."""
    return xr.DataArray(
        np.array(values, dtype=float)[:, None, :],
        dims=("time", *SPATIAL),
        coords={"time": pd.DatetimeIndex(times), **COORDS},
        name="ice_conc",
    )


def monthly_sss(months, sos) -> xr.Dataset:
    sos = np.array(sos, dtype=float)[:, None, :]
    return xr.Dataset(
        {
            "sos": (("time", *SPATIAL), sos),
            "sos_valid_fraction": (
                ("time", *SPATIAL),
                np.where(np.isnan(sos), 0.0, 1.0),
            ),
        },
        coords={"time": pd.to_datetime(months), **COORDS},
    )


def one_month(month: str) -> xr.DataArray:
    return xr.DataArray(pd.to_datetime([month]), dims="time")


# --- Calendar edge cases ----------------------------------------------------------


def test_steps_stamped_at_noon_fall_in_their_own_month() -> None:
    # Raw CDR steps are stamped at 12:00; the last one belongs to January.
    times = pd.date_range("2012-01-30T12:00", periods=3)  # 30 Jan, 31 Jan, 1 Feb
    sic = daily_cells(times, [[0.0, 0.0], [0.0, 0.0], [90.0, 90.0]])

    stat = monthly_sic_statistic(sic, "mean")

    assert list(pd.DatetimeIndex(stat["time"].values)) == list(
        pd.to_datetime(["2012-01-01", "2012-02-01"])
    )
    np.testing.assert_allclose(stat.sel(time="2012-01-01"), [[0.0, 0.0]])


def test_leap_year_february_uses_all_29_days() -> None:
    times = pd.date_range("2012-02-01", "2012-02-29")
    values = [[0.0, 0.0]] * 28 + [[29.0, 29.0]]

    stat = monthly_sic_statistic(daily_cells(times, values), "mean")

    np.testing.assert_allclose(stat, [[[1.0, 1.0]]])


def test_month_with_a_missing_day_uses_the_days_present() -> None:
    # December 2000 lacks 1 December in the main SIC record.
    times = pd.date_range("2000-12-02", "2000-12-31")
    values = [[10.0, 20.0]] * len(times)

    stat = monthly_sic_statistic(daily_cells(times, values), "mean")

    np.testing.assert_allclose(stat, [[[10.0, 20.0]]])


def test_month_with_one_valid_day_is_judged_on_that_day() -> None:
    # No minimum number of days is imposed by the mask itself.
    times = pd.date_range("2012-09-01", periods=3)
    values = [[np.nan, np.nan], [5.0, 40.0], [np.nan, np.nan]]

    keep = ice_free(daily_cells(times, values), one_month("2012-09-01"), MAIN_RULE)

    assert keep.values.tolist() == [[[True, False]]]


# --- Threshold edge cases ---------------------------------------------------------


def test_zero_threshold_keeps_only_exactly_ice_free_cells() -> None:
    times = pd.date_range("2012-09-01", periods=2)
    sic = daily_cells(times, [[0.0, 0.0], [0.0, 0.01]])

    keep = ice_free(sic, one_month("2012-09-01"), IceMaskRule("zero", "mean", 0.0))

    assert keep.values.tolist() == [[[True, False]]]


def test_full_threshold_keeps_every_cell_with_known_ice() -> None:
    times = pd.date_range("2012-03-01", periods=2)
    sic = daily_cells(times, [[100.0, np.nan], [100.0, np.nan]])

    keep = ice_free(sic, one_month("2012-03-01"), IceMaskRule("all", "mean", 100.0))

    assert keep.values.tolist() == [[[True, False]]]


def test_dimension_order_of_sic_does_not_matter() -> None:
    times = pd.date_range("2012-09-01", periods=2)
    sic = daily_cells(times, [[0.0, 80.0], [0.0, 80.0]])
    sss = monthly_sss(["2012-09-01"], [[26.0, 27.0]])

    a = mask_sss(sss, sic)
    b = mask_sss(sss, sic.transpose("longitude", "time", "latitude"))

    np.testing.assert_array_equal(a["sos"].values, b["sos"].values)


# --- Masking does not invent or lose data -------------------------------------------


def test_masking_never_fills_missing_sss() -> None:
    times = pd.date_range("2012-09-01", periods=2)
    sic = daily_cells(times, [[0.0, 0.0], [0.0, 0.0]])
    sss = monthly_sss(["2012-09-01"], [[np.nan, 27.0]])

    out = mask_sss(sss, sic)

    assert np.isnan(out["sos"].values[0, 0, 0])
    assert out["sos"].values[0, 0, 1] == 27.0
    assert out["sos_valid_fraction"].values.tolist() == [[[0.0, 1.0]]]


def test_sss_month_outside_the_sic_record_is_masked() -> None:
    sic = daily_cells(pd.date_range("2012-09-01", periods=2), [[0.0, 0.0], [0.0, 0.0]])
    sss = monthly_sss(["2012-09-01", "2025-06-01"], [[26.0, 26.0], [25.0, 25.0]])

    out = mask_sss(sss, sic)

    assert not np.isnan(out["sos"].sel(time="2012-09-01")).any()
    assert np.isnan(out["sos"].sel(time="2025-06-01")).all()


def test_sss_on_another_grid_is_refused() -> None:
    sic = daily_cells(pd.date_range("2012-09-01", periods=2), [[0.0, 0.0], [0.0, 0.0]])
    sss = monthly_sss(["2012-09-01"], [[26.0, 26.0]])
    shifted = sss.assign_coords(longitude=sss["longitude"] + 0.5)

    with pytest.raises(ValueError, match="same latitude/longitude grid"):
        mask_sss(shifted, sic)
    with pytest.raises(ValueError, match="same latitude/longitude grid"):
        build_ice_masks(shifted, sic)


def test_coverage_refuses_a_region_on_another_grid() -> None:
    sic = daily_cells(pd.date_range("2012-09-01", periods=2), [[0.0, 0.0], [0.0, 0.0]])
    sss = monthly_sss(["2012-09-01"], [[26.0, 26.0]])
    masks = build_ice_masks(sss, sic)
    region = xr.Dataset(
        {
            "cell_area": (SPATIAL, [[1.0, 1.0]]),
            "region_mask": (SPATIAL, [[True, True]]),
        },
        coords={"latitude": [75.25], "longitude": COORDS["longitude"]},
    )

    with pytest.raises(ValueError, match="same latitude/longitude grid"):
        coverage_table(sss, masks, region)


# --- Decoding edge cases ------------------------------------------------------------


def test_all_missing_ice_fraction_converts_to_all_missing() -> None:
    da = xr.DataArray([np.nan, np.nan], name="sea_ice_fraction")

    assert fraction_to_percent(da).isnull().all()


def test_negative_status_flag_is_refused() -> None:
    attrs = {"flag_masks": np.array([1, 2]), "flag_meanings": "land lake"}

    with pytest.raises(ValueError):
        decode_status_flag(xr.DataArray([-1.0], dims="x", attrs=attrs))


def test_all_flag_bits_at_once() -> None:
    attrs = {"flag_masks": np.array([1, 2, 4]), "flag_meanings": "a b c"}

    out = decode_status_flag(xr.DataArray([7.0], dims="x", attrs=attrs))

    assert [bool(out[name].item()) for name in "abc"] == [True, True, True]
