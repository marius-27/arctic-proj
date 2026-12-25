"""Matching and comparison of the two sea ice records, on synthetic fields."""

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from arctic_proj.stats.sic_sensitivity import (
    COMMON_PERIOD,
    MIN_MATCHED_DAYS,
    compare_results,
    covered_share,
    matched_days,
    record_agreement,
    record_anomalies,
)

LAT, LON = [74.0, 75.0], [-150.0, -149.0, -148.0]


def region() -> xr.Dataset:
    """Three region cells of equal area (first column plus one)."""
    mask = np.array([[True, True, False], [True, False, False]])
    dims, coords = ("latitude", "longitude"), {"latitude": LAT, "longitude": LON}
    return xr.Dataset(
        {"cell_area": (dims, np.ones((2, 3))), "region_mask": (dims, mask)},
        coords=coords,
    )


def record(start: str, end: str, value=10.0, empty=()) -> xr.Dataset:
    """Daily SIC, uniform in space; days in ``empty`` hold no data."""
    time = pd.date_range(start, end)
    valid = ~time.isin(pd.DatetimeIndex(empty))
    fraction = np.ones((len(time), 2, 3)) * valid[:, None, None]
    dims = ("time", "latitude", "longitude")
    return xr.Dataset(
        {
            "ice_conc": (dims, np.where(fraction > 0, value, np.nan)),
            "ice_conc_valid_fraction": (dims, fraction),
        },
        coords={"time": time, "latitude": LAT, "longitude": LON},
    )


def test_rules_match_the_protocol() -> None:
    assert COMMON_PERIOD == ("2002-06-01", "2021-10-31")
    assert MIN_MATCHED_DAYS == 20


def test_covered_share_counts_only_the_region() -> None:
    sic = record("2010-09-01", "2010-09-01")
    sic["ice_conc_valid_fraction"][0, 0, 0] = 0.0  # one of three region cells
    sic["ice_conc_valid_fraction"][0, 1, 2] = 0.0  # outside the region
    assert covered_share(sic, region()).item() == pytest.approx(2 / 3)


def test_days_empty_in_either_record_are_dropped_from_both() -> None:
    a = record("2010-09-01", "2010-09-30", empty=["2010-09-02"])
    b = record("2010-09-01", "2010-09-30", empty=["2010-09-05"])
    days = matched_days(a, b, region())
    assert len(days) == 28
    assert not days.isin(pd.to_datetime(["2010-09-02", "2010-09-05"])).any()


@pytest.mark.parametrize("n_empty, kept", [(10, 20), (11, 0)])
def test_months_need_twenty_matched_days(n_empty, kept) -> None:
    empty = pd.date_range("2010-09-01", periods=n_empty)
    a = record("2010-09-01", "2010-09-30")
    b = record("2010-09-01", "2010-09-30", empty=empty)
    assert len(matched_days(a, b, region())) == kept


def test_days_outside_the_common_period_are_not_used() -> None:
    a = record("2002-05-01", "2002-06-30")
    days = matched_days(a, a, region())
    assert (days[0], days[-1]) == (pd.Timestamp("2002-06-01"), days.max())
    assert len(days) == 30


def test_the_sea_ice_record_decides_which_sss_is_used() -> None:
    time = pd.date_range("2010-01-01", "2016-12-01", freq="MS")
    dims = ("time", "latitude", "longitude")
    shape = (len(time), 2, 3)
    sss = xr.Dataset(
        {
            "sos": (dims, np.full(shape, 26.0)),
            "sos_valid_fraction": (dims, np.ones(shape)),
        },
        coords={"time": time, "latitude": LAT, "longitude": LON},
    )
    open_water = record_anomalies(sss, record("2010-01-01", "2016-12-31", 14), region())
    icy = record_anomalies(sss, record("2010-01-01", "2016-12-31", 16), region())

    def n_valid(table: pd.DataFrame) -> int:
        main = (table["rule"] == "mean15") & np.isclose(table["min_coverage"], 0.10)
        return int(table.loc[main, "anomaly"].notna().sum())

    assert n_valid(open_water) == len(time)
    assert n_valid(icy) == 0


def test_agreement_is_amsr_minus_ssmis_by_month() -> None:
    time = pd.to_datetime([f"{y}-09-01" for y in range(2010, 2014)])
    values = np.array([10.0, 20.0, 15.0, 30.0])

    def table(v) -> pd.DataFrame:
        return pd.DataFrame({"variable": "sic", "time": time, "value": v})

    row = record_agreement({"ssmis": table(values), "amsr": table(values + 2)}).iloc[0]
    assert row["mean_difference"] == pytest.approx(2.0)
    assert row["r"] == pytest.approx(1.0)
    assert (row["month"], row["n_years"]) == (9, 4)


def test_comparison_flags_changed_signs_and_verdicts() -> None:
    def results(estimates, robust) -> pd.DataFrame:
        return pd.DataFrame(
            {
                "rule": "mean15",
                "min_coverage": 0.1,
                "main_config": True,
                "window": ["a", "b", "c"],
                "statistic": "pearson",
                "n": 20,
                "estimate": estimates,
                "ci95_low": -1.0,
                "ci95_high": 1.0,
                "p_holm": 0.5,
                "robust": robust,
            }
        )

    out = compare_results(
        {
            "ssmis": results([-0.5, 0.2, np.nan], [True, False, False]),
            "amsr": results([-0.4, -0.2, 0.1], [False, False, False]),
        }
    )
    assert out["same_sign"].tolist()[:2] == [True, False]
    assert out["same_sign"].isna().tolist() == [False, False, True]
    assert out["same_verdict"].tolist() == [False, True, True]
