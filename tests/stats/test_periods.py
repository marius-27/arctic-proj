"""Association tests by period, on synthetic anomalies."""

import numpy as np
import pandas as pd
import pytest

from arctic_proj.stats.periods import PERIODS, in_period, period_table
from arctic_proj.surface.climatology import REFERENCE_PERIOD


def anomalies() -> pd.DataFrame:
    """SSS opposite to SIC until 2009 and equal to it afterwards."""
    time = pd.date_range("1993-01-01", "2021-12-01", freq="MS")
    ice = np.random.default_rng(0).normal(size=len(time))
    salinity = np.where(time.year < 2010, -ice, ice)
    sss = pd.DataFrame(
        {
            "variable": "sss",
            "rule": "mean15",
            "min_coverage": 0.10,
            "time": time,
            "anomaly": salinity,
        }
    )
    sic = sss.assign(variable="sic", rule="none", min_coverage=np.nan, anomaly=ice)
    return pd.concat([sss, sic], ignore_index=True)


def test_core_period_is_the_protocol_one_and_periods_cover_all_years() -> None:
    assert PERIODS["core"] == (2010, 2021) == REFERENCE_PERIOD
    assert PERIODS["all"] == (PERIODS["before_core"][0], PERIODS["core"][1])
    assert PERIODS["before_core"][1] + 1 == PERIODS["core"][0]


def test_period_limits_are_included() -> None:
    years = in_period(anomalies(), (2010, 2012))["time"].dt.year.unique()
    assert years.tolist() == [2010, 2011, 2012]


def test_each_period_is_tested_on_its_own_years() -> None:
    table = period_table(anomalies())
    rows = table[(table["window"] == "sep_lag0") & (table["statistic"] == "pearson")]
    rows = rows.set_index("period")
    assert rows["n"].to_dict() == {"all": 29, "core": 12, "before_core": 17}
    assert rows.loc["core", "estimate"] == pytest.approx(1.0)
    assert rows.loc["before_core", "estimate"] == pytest.approx(-1.0)
    assert abs(rows.loc["all", "estimate"]) < 0.9
