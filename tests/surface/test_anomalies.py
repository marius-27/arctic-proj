"""Regional anomalies, on synthetic monthly tables."""

import numpy as np
import pandas as pd
import pytest

from arctic_proj.surface.anomalies import (
    build_anomalies,
    monthly_anomalies,
    seasonal_anomalies,
)


def table(rows, valid=None) -> pd.DataFrame:
    df = pd.DataFrame(rows, columns=["time", "x"])
    df["time"] = pd.to_datetime(df["time"])
    if valid is not None:
        df["valid"] = valid
    return df


def test_anomaly_is_value_minus_month_climatology() -> None:
    sep = [(f"{y}-09-01", 25.0 + (y % 2)) for y in range(2010, 2016)]  # mean 25.5
    aug = [(f"{y}-08-01", 24.0) for y in range(2010, 2016)]

    out = monthly_anomalies(table(sep + aug), "x").set_index("time")

    assert out.loc["2011-09-01", "anomaly"] == pytest.approx(0.5)
    assert out.loc["2012-09-01", "anomaly"] == pytest.approx(-0.5)
    assert out.loc["2012-08-01", "anomaly"] == pytest.approx(0.0)
    assert out.loc["2012-09-01", "climatology"] == pytest.approx(25.5)


def test_invalid_month_gets_no_anomaly_and_does_not_shape_climatology() -> None:
    rows = [(f"{y}-09-01", 25.0) for y in range(2010, 2016)] + [("2016-09-01", 40.0)]

    out = monthly_anomalies(table(rows, valid=[True] * 6 + [False]), "x", "valid")

    assert out["climatology"].unique().tolist() == [25.0]
    assert np.isnan(out["anomaly"].iloc[-1])
    assert out["clim_years"].iloc[0] == 6


def test_month_without_usable_climatology_gets_no_anomaly() -> None:
    rows = [(f"{y}-07-01", 23.0) for y in (2012, 2019)]

    out = monthly_anomalies(table(rows), "x")

    assert not out["clim_usable"].any()
    assert out["anomaly"].isna().all()


def test_missing_value_gets_no_anomaly() -> None:
    rows = [(f"{y}-09-01", 25.0) for y in range(2010, 2015)] + [("2015-09-01", np.nan)]

    out = monthly_anomalies(table(rows), "x")

    assert out["anomaly"].notna().sum() == 5
    assert np.isnan(out["anomaly"].iloc[-1])


def test_seasonal_anomaly_averages_valid_monthly_anomalies() -> None:
    monthly = pd.DataFrame(
        {
            "time": pd.to_datetime(["2012-08-01", "2012-09-01", "2013-08-01"]),
            "anomaly": [0.4, -0.2, np.nan],
        }
    )

    out = seasonal_anomalies(monthly).set_index(["year", "season"])

    assert out.loc[(2012, "open_water"), "anomaly"] == pytest.approx(0.1)
    assert out.loc[(2012, "open_water"), "n_valid_months"] == 2
    assert np.isnan(out.loc[(2013, "open_water"), "anomaly"])


def test_build_anomalies_covers_every_rule_threshold_and_sic() -> None:
    times = pd.to_datetime([f"{y}-09-01" for y in range(2010, 2016)])
    sss = pd.DataFrame(
        {
            "time": np.tile(times, 2),
            "rule": ["mean15"] * 6 + ["max15"] * 6,
            "sss": np.r_[np.full(6, 25.0), np.full(6, 26.0)],
            "coverage": np.r_[np.full(6, 0.5), np.full(6, 0.07)],
        }
    )
    sic = pd.DataFrame({"time": times, "sic": np.linspace(20, 45, 6), "n_days": 30})

    monthly, seasonal = build_anomalies(sss, sic)

    sss_rows = monthly[monthly["variable"] == "sss"]
    assert set(sss_rows["min_coverage"]) == {0.05, 0.10, 0.20}
    max15 = sss_rows[sss_rows["rule"] == "max15"].groupby("min_coverage")
    # coverage 7 %: valid only under the 5 % threshold
    assert max15["anomaly"].count().to_dict() == {0.05: 6, 0.10: 0, 0.20: 0}
    sic_rows = monthly[monthly["variable"] == "sic"]
    assert sic_rows["anomaly"].tolist() == pytest.approx(np.linspace(-12.5, 12.5, 6))
    assert {"sss", "sic"} == set(seasonal["variable"])
