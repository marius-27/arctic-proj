"""Comparison of yearly freshwater series, on synthetic data."""

import numpy as np
import pandas as pd
import pytest

from arctic_proj.freshwater.benchmarks import Benchmark
from arctic_proj.freshwater.comparison import (
    MAIN_WINDOW,
    TREND_PERIODS,
    WINDOWS,
    agreement,
    benchmark_table,
    benchmark_value,
    linear_trend,
    september_sss,
    trend_table,
    yearly_mean,
)

YEARS = np.arange(2003, 2024)


def yearly(values, years=YEARS) -> pd.Series:
    return pd.Series(np.asarray(values, dtype=float), index=years)


def noise(seed: int, n: int = len(YEARS)) -> np.ndarray:
    return np.random.default_rng(seed).normal(size=n)


def test_rules_match_the_protocol() -> None:
    assert WINDOWS[MAIN_WINDOW] == (7, 8, 9, 10)
    assert TREND_PERIODS == ((2003, 2016), (2003, 2023))


def test_yearly_mean_uses_only_the_window_and_complete_years() -> None:
    time = pd.date_range("2003-01-01", "2004-09-01", freq="MS")
    table = pd.DataFrame({"time": time, "v": time.month.astype(float)})
    out = yearly_mean(table, "v", (7, 8, 9, 10))
    # 2004 has no October and is left out.
    assert out.to_dict() == {2003: 8.5}


def test_constant_offset_is_a_difference_not_a_correlation_loss() -> None:
    reference = yearly(20_000 + 1000 * noise(1))
    out = agreement(reference - 2000, reference)
    assert out["mean_difference"] == pytest.approx(-2000)
    assert out["rmsd"] == pytest.approx(2000)
    assert out["r"] == pytest.approx(1.0)


def test_agreement_uses_common_years_only() -> None:
    model = yearly(noise(2), YEARS)
    out = agreement(model, yearly(noise(3, 10), np.arange(2010, 2020)))
    assert (out["first_year"], out["last_year"], out["n"]) == (2010, 2019, 10)


def test_shared_trend_does_not_count_after_detrending() -> None:
    ramp = 10.0 * (YEARS - 2003)
    out = agreement(yearly(ramp + noise(4)), yearly(ramp + noise(5)))
    assert out["r"] > 0.95
    assert abs(out["r_detrended"]) < 0.6


def test_trend_recovers_the_slope_and_respects_the_period() -> None:
    values = np.where(YEARS <= 2016, 300.0 * (YEARS - 2003), 0.0)
    out = linear_trend(yearly(values), 2003, 2016)
    assert out["slope_per_year"] == pytest.approx(300.0)
    assert out["n"] == 14


def test_trend_period_ends_with_a_shorter_series() -> None:
    table = trend_table(
        {
            "long": ("km3", yearly(YEARS * 1.0)),
            "short": ("psu", yearly(YEARS * 1.0).loc[:2021]),
        }
    )
    last = table.groupby("series")["last_year"].apply(list).to_dict()
    assert last == {"long": [2016, 2023], "short": [2016, 2021]}


def test_autocorrelated_residuals_widen_the_trend_error() -> None:
    wave = np.sin(2 * np.pi * (YEARS - 2003) / 10)
    out = linear_trend(yearly(YEARS - 2003 + wave), 2003, 2023)
    assert out["n_eff"] < 0.5 * out["n"]


def test_benchmark_values_are_means_or_changes() -> None:
    s = yearly(YEARS - 2000)
    volume = Benchmark("v", "volume", 2010, 2012, 1.0, None, "s")
    change = Benchmark("c", "change", 2003, 2016, 1.0, None, "s")
    late = Benchmark("l", "volume", 2020, 2024, 1.0, None, "s")
    assert benchmark_value(s, volume) == pytest.approx(11.0)
    assert benchmark_value(s, change) == pytest.approx(13.0)
    assert np.isnan(benchmark_value(s, late))


def test_uncertainty_check_only_where_one_is_published() -> None:
    table = benchmark_table(yearly(np.full(21, 22_000.0)), yearly(np.zeros(21)))
    within = table.set_index("benchmark")["topaz_within_uncertainty"]
    assert within["fwc_2016"]
    assert within["change_2003_2016"] is None
    assert within["fwc_recent"] is None  # 2024 missing


def test_september_sss_takes_the_main_configuration() -> None:
    rows = pd.DataFrame(
        {
            "time": pd.to_datetime(["2010-09-01", "2010-08-01", "2010-09-01"] * 1),
            "variable": "sss",
            "rule": ["mean15", "mean15", "mean30"],
            "min_coverage": 0.10,
            "anomaly": [0.5, 9.0, 9.0],
        }
    )
    assert september_sss(rows).to_dict() == {2010: 0.5}
