"""Lagged regressions with a time term, on synthetic yearly pairs."""

import numpy as np
import pandas as pd
import pytest
from scipy import stats

from arctic_proj.stats.association import correlate
from arctic_proj.stats.regression import (
    MODELS,
    TREND_ORIGIN,
    design_matrix,
    detrend,
    fit_window,
    ols,
    regression_table,
)


def pairs(sss, sic, start=1995) -> pd.DataFrame:
    years = range(start, start + len(sss))
    return pd.DataFrame({"sss": sss, "sic": sic}, index=pd.Index(years, name="year"))


def test_design_matrix_columns() -> None:
    p = pairs([1.0, 2.0], [10.0, 20.0], start=2009)

    np.testing.assert_array_equal(design_matrix(p, "simple"), [[1, 10], [1, 20]])
    np.testing.assert_array_equal(design_matrix(p, "trend"), [[1, 10, -1], [1, 20, 0]])
    assert TREND_ORIGIN == 2010
    assert MODELS == ("simple", "trend")
    with pytest.raises(ValueError):
        design_matrix(p, "quadratic")


def test_ols_recovers_exact_coefficients() -> None:
    rng = np.random.default_rng(0)
    x = np.column_stack([np.ones(20), rng.normal(size=20), np.arange(20.0)])
    y = x @ [0.5, -0.03, 0.02]

    fit = ols(x, y)

    np.testing.assert_allclose(fit["coef"], [0.5, -0.03, 0.02], atol=1e-12)
    assert fit["r2"] == pytest.approx(1.0)


def test_simple_model_matches_scipy_linregress() -> None:
    rng = np.random.default_rng(1)
    sic = rng.normal(size=25)
    sss = 0.4 * sic + rng.normal(size=25)
    x = np.column_stack([np.ones(25), sic])

    fit = ols(x, sss)
    ref = stats.linregress(sic, sss)

    assert fit["coef"][1] == pytest.approx(ref.slope)
    assert fit["se"][1] == pytest.approx(ref.stderr)
    assert fit["p"][1] == pytest.approx(ref.pvalue)


def test_too_few_years_gives_nan() -> None:
    fit = fit_window(pairs([1.0, 2.0], [3.0, 1.0]), "trend")

    assert np.isnan(fit["slope_sic"]) and np.isnan(fit["p_eff"])


def test_trend_term_removes_an_association_driven_by_a_shared_trend() -> None:
    # SIC falls and SSS rises over time, but year-to-year they are unrelated.
    rng = np.random.default_rng(2)
    n = 30
    t = np.arange(n, dtype=float)
    sic = -1.0 * t + rng.normal(scale=2.0, size=n)
    sss = 0.05 * t + rng.normal(scale=0.1, size=n)
    p = pairs(sss, sic)

    simple, trend = fit_window(p, "simple"), fit_window(p, "trend")

    assert simple["slope_sic"] < 0 and simple["p_naive"] < 1e-6
    assert trend["p_eff"] > 0.05
    assert trend["trend_per_decade"] == pytest.approx(0.5, abs=0.25)


def test_trend_term_keeps_a_real_year_to_year_association() -> None:
    rng = np.random.default_rng(3)
    n = 30
    t = np.arange(n, dtype=float)
    sic = -1.0 * t + rng.normal(scale=5.0, size=n)
    sss = -0.02 * sic + rng.normal(scale=0.02, size=n)

    trend = fit_window(pairs(sss, sic), "trend")

    assert trend["slope_sic"] == pytest.approx(-0.02, abs=0.005)
    assert trend["p_eff"] < 0.001


def test_effective_dof_makes_p_larger_than_naive_with_autocorrelation() -> None:
    rng = np.random.default_rng(4)
    n = 30
    walk_a = np.cumsum(rng.normal(size=n))
    walk_b = np.cumsum(rng.normal(size=n)) + 0.5 * walk_a

    fit = fit_window(pairs(walk_a, walk_b), "simple")

    assert fit["n_eff"] < n
    assert fit["p_eff"] > fit["p_naive"]


def test_table_has_both_models_for_six_windows() -> None:
    rng = np.random.default_rng(5)
    years = list(range(1995, 2025))
    rows = [
        ("sss", "mean15", 0.10, f"{y}-09-01", v)
        for y, v in zip(years, rng.normal(size=30), strict=True)
    ]
    for month in (6, 7, 8, 9, 10):
        rows += [
            ("sic", "none", np.nan, f"{y}-{month:02d}-01", v)
            for y, v in zip(years, rng.normal(size=30), strict=True)
        ]
    df = pd.DataFrame(
        rows, columns=["variable", "rule", "min_coverage", "time", "anomaly"]
    )
    df["time"] = pd.to_datetime(df["time"])

    table = regression_table(df)

    assert len(table) == 12
    assert set(table["model"]) == {"simple", "trend"}
    assert table.groupby("model")["window"].nunique().eq(6).all()
    assert (table["p_holm"].dropna() >= table["p_eff"].dropna()).all()


def test_detrend_removes_a_linear_trend() -> None:
    s = pd.Series(2.0 + 0.5 * np.arange(10.0), index=range(2000, 2010))

    np.testing.assert_allclose(detrend(s), 0.0, atol=1e-12)


def test_trend_model_measures_autocorrelation_after_detrending() -> None:
    # Pure trends plus white noise: raw lag-1 autocorrelation is near 1,
    # detrended it is near 0, so N_eff should stay close to n.
    rng = np.random.default_rng(6)
    t = np.arange(30.0)
    p = pairs(0.05 * t + rng.normal(scale=0.1, size=30), -t + rng.normal(size=30))

    assert fit_window(p, "simple")["n_eff"] < 10
    assert fit_window(p, "trend")["n_eff"] > 20


def test_simple_model_gives_the_correlation_p_value() -> None:
    rng = np.random.default_rng(7)
    walk = np.cumsum(rng.normal(size=30))
    p = pairs(walk + rng.normal(size=30), 0.5 * walk + rng.normal(size=30))

    fit = fit_window(p, "simple")
    corr = correlate(p["sss"], p["sic"], "pearson")

    assert fit["n_eff"] == pytest.approx(corr["n_eff"])
    assert fit["p_eff"] == pytest.approx(corr["p_eff"])
    assert fit["p_naive"] == pytest.approx(corr["p_naive"])


def test_effective_n_widens_standard_errors() -> None:
    rng = np.random.default_rng(8)
    x = np.column_stack([np.ones(30), rng.normal(size=30)])
    y = x @ [0.0, 1.0] + rng.normal(size=30)

    naive, eff = ols(x, y), ols(x, y, n_eff=16)

    assert eff["se"][1] / naive["se"][1] == pytest.approx(np.sqrt(28 / 14))
    np.testing.assert_allclose(eff["coef"], naive["coef"])
    assert np.isnan(ols(x, y, n_eff=2)["p"]).all()
