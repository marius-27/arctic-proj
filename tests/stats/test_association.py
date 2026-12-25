"""Correlation tests with autocorrelation control and Holm correction."""

import numpy as np
import pandas as pd
import pytest
from scipy import stats

from arctic_proj.stats.association import (
    WINDOWS,
    AssociationWindow,
    correlate,
    correlation_p_value,
    correlation_table,
    effective_n,
    holm,
    lag1_autocorrelation,
    paired_years,
)

# --- Windows --------------------------------------------------------------------------


def test_windows_match_protocol() -> None:
    assert [(w.sss_month, w.sic_month, w.role) for w in WINDOWS] == [
        (9, 9, "main"),
        (9, 8, "main"),
        (9, 7, "main"),
        (9, 6, "main"),
        (8, 8, "secondary"),
        (10, 10, "secondary"),
    ]


def test_window_limits() -> None:
    with pytest.raises(ValueError):
        AssociationWindow("too_long", 9, 4, "main")
    with pytest.raises(ValueError):
        AssociationWindow("previous_year", 2, 3, "main")
    with pytest.raises(ValueError):
        AssociationWindow("bad_role", 9, 0, "exploratory")


# --- Autocorrelation and effective N --------------------------------------------------


def test_lag1_autocorrelation_skips_pairs_across_missing_years() -> None:
    # Pairs (2000, 2001), (2003, 2004), (2004, 2005); 2001 -> 2003 is skipped.
    s = pd.Series([1.0, 2.0, 100.0, 3.0, 4.0], index=[2000, 2001, 2003, 2004, 2005])

    r = lag1_autocorrelation(s)

    expected = np.corrcoef([1.0, 100.0, 3.0], [2.0, 3.0, 4.0])[0, 1]
    assert r == pytest.approx(expected)


def test_lag1_autocorrelation_needs_three_pairs() -> None:
    s = pd.Series([1.0, 2.0, 5.0], index=[2000, 2001, 2003])

    assert np.isnan(lag1_autocorrelation(s))


def test_effective_n() -> None:
    assert effective_n(20, 0.0, 0.9) == 20
    assert effective_n(20, 0.5, 0.5) == pytest.approx(20 * 0.75 / 1.25)
    assert effective_n(20, -0.5, 0.5) == 20  # negative product -> no gain
    assert effective_n(20, np.nan, 0.5) == 20


def test_p_value_matches_scipy_without_autocorrelation() -> None:
    rng = np.random.default_rng(1)
    x, y = rng.normal(size=25), rng.normal(size=25)
    y = y + 0.5 * x

    res = stats.pearsonr(x, y)

    assert correlation_p_value(res.statistic, 25) == pytest.approx(res.pvalue)


def test_smaller_effective_n_gives_larger_p() -> None:
    assert correlation_p_value(0.5, 10) > correlation_p_value(0.5, 25)
    assert np.isnan(correlation_p_value(0.5, 2))
    assert correlation_p_value(1.0, 10) < 1e-10


# --- Correlations ---------------------------------------------------------------------


def series(values, start=2000) -> pd.Series:
    return pd.Series(values, index=range(start, start + len(values)), dtype=float)


def test_spearman_is_invariant_to_monotone_transform() -> None:
    rng = np.random.default_rng(2)
    x = series(rng.normal(size=20))
    y = series(rng.normal(size=20)) + x

    a = correlate(x, y, "spearman")
    b = correlate(np.exp(x), y**3, "spearman")

    assert a["r"] == pytest.approx(b["r"])
    assert a["r"] == pytest.approx(stats.spearmanr(x, y).statistic)


def test_constant_series_gives_no_correlation() -> None:
    out = correlate(series([1.0] * 10), series(range(10)), "pearson")

    assert np.isnan(out["r"]) and np.isnan(out["p_eff"])


def test_unknown_method_is_refused() -> None:
    with pytest.raises(ValueError):
        correlate(series([1, 2, 3]), series([1, 2, 3]), "kendall")


# --- Holm -----------------------------------------------------------------------------


def test_holm_known_example() -> None:
    adjusted = holm([0.01, 0.04, 0.03])

    np.testing.assert_allclose(adjusted, [0.03, 0.06, 0.06])


def test_holm_ignores_nan_and_caps_at_one() -> None:
    adjusted = holm([0.2, np.nan, 0.6])

    assert np.isnan(adjusted[1])
    np.testing.assert_allclose(adjusted[[0, 2]], [0.4, 0.6])
    assert holm([0.9, 0.8])[0] == 1.0


# --- Pairing and the full table -------------------------------------------------------


def anomaly_table(years, sss_sep, sic_by_month) -> pd.DataFrame:
    rows = []
    for y, v in zip(years, sss_sep, strict=True):
        rows.append(("sss", "mean15", 0.10, f"{y}-09-01", v))
    for month, values in sic_by_month.items():
        for y, v in zip(years, values, strict=True):
            rows.append(("sic", "none", np.nan, f"{y}-{month:02d}-01", v))
    df = pd.DataFrame(
        rows, columns=["variable", "rule", "min_coverage", "time", "anomaly"]
    )
    df["time"] = pd.to_datetime(df["time"])
    return df


def test_september_sss_pairs_with_june_sic_at_lag_three() -> None:
    years = [2010, 2011, 2012]
    df = anomaly_table(
        years, [0.1, 0.2, np.nan], {6: [5.0, 6.0, 7.0], 9: [1.0, 2.0, 3.0]}
    )

    pairs = paired_years(df, WINDOWS[3], "mean15", 0.10)

    assert pairs.index.tolist() == [2010, 2011]  # 2012 has no SSS
    assert pairs["sic"].tolist() == [5.0, 6.0]


def test_table_has_six_tests_per_method_and_flags_main_config() -> None:
    rng = np.random.default_rng(3)
    years = list(range(1995, 2025))
    sic = {m: rng.normal(size=30) for m in (6, 7, 8, 9, 10)}
    sss = -0.05 * sic[9] + rng.normal(scale=0.01, size=30)  # strong lag-0 link
    df = anomaly_table(years, sss, sic)

    table = correlation_table(df)

    assert len(table) == 12
    assert table["main_config"].all()
    lag0 = table[(table["window"] == "sep_lag0") & (table["method"] == "pearson")].iloc[
        0
    ]
    assert lag0["r"] < -0.9 and lag0["significant"]
    assert lag0["p_holm"] >= lag0["p_eff"]
    # no August or October SSS in this table -> those tests are empty
    assert table.loc[table["window"] == "aug_lag0", "n"].eq(0).all()
