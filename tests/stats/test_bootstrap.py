"""Moving-block bootstrap of the association statistics."""

import numpy as np
import pandas as pd
import pytest
from scipy import stats

from arctic_proj.stats.bootstrap import (
    BLOCK_LENGTH,
    N_RESAMPLES,
    STATISTICS,
    block_indices,
    bootstrap_window,
    combine,
    resample_statistics,
)
from arctic_proj.stats.regression import fit_window


def pairs(sss, sic, start=1995) -> pd.DataFrame:
    years = range(start, start + len(sss))
    return pd.DataFrame(
        {"sss": np.asarray(sss, float), "sic": np.asarray(sic, float)},
        index=pd.Index(years, name="year"),
    )


def test_protocol_settings() -> None:
    assert BLOCK_LENGTH == 3
    assert N_RESAMPLES == 10_000


def test_block_indices_are_runs_of_consecutive_positions() -> None:
    idx = block_indices(10, np.random.default_rng(0), 500)

    assert idx.shape == (500, 10)
    assert idx.min() >= 0 and idx.max() <= 9
    blocks = idx[:, :9].reshape(500, 3, 3)  # first three full blocks
    assert (np.diff(blocks, axis=2) == 1).all()


def test_block_indices_need_one_full_block() -> None:
    with pytest.raises(ValueError):
        block_indices(2, np.random.default_rng(0), 10)


def test_statistics_on_the_original_sample_match_direct_computation() -> None:
    rng = np.random.default_rng(1)
    t = np.arange(25.0)
    sic = -t + rng.normal(scale=3, size=25)
    sss = 0.03 * t - 0.01 * sic + rng.normal(scale=0.05, size=25)
    p = pairs(sss, sic)

    est = resample_statistics(p, np.arange(25)[None, :])

    assert est["pearson"][0] == pytest.approx(stats.pearsonr(sss, sic).statistic)
    assert est["spearman"][0] == pytest.approx(stats.spearmanr(sss, sic).statistic)
    assert est["slope_simple"][0] == pytest.approx(fit_window(p, "simple")["slope_sic"])
    assert est["slope_trend"][0] == pytest.approx(fit_window(p, "trend")["slope_sic"])


def test_resamples_keep_each_year_together() -> None:
    p = pairs(np.arange(10.0), np.arange(10.0) * 2)  # sic is always 2 * sss
    est = resample_statistics(p, block_indices(10, np.random.default_rng(2), 200))

    np.testing.assert_allclose(est["pearson"], 1.0)
    np.testing.assert_allclose(est["slope_simple"], 0.5)


def test_bootstrap_is_reproducible_with_a_seed() -> None:
    rng = np.random.default_rng(3)
    p = pairs(rng.normal(size=20), rng.normal(size=20))

    a = bootstrap_window(p, np.random.default_rng(7), 300)
    b = bootstrap_window(p, np.random.default_rng(7), 300)

    assert a == b


def test_intervals_are_nested_and_contain_a_strong_effect() -> None:
    rng = np.random.default_rng(4)
    sic = rng.normal(size=30)
    p = pairs(-0.05 * sic + rng.normal(scale=0.01, size=30), sic)

    rows = {
        r["statistic"]: r for r in bootstrap_window(p, np.random.default_rng(5), 2000)
    }

    assert set(rows) == set(STATISTICS)
    for r in rows.values():
        assert r["ci_bonf_low"] <= r["ci95_low"] <= r["ci95_high"] <= r["ci_bonf_high"]
    assert rows["pearson"]["ci_bonf_high"] < 0
    assert rows["slope_simple"]["ci95_low"] < -0.05 < rows["slope_simple"]["ci95_high"]


def test_too_few_years_gives_no_interval() -> None:
    rows = bootstrap_window(
        pairs([1.0, 2.0, 3.0], [3.0, 1.0, 2.0]), np.random.default_rng(0)
    )

    assert all(r["n_valid_resamples"] == 0 and np.isnan(r["ci95_low"]) for r in rows)


def test_robust_needs_both_holm_and_interval() -> None:
    boot = pd.DataFrame(
        {
            "rule": "mean15", "min_coverage": 0.10, "window": ["a", "b", "c"],
            "statistic": "pearson", "ci_bonf_low": [-0.8, -0.8, 0.1],
            "ci_bonf_high": [-0.1, 0.2, 0.6],
        }
    )  # fmt: skip
    p = boot[["rule", "min_coverage", "window", "statistic"]].assign(
        p_holm=[0.01, 0.01, 0.20]
    )

    out = combine(boot, p)

    assert out["robust"].tolist() == [True, False, False]
    assert out["ci_bonf_excludes_zero"].tolist() == [True, False, True]
    assert out["main_config"].all()
