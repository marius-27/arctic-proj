"""Moving-block bootstrap over years for the predefined association tests.

The protocol (section 8) pairs the effective-N p-values with confidence
intervals from a moving-block bootstrap over years (Kuensch 1989), blocks
of BLOCK_LENGTH = 3 years, and reports the more conservative of the two.

For each window the valid years are taken in order; a resample joins
randomly chosen runs of three consecutive valid years until it is as long
as the original series. Each resample keeps the SSS and SIC values of a
year together. Four statistics are resampled:

- ``pearson`` and ``spearman``: correlations (association.py);
- ``slope_simple`` and ``slope_trend``: the SIC slope of the simple and
  the trend regression (regression.py).

Two percentile intervals are given: the usual 95 % one and one widened
for the six tests (Bonferroni, 1 - ALPHA / 6). A result is ``robust`` only
if both checks agree: its Holm-adjusted p-value is below ALPHA *and* its
Bonferroni interval excludes zero.

The random generator is seeded, so every run gives the same numbers.

Run ``uv run python -m arctic_proj.stats.bootstrap`` after
``arctic_proj.surface.anomalies`` to write ``association_bootstrap.csv``.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from tqdm.auto import tqdm

from arctic_proj.data.grid import DEFAULT_PROCESSED_DIR
from arctic_proj.stats.association import (
    ALPHA,
    WINDOWS,
    correlation_table,
    paired_years,
)
from arctic_proj.stats.regression import TREND_ORIGIN, regression_table
from arctic_proj.surface.masking import MAIN_RULE
from arctic_proj.surface.seasonal import MIN_COVERAGE

BLOCK_LENGTH = 3
N_RESAMPLES = 10_000
SEED = 20261224
STATISTICS = ("pearson", "spearman", "slope_simple", "slope_trend")
MIN_YEARS_FOR_BOOTSTRAP = 2 * BLOCK_LENGTH


def block_indices(
    n: int, rng: np.random.Generator, n_resamples: int, block: int = BLOCK_LENGTH
) -> np.ndarray:
    """Positions 0..n-1 resampled in moving blocks, shape (n_resamples, n)."""
    if n < block:
        raise ValueError(f"Need at least {block} values for blocks of {block}")
    n_blocks = -(-n // block)
    starts = rng.integers(0, n - block + 1, size=(n_resamples, n_blocks))
    idx = starts[..., None] + np.arange(block)
    return idx.reshape(n_resamples, -1)[:, :n]


def _pearson_rows(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Pearson correlation of each row pair; NaN where a row has no variance."""
    xc = x - x.mean(axis=1, keepdims=True)
    yc = y - y.mean(axis=1, keepdims=True)
    num = (xc * yc).sum(axis=1)
    den = np.sqrt((xc**2).sum(axis=1) * (yc**2).sum(axis=1))
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(den > 1e-12, num / den, np.nan)


def _slope_rows(y: np.ndarray, x: np.ndarray, t: np.ndarray | None) -> np.ndarray:
    """OLS slope of y on x per row, with an intercept and optionally a t term."""
    yc = y - y.mean(axis=1, keepdims=True)
    xc = x - x.mean(axis=1, keepdims=True)
    sxx, sxy = (xc**2).sum(axis=1), (xc * yc).sum(axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        if t is None:
            return np.where(sxx > 1e-12, sxy / sxx, np.nan)
        tc = t - t.mean(axis=1, keepdims=True)
        stt, sxt, syt = (
            (tc**2).sum(axis=1),
            (xc * tc).sum(axis=1),
            (yc * tc).sum(axis=1),
        )
        det = sxx * stt - sxt**2
        scale = sxx * stt
        return np.where(det > 1e-9 * scale, (sxy * stt - syt * sxt) / det, np.nan)


def resample_statistics(pairs: pd.DataFrame, idx: np.ndarray) -> dict[str, np.ndarray]:
    """All four statistics on each resample of the paired years."""
    sss = pairs["sss"].to_numpy(dtype=float)[idx]
    sic = pairs["sic"].to_numpy(dtype=float)[idx]
    years = pairs.index.to_numpy(dtype=float)[idx] - TREND_ORIGIN
    return {
        "pearson": _pearson_rows(sss, sic),
        "spearman": _pearson_rows(
            stats.rankdata(sss, axis=1), stats.rankdata(sic, axis=1)
        ),
        "slope_simple": _slope_rows(sss, sic, None),
        "slope_trend": _slope_rows(sss, sic, years),
    }


def bootstrap_window(
    pairs: pd.DataFrame,
    rng: np.random.Generator,
    n_resamples: int = N_RESAMPLES,
    n_tests: int = len(WINDOWS),
) -> list[dict[str, float]]:
    """Percentile intervals of the four statistics for one window."""
    wide = 1 - ALPHA / n_tests
    if len(pairs) < MIN_YEARS_FOR_BOOTSTRAP:
        return [
            {"statistic": s, "estimate": np.nan, "n_valid_resamples": 0,
             "ci95_low": np.nan, "ci95_high": np.nan,
             "ci_bonf_low": np.nan, "ci_bonf_high": np.nan}
            for s in STATISTICS
        ]  # fmt: skip
    idx = block_indices(len(pairs), rng, n_resamples)
    estimates = resample_statistics(pairs, np.arange(len(pairs))[None, :])
    resampled = resample_statistics(pairs, idx)
    rows = []
    for name in STATISTICS:
        values = resampled[name][np.isfinite(resampled[name])]
        lo95, hi95, lo_b, hi_b = (
            np.quantile(values, [0.025, 0.975, (1 - wide) / 2, (1 + wide) / 2])
            if len(values)
            else [np.nan] * 4
        )
        rows.append(
            {
                "statistic": name,
                "estimate": float(estimates[name][0]),
                "n_valid_resamples": len(values),
                "ci95_low": lo95,
                "ci95_high": hi95,
                "ci_bonf_low": lo_b,
                "ci_bonf_high": hi_b,
            }
        )
    return rows


def bootstrap_table(
    anomalies: pd.DataFrame, n_resamples: int = N_RESAMPLES, seed: int = SEED
) -> pd.DataFrame:
    """Bootstrap intervals for every configuration, window and statistic."""
    rng = np.random.default_rng(seed)
    sss = anomalies[anomalies["variable"] == "sss"]
    configs = list(
        sss[["rule", "min_coverage"]].drop_duplicates().itertuples(index=False)
    )
    rows = []
    for rule, threshold in tqdm(configs, desc="Bootstrap"):
        for window in WINDOWS:
            pairs = paired_years(anomalies, window, rule, threshold)
            for row in bootstrap_window(pairs, rng, n_resamples):
                rows.append(
                    {"rule": rule, "min_coverage": threshold, "window": window.name,
                     "role": window.role, "n": len(pairs), **row}
                )  # fmt: skip
    return pd.DataFrame(rows)


def holm_p_values(
    correlations: pd.DataFrame, regressions: pd.DataFrame
) -> pd.DataFrame:
    """Holm-adjusted p-values keyed like the bootstrap statistics."""
    keys = ["rule", "min_coverage", "window"]
    corr = correlations[[*keys, "method", "p_holm"]].rename(
        columns={"method": "statistic"}
    )
    reg = regressions[[*keys, "model", "p_holm"]].assign(
        statistic=lambda d: "slope_" + d["model"]
    )
    return pd.concat([corr, reg.drop(columns="model")], ignore_index=True)


def combine(boot: pd.DataFrame, p_holm: pd.DataFrame) -> pd.DataFrame:
    """Add Holm p-values and the conservative ``robust`` verdict."""
    keys = ["rule", "min_coverage", "window", "statistic"]
    out = boot.merge(p_holm, on=keys, how="left", validate="one_to_one")
    excludes_zero = (out["ci_bonf_low"] > 0) | (out["ci_bonf_high"] < 0)
    out["significant_holm"] = out["p_holm"] < ALPHA
    out["ci_bonf_excludes_zero"] = excludes_zero
    out["robust"] = out["significant_holm"] & excludes_zero
    out["main_config"] = (out["rule"] == MAIN_RULE.name) & np.isclose(
        out["min_coverage"], MIN_COVERAGE
    )
    return out


def main(processed: Path = DEFAULT_PROCESSED_DIR) -> None:
    anomalies = pd.read_csv(processed / "anomalies_monthly.csv", parse_dates=["time"])
    p_holm = holm_p_values(correlation_table(anomalies), regression_table(anomalies))
    table = combine(bootstrap_table(anomalies), p_holm)
    table.to_csv(processed / "association_bootstrap.csv", index=False)

    print(
        f"Main configuration ({MAIN_RULE.name}, coverage >= {MIN_COVERAGE:.0%}); "
        f"{N_RESAMPLES} resamples, blocks of {BLOCK_LENGTH} years"
    )
    print(
        "window   statistic     estimate        95% CI          Bonferroni CI    p_holm"
    )
    for r in table[table["main_config"]].itertuples():
        print(
            f"{r.window:8s} {r.statistic:12s} {r.estimate:+8.3f}"
            f"  [{r.ci95_low:+7.3f}, {r.ci95_high:+7.3f}]"
            f"  [{r.ci_bonf_low:+7.3f}, {r.ci_bonf_high:+7.3f}]"
            f"  {r.p_holm:6.3f}{'  ROBUST' if r.robust else ''}"
        )
    print(
        f"Robust results: {int(table['robust'].sum())} of {len(table)} "
        f"(main configuration: {int(table.loc[table['main_config'], 'robust'].sum())})"
    )
    print(f"Table written to {processed / 'association_bootstrap.csv'}")


if __name__ == "__main__":
    main()
