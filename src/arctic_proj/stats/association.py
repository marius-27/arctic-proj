"""Correlations between regional SSS and SIC anomalies on predefined windows.

Everything here was fixed in the protocol (section 8) before it was run on
real data:

- six tests: September SSS anomaly against the SIC anomaly of September,
  August, July and June of the same year (lags 0-3, main), and August and
  October SSS against SIC of the same month (lag 0, secondary);
- Pearson and Spearman correlations between years;
- autocorrelation control through the effective sample size
  N_eff = N (1 - r1 r2) / (1 + r1 r2) (Bretherton et al. 1999), with r1, r2
  the lag-1 autocorrelations of the two series between consecutive valid
  years and a negative product set to 0; p-values from a t-test with
  N_eff - 2 degrees of freedom;
- Holm-Bonferroni over the six tests, per method, at ALPHA = 0.05.

Each configuration (ice rule, coverage threshold) is a separate family of
six tests. The main one is the protocol's main configuration; the others
are sensitivity analyses.

Run ``uv run python -m arctic_proj.stats.association`` after
``arctic_proj.surface.anomalies`` to write ``association_correlations.csv``.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from arctic_proj.data.grid import DEFAULT_PROCESSED_DIR
from arctic_proj.surface.masking import MAIN_RULE
from arctic_proj.surface.seasonal import MIN_COVERAGE

ALPHA = 0.05
METHODS = ("pearson", "spearman")


@dataclass(frozen=True)
class AssociationWindow:
    """SSS anomaly of ``sss_month`` against SIC anomaly ``lag`` months earlier."""

    name: str
    sss_month: int
    lag: int
    role: str  # "main" or "secondary"

    def __post_init__(self) -> None:
        if not 0 <= self.lag <= 3:
            raise ValueError("Lags are limited to 0-3 months")
        if self.sss_month - self.lag < 1:
            raise ValueError("The SIC month must lie in the same calendar year")
        if self.role not in {"main", "secondary"}:
            raise ValueError(f"Unknown role {self.role!r}")

    @property
    def sic_month(self) -> int:
        return self.sss_month - self.lag


WINDOWS = (
    AssociationWindow("sep_lag0", 9, 0, "main"),
    AssociationWindow("sep_lag1", 9, 1, "main"),
    AssociationWindow("sep_lag2", 9, 2, "main"),
    AssociationWindow("sep_lag3", 9, 3, "main"),
    AssociationWindow("aug_lag0", 8, 0, "secondary"),
    AssociationWindow("oct_lag0", 10, 0, "secondary"),
)
"""The six predefined tests; no other window is tested as a hypothesis."""


def paired_years(
    anomalies: pd.DataFrame, window: AssociationWindow, rule: str, min_coverage: float
) -> pd.DataFrame:
    """Years where both anomalies of a window exist, indexed by year."""
    month = anomalies["time"].dt.month
    sss = anomalies[
        (anomalies["variable"] == "sss")
        & (anomalies["rule"] == rule)
        & np.isclose(anomalies["min_coverage"], min_coverage)
        & (month == window.sss_month)
    ]
    sic = anomalies[(anomalies["variable"] == "sic") & (month == window.sic_month)]
    pairs = pd.DataFrame(
        {
            "sss": sss.set_index(sss["time"].dt.year)["anomaly"],
            "sic": sic.set_index(sic["time"].dt.year)["anomaly"],
        }
    ).dropna()
    pairs.index.name = "year"
    return pairs.sort_index()


def lag1_autocorrelation(series: pd.Series) -> float:
    """Correlation between values of consecutive years present in ``series``.

    The index holds years; pairs straddling a missing year are not used.
    NaN with fewer than three pairs or no variance.
    """
    s = series.dropna().sort_index()
    nxt = s.reindex(s.index + 1)
    ok = nxt.notna().to_numpy()
    x, y = s.to_numpy()[ok], nxt.to_numpy()[ok]
    if len(x) < 3 or np.std(x) == 0 or np.std(y) == 0:
        return np.nan
    return float(np.corrcoef(x, y)[0, 1])


def effective_n(n: int, r1: float, r2: float) -> float:
    """Bretherton et al. (1999) effective sample size of a correlation.

    An unknown (NaN) or negative product r1 * r2 is treated as 0, so the
    result never exceeds ``n``.
    """
    product = r1 * r2
    if not np.isfinite(product) or product < 0:
        product = 0.0
    return n * (1 - product) / (1 + product)


def correlation_p_value(r: float, n_eff: float) -> float:
    """Two-sided p-value of a correlation with ``n_eff - 2`` degrees of freedom."""
    dof = n_eff - 2
    if not np.isfinite(r) or dof <= 0:
        return np.nan
    r = float(np.clip(r, -1 + 1e-15, 1 - 1e-15))
    t = r * np.sqrt(dof / (1 - r**2))
    return float(2 * stats.t.sf(abs(t), dof))


def correlate(x: pd.Series, y: pd.Series, method: str) -> dict[str, float]:
    """Correlation of two series sharing a year index, with autocorrelation control.

    Spearman is Pearson on ranks; the autocorrelations then use the ranks too.
    """
    if method not in METHODS:
        raise ValueError(f"Unknown method {method!r}")
    if method == "spearman":
        x = pd.Series(stats.rankdata(x), index=x.index)
        y = pd.Series(stats.rankdata(y), index=y.index)
    n = len(x)
    if n < 3 or x.std() == 0 or y.std() == 0:
        r = np.nan
    else:
        r = float(np.corrcoef(x, y)[0, 1])
    r1, r2 = lag1_autocorrelation(x), lag1_autocorrelation(y)
    n_eff = effective_n(n, r1, r2)
    return {
        "n": n,
        "r": r,
        "r1_sss": r1,
        "r1_sic": r2,
        "n_eff": n_eff,
        "p_naive": correlation_p_value(r, n),
        "p_eff": correlation_p_value(r, n_eff),
    }


def holm(p_values) -> np.ndarray:
    """Holm-Bonferroni adjusted p-values; NaN stays NaN and is not counted."""
    p = np.asarray(p_values, dtype=float)
    out = np.full(p.shape, np.nan)
    ok = np.flatnonzero(np.isfinite(p))
    m = len(ok)
    order = ok[np.argsort(p[ok], kind="stable")]
    running = 0.0
    for i, idx in enumerate(order):
        running = max(running, (m - i) * p[idx])
        out[idx] = min(running, 1.0)
    return out


def correlation_table(anomalies: pd.DataFrame) -> pd.DataFrame:
    """All six tests, both methods, for every ice rule and coverage threshold."""
    sss = anomalies[anomalies["variable"] == "sss"]
    configs = sss[["rule", "min_coverage"]].drop_duplicates().itertuples(index=False)
    rows = []
    for rule, threshold in configs:
        for method in METHODS:
            family = []
            for window in WINDOWS:
                pairs = paired_years(anomalies, window, rule, threshold)
                family.append(
                    {
                        "rule": rule,
                        "min_coverage": threshold,
                        "main_config": rule == MAIN_RULE.name
                        and np.isclose(threshold, MIN_COVERAGE),
                        "method": method,
                        "window": window.name,
                        "role": window.role,
                        "sss_month": window.sss_month,
                        "sic_month": window.sic_month,
                        "lag": window.lag,
                        "first_year": pairs.index.min() if len(pairs) else np.nan,
                        "last_year": pairs.index.max() if len(pairs) else np.nan,
                        **correlate(pairs["sss"], pairs["sic"], method),
                    }
                )
            p_holm = holm([row["p_eff"] for row in family])
            for row, p in zip(family, p_holm, strict=True):
                row["p_holm"] = p
                row["significant"] = bool(p < ALPHA)
            rows.extend(family)
    return pd.DataFrame(rows)


def main(processed: Path = DEFAULT_PROCESSED_DIR) -> None:
    anomalies = pd.read_csv(processed / "anomalies_monthly.csv", parse_dates=["time"])
    table = correlation_table(anomalies)
    table.to_csv(processed / "association_correlations.csv", index=False)

    main_rows = table[table["main_config"]]
    print(f"Main configuration ({MAIN_RULE.name}, coverage >= {MIN_COVERAGE:.0%})")
    print("method    window    n  n_eff      r  p_naive   p_eff  p_holm")
    for row in main_rows.itertuples():
        print(
            f"{row.method:9s} {row.window:8s} {row.n:3d} {row.n_eff:6.1f} {row.r:+6.2f}"
            f" {row.p_naive:8.4f} {row.p_eff:7.4f} {row.p_holm:7.4f}"
            f"{'  *' if row.significant else ''}"
        )
    sens = table[~table["main_config"]]
    print(
        f"Sensitivity: {int(sens['significant'].sum())} of {len(sens)} tests "
        f"significant after Holm (alpha {ALPHA})"
    )
    print(f"Table written to {processed / 'association_correlations.csv'}")


if __name__ == "__main__":
    main()
