"""Lagged regressions of SSS anomalies on SIC anomalies, with a time term.

For each of the six predefined windows (association.WINDOWS), two ordinary
least squares models are fitted between years:

    simple: SSS'(y) = a + b SIC'(y, lag)
    trend:  SSS'(y) = a + b SIC'(y, lag) + c (y - 2010)

The seasonal term is already in the anomalies: each is taken from the
climatology of its own calendar month, and each window holds one month.
The trend model asks whether the association survives a common linear
change over the years, such as more ice and fresher samples in the 1990s.

Standard errors and p-values use N_eff - k degrees of freedom (see
``ols``), with N_eff the Bretherton et al. (1999)
effective sample size of the SSS and SIC series and k the number of
coefficients. In the trend model the SIC slope equals that of detrended
SSS on detrended SIC (Frisch-Waugh), so N_eff uses the lag-1
autocorrelations of the two series after removing their linear trend; a
shared trend would otherwise push both towards 1 and leave no degrees of
freedom. Holm-Bonferroni is applied over the six windows, per model,
to the p-value of the SIC slope ``b``.

Run ``uv run python -m arctic_proj.stats.regression`` after
``arctic_proj.surface.anomalies`` to write ``association_regressions.csv``.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from arctic_proj.data.grid import DEFAULT_PROCESSED_DIR
from arctic_proj.stats.association import (
    ALPHA,
    WINDOWS,
    effective_n,
    holm,
    lag1_autocorrelation,
    paired_years,
)
from arctic_proj.surface.masking import MAIN_RULE
from arctic_proj.surface.seasonal import MIN_COVERAGE

TREND_ORIGIN = 2010
MODELS = ("simple", "trend")


def design_matrix(pairs: pd.DataFrame, model: str) -> np.ndarray:
    """Columns: intercept, SIC anomaly and, for ``trend``, years since 2010."""
    if model not in MODELS:
        raise ValueError(f"Unknown model {model!r}")
    columns = [np.ones(len(pairs)), pairs["sic"].to_numpy(dtype=float)]
    if model == "trend":
        columns.append(pairs.index.to_numpy(dtype=float) - TREND_ORIGIN)
    return np.column_stack(columns)


def ols(x: np.ndarray, y: np.ndarray, n_eff: float | None = None) -> dict:
    """Least squares fit with standard errors and two-sided p-values.

    With ``n_eff`` the residual variance is spread over ``n_eff - k``
    instead of ``n - k`` independent values: standard errors grow by
    sqrt((n - k) / (n_eff - k)) and p-values use ``n_eff - k`` degrees of
    freedom. For one predictor this gives exactly the effective-N p-value
    of the correlation (association.correlation_p_value).
    """
    n, k = x.shape
    nan = np.full(k, np.nan)
    if n <= k or np.linalg.matrix_rank(x) < k:
        return {"coef": nan, "se": nan, "p": nan, "r2": np.nan}
    coef, *_ = np.linalg.lstsq(x, y, rcond=None)
    resid = y - x @ coef
    total = ((y - y.mean()) ** 2).sum()
    r2 = 1 - (resid @ resid) / total if total > 0 else np.nan
    dof = (n if n_eff is None else min(n_eff, n)) - k
    if dof <= 0:
        return {"coef": coef, "se": nan, "p": nan, "r2": r2}
    sigma2 = resid @ resid / dof
    se = np.sqrt(np.diag(sigma2 * np.linalg.inv(x.T @ x)))
    with np.errstate(divide="ignore", invalid="ignore"):
        p = 2 * stats.t.sf(np.abs(coef / se), dof)
    return {"coef": coef, "se": se, "p": p, "r2": r2}


def detrend(series: pd.Series) -> pd.Series:
    """Residuals of a series (indexed by year) after a linear fit on the year."""
    if len(series) < 3:
        return series - series.mean()
    years = series.index.to_numpy(dtype=float)
    slope, intercept = np.polyfit(years, series.to_numpy(dtype=float), 1)
    return series - (intercept + slope * years)


def fit_window(pairs: pd.DataFrame, model: str) -> dict[str, float]:
    """Fit one model on the paired years of a window."""
    x = design_matrix(pairs, model)
    n = len(pairs)
    sss, sic = pairs["sss"], pairs["sic"]
    if model == "trend":
        sss, sic = detrend(sss), detrend(sic)
    n_eff = effective_n(n, lag1_autocorrelation(sss), lag1_autocorrelation(sic))
    y = pairs["sss"].to_numpy(dtype=float)
    fit, naive = ols(x, y, n_eff), ols(x, y)
    out = {
        "n": n,
        "n_eff": n_eff,
        "slope_sic": fit["coef"][1],
        "se_sic": fit["se"][1],
        "p_naive": naive["p"][1],
        "p_eff": fit["p"][1],
        "r2": fit["r2"],
        "trend_per_decade": np.nan,
        "p_trend": np.nan,
    }
    if model == "trend":
        out["trend_per_decade"] = 10 * fit["coef"][2]
        out["p_trend"] = fit["p"][2]
    return out


def regression_table(anomalies: pd.DataFrame) -> pd.DataFrame:
    """Both models on the six windows, for every ice rule and coverage threshold."""
    sss = anomalies[anomalies["variable"] == "sss"]
    configs = sss[["rule", "min_coverage"]].drop_duplicates().itertuples(index=False)
    rows = []
    for rule, threshold in configs:
        main_config = rule == MAIN_RULE.name and bool(
            np.isclose(threshold, MIN_COVERAGE)
        )
        pairs = {w.name: paired_years(anomalies, w, rule, threshold) for w in WINDOWS}
        for model in MODELS:
            family = [
                {
                    "rule": rule,
                    "min_coverage": threshold,
                    "main_config": main_config,
                    "model": model,
                    "window": w.name,
                    "role": w.role,
                    "lag": w.lag,
                    **fit_window(pairs[w.name], model),
                }
                for w in WINDOWS
            ]
            p_holm = holm([row["p_eff"] for row in family])
            for row, p in zip(family, p_holm, strict=True):
                row["p_holm"] = p
                row["significant"] = bool(p < ALPHA)
            rows.extend(family)
    return pd.DataFrame(rows)


def main(processed: Path = DEFAULT_PROCESSED_DIR) -> None:
    anomalies = pd.read_csv(processed / "anomalies_monthly.csv", parse_dates=["time"])
    table = regression_table(anomalies)
    table.to_csv(processed / "association_regressions.csv", index=False)

    print(f"Main configuration ({MAIN_RULE.name}, coverage >= {MIN_COVERAGE:.0%})")
    print("model   window    n  n_eff  b (psu/%SIC)  p_eff  p_holm  trend/dec p_trend")
    for row in table[table["main_config"]].itertuples():
        trend = (
            f"{row.trend_per_decade:+9.3f} {row.p_trend:7.4f}"
            if row.model == "trend"
            else f"{'':9s} {'':7s}"
        )
        print(
            f"{row.model:7s} {row.window:8s} {row.n:3d} {row.n_eff:6.1f}"
            f" {row.slope_sic:+12.4f} {row.p_eff:7.4f} {row.p_holm:7.4f}  {trend}"
            f"{'  *' if row.significant else ''}"
        )
    print(f"Table written to {processed / 'association_regressions.csv'}")


if __name__ == "__main__":
    main()
