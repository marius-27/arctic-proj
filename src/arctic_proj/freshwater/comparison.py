"""Compare TOPAZ freshwater content with WHOI and published values.

Rules fixed in the protocol (section 8) before this was run:

- each year is the mean of July-October, the months of the published
  hydrographic profiles; the annual mean is a sensitivity check;
- TOPAZ minus WHOI over the common years: mean difference, RMSD, Pearson
  correlation with and without the linear trend of each series;
- linear trends of both over 2003-2016 and 2003-2023; the SSS record ends
  in 2021, so its second period is 2003-2021;
- the September SSS anomaly trend over the same periods is compared with
  the FWC trends by sign only: SSS and FWC are different quantities.

A trend's p-value uses N_eff = N (1 - r1) / (1 + r1), with r1 the lag-1
autocorrelation of the residuals: the effective sample size of the
association tests with time, whose autocorrelation is 1, as one series.

Run ``uv run python -m arctic_proj.freshwater.comparison`` after
``arctic_proj.freshwater.fwc``, ``arctic_proj.freshwater.benchmarks`` and
``arctic_proj.surface.anomalies`` to write the ``comparison_fwc_*.csv``
tables.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from arctic_proj.data.grid import DEFAULT_PROCESSED_DIR
from arctic_proj.freshwater.benchmarks import BENCHMARK_MONTHS, PUBLISHED, Benchmark
from arctic_proj.stats.association import (
    correlate,
    correlation_p_value,
    effective_n,
    lag1_autocorrelation,
)
from arctic_proj.stats.regression import detrend, ols
from arctic_proj.surface.masking import MAIN_RULE
from arctic_proj.surface.seasonal import MIN_COVERAGE

TREND_PERIODS = ((2003, 2016), (2003, 2023))
WINDOWS = {"jul_oct": BENCHMARK_MONTHS, "annual": tuple(range(1, 13))}
MAIN_WINDOW = "jul_oct"
SSS_TREND_MONTH = 9


def yearly_mean(monthly: pd.DataFrame, value: str, months: tuple) -> pd.Series:
    """Mean of ``value`` over ``months``, only for years that have them all."""
    rows = monthly[monthly["time"].dt.month.isin(months)].dropna(subset=[value])
    grouped = rows.groupby(rows["time"].dt.year)[value]
    out = grouped.mean()[grouped.count() == len(months)]
    out.index.name = "year"
    return out


def agreement(model: pd.Series, reference: pd.Series) -> dict[str, float]:
    """Difference and correlation of two yearly series on their common years."""
    pairs = pd.DataFrame({"model": model, "reference": reference}).dropna()
    difference = pairs["model"] - pairs["reference"]
    raw = correlate(pairs["model"], pairs["reference"], "pearson")
    flat = correlate(detrend(pairs["model"]), detrend(pairs["reference"]), "pearson")
    return {
        "first_year": pairs.index.min(),
        "last_year": pairs.index.max(),
        "n": len(pairs),
        "mean_difference": difference.mean(),
        "relative_difference": difference.mean() / pairs["reference"].mean(),
        "rmsd": float(np.sqrt((difference**2).mean())),
        "r": raw["r"],
        "n_eff": raw["n_eff"],
        "p": raw["p_eff"],
        "r_detrended": flat["r"],
        "n_eff_detrended": flat["n_eff"],
        # Removing the trends costs one more degree of freedom.
        "p_detrended": correlation_p_value(flat["r"], flat["n_eff"] - 1),
    }


def linear_trend(series: pd.Series, first: int, last: int) -> dict[str, float]:
    """Slope per year, its standard error and effective-N p-value."""
    s = series.dropna().loc[first:last]
    n = len(s)
    years = s.index.to_numpy(dtype=float)
    n_eff = effective_n(n, lag1_autocorrelation(detrend(s)), 1.0)
    x = np.column_stack([np.ones(n), years - first])
    fit = ols(x, s.to_numpy(dtype=float), n_eff)
    return {
        "first_year": first,
        "last_year": last,
        "n": n,
        "n_eff": n_eff,
        "slope_per_year": fit["coef"][1],
        "se": fit["se"][1],
        "p": fit["p"][1],
    }


def trend_table(series: dict[str, tuple[str, pd.Series]]) -> pd.DataFrame:
    """Trends of named (unit, series) pairs over the protocol periods."""
    return pd.DataFrame(
        [
            {
                "series": name,
                "unit": f"{unit} per year",
                **linear_trend(s, first, min(last, int(s.dropna().index.max()))),
            }
            for first, last in TREND_PERIODS
            for name, (unit, s) in series.items()
        ]
    )


def benchmark_value(series: pd.Series, benchmark: Benchmark) -> float:
    """The quantity a published benchmark states, taken from ``series``.

    A volume is the mean over the benchmark's years; a change is last minus
    first year. NaN when a needed year is missing.
    """
    first, last = benchmark.first_year, benchmark.last_year
    if benchmark.kind == "change":
        return float(series.get(last, np.nan) - series.get(first, np.nan))
    return float(series.reindex(range(first, last + 1)).mean(skipna=False))


def benchmark_table(topaz: pd.Series, whoi: pd.Series) -> pd.DataFrame:
    """Published values next to the same quantity from TOPAZ and WHOI."""
    rows = []
    for b in PUBLISHED:
        value = benchmark_value(topaz, b)
        rows.append(
            {
                "benchmark": b.name,
                "first_year": b.first_year,
                "last_year": b.last_year,
                "published_km3": b.value_km3,
                "uncertainty_km3": b.uncertainty_km3,
                "topaz_km3": value,
                "whoi_file_km3": benchmark_value(whoi, b),
                "topaz_within_uncertainty": None
                if b.uncertainty_km3 is None or np.isnan(value)
                else bool(abs(value - b.value_km3) <= b.uncertainty_km3),
                "source": b.source,
            }
        )
    return pd.DataFrame(rows)


def september_sss(anomalies: pd.DataFrame) -> pd.Series:
    """September SSS anomalies of the main configuration, by year."""
    rows = anomalies[
        (anomalies["variable"] == "sss")
        & (anomalies["rule"] == MAIN_RULE.name)
        & np.isclose(anomalies["min_coverage"], MIN_COVERAGE)
        & (anomalies["time"].dt.month == SSS_TREND_MONTH)
    ]
    return rows.set_index(rows["time"].dt.year)["anomaly"].dropna().sort_index()


def main(processed: Path = DEFAULT_PROCESSED_DIR) -> None:
    monthly = pd.read_csv(processed / "fwc_regional_monthly.csv", parse_dates=["time"])
    whoi = pd.read_csv(processed / "benchmark_fwc_whoi.csv", index_col="year")
    anomalies = pd.read_csv(processed / "anomalies_monthly.csv", parse_dates=["time"])

    topaz = {w: yearly_mean(monthly, "fwc_km3", m) for w, m in WINDOWS.items()}
    metres = yearly_mean(monthly, "mean_fwc_m", WINDOWS[MAIN_WINDOW])
    whoi_metres = whoi["fwc_km3"] / whoi["area_km2"] * 1000.0
    agree = pd.DataFrame(
        [
            {"window": w, "unit": "km3", **agreement(s, whoi["fwc_km3"])}
            for w, s in topaz.items()
        ]
        + [{"window": MAIN_WINDOW, "unit": "m", **agreement(metres, whoi_metres)}]
    )
    trends = trend_table(
        {
            "topaz_jul_oct": ("km3", topaz["jul_oct"]),
            "topaz_annual": ("km3", topaz["annual"]),
            "whoi": ("km3", whoi["fwc_km3"]),
            "sss_september_anomaly": ("psu", september_sss(anomalies)),
        }
    )
    published = benchmark_table(topaz[MAIN_WINDOW], whoi["fwc_km3"])
    yearly = pd.DataFrame(
        {
            "topaz_jul_oct_km3": topaz["jul_oct"],
            "topaz_annual_km3": topaz["annual"],
            "whoi_km3": whoi["fwc_km3"],
        }
    )
    yearly.to_csv(processed / "comparison_fwc_yearly.csv")
    agree.to_csv(processed / "comparison_fwc_agreement.csv", index=False)
    trends.to_csv(processed / "comparison_fwc_trends.csv", index=False)
    published.to_csv(processed / "comparison_fwc_published.csv", index=False)

    print("TOPAZ minus WHOI")
    for r in agree.itertuples():
        print(
            f"  {r.window:8s} {r.first_year}-{r.last_year} "
            f"mean {r.mean_difference:+9.2f} {r.unit} ({r.relative_difference:+.1%})"
            f"  RMSD {r.rmsd:8.2f}  r {r.r:+.2f} (n_eff {r.n_eff:.1f}, p {r.p:.3f})"
            f"  detrended {r.r_detrended:+.2f} (p {r.p_detrended:.3f})"
        )
    print("Trends per year (SSS compared with FWC by sign only)")
    for r in trends.itertuples():
        print(
            f"  {r.first_year}-{r.last_year} {r.series:22s} n {r.n:2d}"
            f"  n_eff {r.n_eff:5.1f}  {r.slope_per_year:+9.3f} +/- {r.se:.3f}"
            f"  p {r.p:.3f}"
        )
    print("Published values (km3)")
    for r in published.itertuples():
        print(
            f"  {r.benchmark:17s} published {r.published_km3:7,.0f}"
            f"  TOPAZ {r.topaz_km3:7,.0f}  WHOI file {r.whoi_file_km3:7,.0f}"
            f"  within uncertainty: {r.topaz_within_uncertainty}"
        )
    print(f"Tables written to {processed}")


if __name__ == "__main__":
    main()
