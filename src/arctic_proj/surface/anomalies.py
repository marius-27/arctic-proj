"""Regional monthly and seasonal anomalies of SSS and sea ice concentration.

Following the protocol (section 7):

    SSS'(t, m) = SSS(t, m) - climatology of month m
    SIC'(t, m) = SIC(t, m) - climatology of month m

Climatologies come from climatology.monthly_climatology (reference period
2010-2021, at least 5 valid years). A month gets an anomaly only if its own
value is valid (for SSS: coverage threshold met) and its calendar month has
a usable climatology. Years outside the reference period get anomalies too,
always relative to the reference climatology.

A seasonal anomaly is the mean of the valid monthly anomalies of that
season, with ``n_valid_months`` recorded as in seasonal.seasonal_means.

SSS and SIC are kept separate here; their association is tested later.

Run ``uv run python -m arctic_proj.surface.anomalies`` to write the tables to
``data/processed/``.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

from arctic_proj.data.grid import DEFAULT_PROCESSED_DIR
from arctic_proj.surface.climatology import (
    MIN_YEARS,
    REFERENCE_PERIOD,
    monthly_climatology,
)
from arctic_proj.surface.masking import ALL_RULES, MAIN_RULE
from arctic_proj.surface.seasonal import (
    COVERAGE_SENSITIVITY,
    MIN_COVERAGE,
    apply_min_coverage,
    monthly_from_daily,
    regional_sic_daily,
    regional_sss,
    seasonal_means,
)


def monthly_anomalies(
    monthly: pd.DataFrame,
    value: str,
    valid: str | None = None,
    period=REFERENCE_PERIOD,
    min_years: int = MIN_YEARS,
) -> pd.DataFrame:
    """Add the month's climatology and anomaly to a monthly table.

    New columns: ``climatology``, ``clim_years``, ``clim_usable`` and
    ``anomaly`` (NaN where the value is missing or invalid, or the month's
    climatology is not usable).
    """
    clim = monthly_climatology(monthly, value, valid, period, min_years)
    clim = clim[["month", "mean", "n_years", "usable"]].rename(
        columns={
            "mean": "climatology",
            "n_years": "clim_years",
            "usable": "clim_usable",
        }
    )
    out = monthly.copy()
    out["month"] = out["time"].dt.month
    out = out.merge(clim, on="month", how="left", validate="many_to_one")
    ok = out[value].notna() & out["clim_usable"]
    if valid is not None:
        ok &= out[valid].astype(bool)
    out["anomaly"] = (out[value] - out["climatology"]).where(ok)
    return out.drop(columns="month")


def seasonal_anomalies(monthly: pd.DataFrame) -> pd.DataFrame:
    """Seasonal means of the monthly ``anomaly`` column."""
    return seasonal_means(monthly, "anomaly")


def build_anomalies(
    sss_monthly: pd.DataFrame, sic_monthly: pd.DataFrame
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Monthly and seasonal anomaly tables (long format) for SSS and SIC.

    ``sss_monthly`` is the output of seasonal.regional_sss (all rules);
    ``sic_monthly`` has ``time`` and ``sic`` columns.
    """
    monthly, seasonal = [], []
    for threshold in (MIN_COVERAGE, *COVERAGE_SENSITIVITY):
        flagged = apply_min_coverage(sss_monthly, threshold)
        for rule in ALL_RULES:
            per_rule = flagged[flagged["rule"] == rule.name].reset_index(drop=True)
            a = monthly_anomalies(per_rule, "sss", valid="valid")
            a = a.rename(columns={"sss": "value"})
            a.insert(0, "variable", "sss")
            monthly.append(a)
            s = seasonal_anomalies(a)
            s.insert(0, "variable", "sss")
            s["rule"], s["min_coverage"] = rule.name, threshold
            seasonal.append(s)

    a = monthly_anomalies(sic_monthly, "sic").rename(columns={"sic": "value"})
    a.insert(0, "variable", "sic")
    a["rule"], a["min_coverage"] = "none", np.nan
    monthly.append(a)
    s = seasonal_anomalies(a)
    s.insert(0, "variable", "sic")
    s["rule"], s["min_coverage"] = "none", np.nan
    seasonal.append(s)

    columns = [
        "variable", "rule", "min_coverage", "time", "value", "coverage", "valid",
        "n_days", "climatology", "clim_years", "clim_usable", "anomaly",
    ]  # fmt: skip
    monthly_table = pd.concat(monthly, ignore_index=True).reindex(columns=columns)
    return monthly_table, pd.concat(seasonal, ignore_index=True)


def september_by_year(monthly: pd.DataFrame) -> pd.DataFrame:
    """September rows of a monthly table, indexed by year."""
    sep = monthly[monthly["time"].dt.month == 9]
    return sep.set_index(sep["time"].dt.year)


def main(processed: Path = DEFAULT_PROCESSED_DIR) -> None:
    with (
        xr.open_dataset(processed / "sss_monthly_common.nc") as sss,
        xr.open_dataset(processed / "sss_ice_masks.nc") as masks,
        xr.open_dataset(processed / "region_common.nc") as region,
        xr.open_dataset(processed / "sic_daily_common.nc") as sic_daily,
    ):
        sss_monthly = regional_sss(sss, masks, region)
        sic_monthly = monthly_from_daily(regional_sic_daily(sic_daily, region))

    monthly, seasonal = build_anomalies(sss_monthly, sic_monthly)
    monthly.to_csv(processed / "anomalies_monthly.csv", index=False)
    seasonal.to_csv(processed / "anomalies_seasonal.csv", index=False)

    main_sss = monthly[
        (monthly["variable"] == "sss")
        & (monthly["rule"] == MAIN_RULE.name)
        & (monthly["min_coverage"] == MIN_COVERAGE)
    ]
    sic = monthly[monthly["variable"] == "sic"]
    print(f"September anomalies (SSS: {MAIN_RULE.name}, >= {MIN_COVERAGE:.0%})")
    print("year   SSS'    SIC' (%)")
    sss_sep, sic_sep = september_by_year(main_sss), september_by_year(sic)
    for year in sss_sep.index:
        s, c = sss_sep.loc[year, "anomaly"], sic_sep["anomaly"].get(year, np.nan)
        s_text = f"{s:+6.2f}" if pd.notna(s) else f"{'-':>6s}"
        c_text = f"{c:+7.1f}" if pd.notna(c) else f"{'-':>7s}"
        print(f"{year}  {s_text}  {c_text}")
    n = main_sss["anomaly"].notna().sum()
    print(f"SSS months with an anomaly: {n}; SIC: {sic['anomaly'].notna().sum()}")
    print(f"Tables written to {processed}")


if __name__ == "__main__":
    main()
