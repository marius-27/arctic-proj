"""Regional monthly and seasonal series of SSS and sea ice concentration.

Regional means are area-weighted over the Beaufort Gyre Region, each cell
weighing ``cell area * valid fraction`` (see grid.area_weighted_mean).

SSS: ice-contaminated samples are removed with each ice-mask rule first. A
month's regional SSS counts only if the valid, ice-free share of the region
reaches MIN_COVERAGE (10 %, fixed 2026-12-24 before any association test);
results are also produced for COVERAGE_SENSITIVITY.

SIC: the regional mean is computed for every day, then averaged by month.

Seasons follow the sea ice cycle (fixed 2026-12-24) and never cross a year
boundary, so every season belongs to one calendar year:

    winter Jan-Apr, melt May-Jul, open water Aug-Sep, freeze-up Oct-Dec

A seasonal value is the mean of the valid monthly values of that season.
``n_valid_months`` and ``complete`` record how many months it rests on, so
seasons built from different months can be told apart.

Run ``uv run python -m arctic_proj.surface.seasonal`` to write the regional tables
to ``data/processed/``.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
from tqdm.auto import tqdm

from arctic_proj.data.grid import (
    DEFAULT_PROCESSED_DIR,
    area_weighted_mean,
    require_same_grid,
)
from arctic_proj.surface.coverage import coverage_table
from arctic_proj.surface.masking import ALL_RULES, MAIN_RULE

SEASONS = {
    "winter": (1, 2, 3, 4),
    "melt": (5, 6, 7),
    "open_water": (8, 9),
    "freeze_up": (10, 11, 12),
}
"""Seasons of the sea ice cycle, each within one calendar year."""

MIN_COVERAGE = 0.10
COVERAGE_SENSITIVITY = (0.05, 0.20)

_MONTH_TO_SEASON = {m: name for name, months in SEASONS.items() for m in months}


def season_of(month: int) -> str:
    """Name of the season a calendar month belongs to."""
    return _MONTH_TO_SEASON[month]


def regional_sss(
    sss: xr.Dataset, masks: xr.Dataset, region: xr.Dataset
) -> pd.DataFrame:
    """Monthly regional SSS and coverage for every ice-mask rule.

    One row per month and rule, with ``sss`` (area-weighted mean of valid,
    ice-free samples, NaN where there are none) and ``coverage``. No
    coverage threshold is applied here.
    """
    require_same_grid(sss, masks, region)
    in_region = region["region_mask"].astype(bool)
    keep = masks["ice_free"].astype(bool).sel(time=sss["time"])
    fraction = sss["sos_valid_fraction"] * keep

    means = area_weighted_mean(
        sss["sos"].where(keep), region["cell_area"], in_region, fraction
    )
    table = means.rename("sss").to_dataframe().reset_index()
    coverage = coverage_table(sss, masks, region)[["time", "rule", "coverage"]]
    return table.merge(coverage, on=["time", "rule"], validate="one_to_one")


def regional_sic_daily(sic_daily: xr.Dataset, region: xr.Dataset) -> pd.Series:
    """Daily regional SIC (%), area-weighted with the valid fraction."""
    require_same_grid(sic_daily, region)
    mean = area_weighted_mean(
        sic_daily["ice_conc"],
        region["cell_area"],
        region["region_mask"].astype(bool),
        sic_daily["ice_conc_valid_fraction"],
    )
    return mean.to_series().rename("sic")


def monthly_from_daily(daily: pd.Series) -> pd.DataFrame:
    """Monthly mean of a daily series and the number of days with a value."""
    grouped = daily.resample("MS")
    out = pd.DataFrame({daily.name: grouped.mean(), "n_days": grouped.count()})
    out.index.name = "time"
    return out.reset_index()


def apply_min_coverage(table: pd.DataFrame, min_coverage: float) -> pd.DataFrame:
    """Add ``valid``: the month's SSS exists and coverage >= min_coverage."""
    if not 0.0 <= min_coverage <= 1.0:
        raise ValueError("min_coverage is a fraction between 0 and 1")
    out = table.copy()
    out["min_coverage"] = min_coverage
    out["valid"] = out["sss"].notna() & (out["coverage"] >= min_coverage)
    return out


def seasonal_means(
    monthly: pd.DataFrame, value: str, valid: str | None = None
) -> pd.DataFrame:
    """Seasonal means of a monthly column, one row per year and season.

    ``monthly`` needs a ``time`` column. Only rows where ``valid`` is True
    (all rows with a value if ``valid`` is None) enter the mean. Years
    or seasons with no valid month get NaN with ``n_valid_months`` 0.
    """
    df = monthly.copy()
    df["year"] = df["time"].dt.year
    df["season"] = df["time"].dt.month.map(season_of)
    ok = (
        df[value].notna()
        if valid is None
        else df[valid].astype(bool) & df[value].notna()
    )
    df["_used"] = df[value].where(ok)

    grouped = df.groupby(["year", "season"], sort=False)
    out = grouped.agg(mean=("_used", "mean"), n_valid_months=("_used", "count"))
    out = out.reset_index()
    out["n_months"] = out["season"].map(lambda s: len(SEASONS[s]))
    out["complete"] = out["n_valid_months"] == out["n_months"]
    order = {name: i for i, name in enumerate(SEASONS)}
    out = out.sort_values(
        ["year", "season"], key=lambda c: c.map(order) if c.name == "season" else c
    )
    return out.reset_index(drop=True).rename(columns={"mean": value})


def build_tables(
    sss: xr.Dataset, masks: xr.Dataset, region: xr.Dataset, sic_daily: xr.Dataset
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Monthly and seasonal regional tables for SSS (all rules, thresholds) and SIC."""
    sss_monthly = regional_sss(sss, masks, region)
    sic_monthly = monthly_from_daily(regional_sic_daily(sic_daily, region))

    seasonal = []
    for threshold in tqdm((MIN_COVERAGE, *COVERAGE_SENSITIVITY), desc="Seasonal SSS"):
        flagged = apply_min_coverage(sss_monthly, threshold)
        for rule in ALL_RULES:
            per_rule = flagged[flagged["rule"] == rule.name]
            s = seasonal_means(per_rule, "sss", valid="valid")
            s.insert(0, "variable", "sss")
            s["rule"], s["min_coverage"] = rule.name, threshold
            seasonal.append(s.rename(columns={"sss": "value"}))
    s = seasonal_means(sic_monthly, "sic")
    s.insert(0, "variable", "sic")
    s["rule"], s["min_coverage"] = "none", np.nan
    seasonal.append(s.rename(columns={"sic": "value"}))

    monthly = apply_min_coverage(sss_monthly, MIN_COVERAGE).merge(
        sic_monthly, on="time", how="left", validate="many_to_one"
    )
    return monthly, pd.concat(seasonal, ignore_index=True)


def main(processed: Path = DEFAULT_PROCESSED_DIR) -> None:
    with (
        xr.open_dataset(processed / "sss_monthly_common.nc") as sss,
        xr.open_dataset(processed / "sss_ice_masks.nc") as masks,
        xr.open_dataset(processed / "region_common.nc") as region,
        xr.open_dataset(processed / "sic_daily_common.nc") as sic,
    ):
        monthly, seasonal = build_tables(sss, masks, region, sic)

    monthly.to_csv(processed / "regional_monthly.csv", index=False)
    seasonal.to_csv(processed / "regional_seasonal.csv", index=False)

    main_sss = seasonal[
        (seasonal["variable"] == "sss")
        & (seasonal["rule"] == MAIN_RULE.name)
        & (seasonal["min_coverage"] == MIN_COVERAGE)
    ]
    sic = seasonal[seasonal["variable"] == "sic"]
    print(f"SSS ({MAIN_RULE.name}, coverage >= {MIN_COVERAGE:.0%}): years with a value")
    for season in SEASONS:
        rows = main_sss[main_sss["season"] == season]
        print(
            f"  {season:10s} any month: {int((rows['n_valid_months'] > 0).sum()):2d}"
            f"   all months: {int(rows['complete'].sum()):2d}"
            f"   mean {rows['value'].mean():6.2f}"
        )
    print("SIC regional mean by season (%)")
    for season in SEASONS:
        rows = sic[sic["season"] == season]
        print(f"  {season:10s} {rows['value'].mean():6.1f}")
    print(f"Tables written to {processed}")


if __name__ == "__main__":
    main()
