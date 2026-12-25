"""Coverage of valid SSS observations in the Beaufort Gyre Region.

For every month and ice-mask rule, coverage is the share of the region's
area where SSS is both present and free of ice:

    coverage = sum(area * sos_valid_fraction * ice_free) / sum(area)

summed over region cells. The number of cells with any valid sample is
reported as well, as the protocol requires for every month.

The minimum coverage a month needs to enter the analysis is a protocol
parameter fixed after these tables exist and before any association test;
nothing here applies a threshold.

Run ``uv run python -m arctic_proj.surface.coverage`` to print a summary and write
the tables to ``data/processed/``.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import xarray as xr

from arctic_proj.data.grid import DEFAULT_PROCESSED_DIR, require_same_grid
from arctic_proj.surface.masking import ALL_RULES, MAIN_RULE

MONTH_NAMES = "Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec".split()


def _percent(value: float) -> str:
    """Seven-character percentage; a dash where there is no data."""
    return f"{'-':>7s}" if pd.isna(value) else f"{value:7.1%}"


def coverage_table(
    sss: xr.Dataset, masks: xr.Dataset, region: xr.Dataset
) -> pd.DataFrame:
    """One row per month and rule: valid cells, valid area and coverage.

    ``sss`` needs ``sos`` and ``sos_valid_fraction``; ``masks`` the
    ``ice_free`` masks along ``rule``; ``region`` the ``cell_area`` and
    ``region_mask`` of the common grid.
    """
    require_same_grid(sss, masks, region)
    in_region = region["region_mask"].astype(bool)
    area = region["cell_area"].where(in_region, 0.0)
    region_area = float(area.sum())
    if region_area <= 0:
        raise ValueError("The region mask selects no cells")

    present = sss["sos"].notnull()
    fraction = sss["sos_valid_fraction"].where(present, 0.0)
    keep = masks["ice_free"].astype(bool).sel(time=sss["time"])

    valid_area = (area * fraction * keep).sum(("latitude", "longitude"))
    n_cells = (keep & present & in_region).sum(("latitude", "longitude"))

    table = (
        xr.Dataset(
            {
                "n_cells": n_cells.astype(int),
                "valid_area_km2": valid_area,
                "coverage": valid_area / region_area,
            }
        )
        .to_dataframe()
        .reset_index()
    )
    table["year"] = table["time"].dt.year
    table["month"] = table["time"].dt.month
    columns = ["time", "year", "month", "rule", "n_cells", "valid_area_km2", "coverage"]
    return table[columns].sort_values(["rule", "time"], ignore_index=True)


def by_calendar_month(table: pd.DataFrame) -> pd.DataFrame:
    """Mean coverage for each calendar month (rows) and rule (columns)."""
    pivot = table.pivot_table(
        index="month", columns="rule", values="coverage", aggfunc="mean"
    )
    return pivot.reindex(index=range(1, 13), columns=[r.name for r in ALL_RULES])


def year_by_month(table: pd.DataFrame, rule: str = MAIN_RULE.name) -> pd.DataFrame:
    """Coverage under one rule, one row per year and one column per month."""
    subset = table[table["rule"] == rule]
    if subset.empty:
        raise ValueError(f"No rows for rule {rule!r}")
    pivot = subset.pivot_table(index="year", columns="month", values="coverage")
    return pivot.reindex(columns=range(1, 13))


def main(processed: Path = DEFAULT_PROCESSED_DIR) -> None:
    with (
        xr.open_dataset(processed / "sss_monthly_common.nc") as sss,
        xr.open_dataset(processed / "sss_ice_masks.nc") as masks,
        xr.open_dataset(processed / "region_common.nc") as region,
    ):
        table = coverage_table(sss, masks, region)

    months = by_calendar_month(table)
    years = year_by_month(table)
    table.to_csv(processed / "sss_coverage_monthly.csv", index=False)
    months.to_csv(processed / "sss_coverage_by_calendar_month.csv")
    years.to_csv(processed / f"sss_coverage_year_month_{MAIN_RULE.name}.csv")

    print("Mean share of the region with valid, ice-free SSS")
    print("month " + " ".join(f"{name:>7s}" for name in months.columns))
    for month, row in months.iterrows():
        values = " ".join(_percent(v) for v in row.values)
        print(f"{MONTH_NAMES[month - 1]:5s} {values}")

    summer = years[[7, 8, 9, 10]]
    print(f"\n{MAIN_RULE.name} by year, July to October")
    print("year     Jul     Aug     Sep     Oct")
    for year, row in summer.iterrows():
        print(f"{year} " + " ".join(_percent(v) for v in row.values))
    print(f"\nTables written to {processed}")


if __name__ == "__main__":
    main()
