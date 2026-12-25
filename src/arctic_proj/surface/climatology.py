"""Monthly climatologies of SSS and sea ice concentration.

Reference period: 2010-2024 (fixed 2026-12-24, before any association
test). It is the protocol's core period and lies entirely in the satellite
salinity era (SMOS from 2010), so the multi-observation years before 2010
never shape the climatology.

A calendar month's climatology is usable only if it rests on at least
MIN_YEARS valid years; otherwise no anomaly is computed for that month.

Two kinds are produced:

- regional: from the regional monthly series, for SSS under every
  ice-mask rule and coverage threshold, and for SIC;
- gridded: per cell of the common grid, for maps, using the main ice-mask
  rule for SSS.

Run ``uv run python -m arctic_proj.surface.climatology`` to write them to
``data/processed/``.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

from arctic_proj.data.grid import DEFAULT_PROCESSED_DIR, require_same_grid
from arctic_proj.surface.masking import ALL_RULES, MAIN_RULE
from arctic_proj.surface.seasonal import (
    COVERAGE_SENSITIVITY,
    MIN_COVERAGE,
    apply_min_coverage,
    monthly_from_daily,
    regional_sic_daily,
    regional_sss,
)

REFERENCE_PERIOD = (2010, 2021)
MIN_YEARS = 5


def in_reference(times: pd.Series | pd.DatetimeIndex, period=REFERENCE_PERIOD):
    """True for times whose year lies in the reference period (inclusive)."""
    start, end = period
    if start > end:
        raise ValueError(f"Reference period {period} is reversed")
    years = pd.DatetimeIndex(times).year
    return (years >= start) & (years <= end)


def monthly_climatology(
    monthly: pd.DataFrame,
    value: str,
    valid: str | None = None,
    period=REFERENCE_PERIOD,
    min_years: int = MIN_YEARS,
) -> pd.DataFrame:
    """Climatology of a monthly column, one row per calendar month 1-12.

    Uses rows inside ``period`` where ``value`` exists and, if given,
    ``valid`` is True. Columns: ``mean``, ``std`` (between years), ``n_years``
    and ``usable`` (n_years >= min_years). Months without data get NaN.
    """
    df = monthly[in_reference(monthly["time"], period)].copy()
    ok = df[value].notna()
    if valid is not None:
        ok &= df[valid].astype(bool)
    df = df[ok]
    df["month"] = df["time"].dt.month
    grouped = df.groupby("month")[value]
    clim = pd.DataFrame(
        {"mean": grouped.mean(), "std": grouped.std(), "n_years": grouped.count()}
    ).reindex(range(1, 13))
    clim["n_years"] = clim["n_years"].fillna(0).astype(int)
    clim["usable"] = clim["n_years"] >= min_years
    clim.index.name = "month"
    return clim.reset_index()


def gridded_climatology(
    field: xr.DataArray,
    keep: xr.DataArray | None = None,
    period=REFERENCE_PERIOD,
    min_years: int = MIN_YEARS,
) -> xr.Dataset:
    """Per-cell monthly climatology of a monthly field.

    ``keep`` (optional, same shape) selects valid samples, such as the
    ice-free mask for SSS. Returns ``mean``, ``n_years`` and ``usable`` with
    a ``month`` dimension.
    """
    if keep is not None:
        require_same_grid(field, keep)
        field = field.where(keep.astype(bool))
    field = field.sel(time=in_reference(field["time"].values, period))
    grouped = field.groupby("time.month")
    n_years = field.notnull().groupby("time.month").sum().astype("int16")
    out = xr.Dataset(
        {
            "mean": grouped.mean().assign_attrs(field.attrs),
            "n_years": n_years.assign_attrs(units="1"),
        }
    ).reindex(month=np.arange(1, 13), fill_value={"n_years": 0})
    out["usable"] = out["n_years"] >= min_years
    out.attrs = {
        "reference_period": f"{period[0]}-{period[1]}",
        "min_years": min_years,
    }
    return out


def regional_climatologies(
    sss: xr.Dataset, masks: xr.Dataset, region: xr.Dataset, sic_daily: xr.Dataset
) -> pd.DataFrame:
    """Regional climatologies for SSS (every rule and threshold) and SIC."""
    sss_monthly = regional_sss(sss, masks, region)
    rows = []
    for threshold in (MIN_COVERAGE, *COVERAGE_SENSITIVITY):
        flagged = apply_min_coverage(sss_monthly, threshold)
        for rule in ALL_RULES:
            clim = monthly_climatology(
                flagged[flagged["rule"] == rule.name], "sss", "valid"
            )
            clim.insert(0, "variable", "sss")
            clim["rule"], clim["min_coverage"] = rule.name, threshold
            rows.append(clim)
    sic = monthly_from_daily(regional_sic_daily(sic_daily, region))
    clim = monthly_climatology(sic, "sic")
    clim.insert(0, "variable", "sic")
    clim["rule"], clim["min_coverage"] = "none", np.nan
    rows.append(clim)
    return pd.concat(rows, ignore_index=True)


def main(processed: Path = DEFAULT_PROCESSED_DIR) -> None:
    with (
        xr.open_dataset(processed / "sss_monthly_common.nc") as sss,
        xr.open_dataset(processed / "sss_ice_masks.nc") as masks,
        xr.open_dataset(processed / "region_common.nc") as region,
        xr.open_dataset(processed / "sic_daily_common.nc") as sic_daily,
        xr.open_dataset(processed / "sic_monthly_common.nc") as sic_monthly,
    ):
        regional = regional_climatologies(sss, masks, region, sic_daily)
        keep = masks["ice_free"].sel(rule=MAIN_RULE.name, drop=True).astype(bool)
        sss_grid = gridded_climatology(sss["sos"].load(), keep.load())
        sic_grid = gridded_climatology(sic_monthly["ice_conc"].load())

    regional.to_csv(processed / "climatology_regional.csv", index=False)
    gridded = xr.Dataset(
        {
            "sss_mean": sss_grid["mean"],
            "sss_n_years": sss_grid["n_years"],
            "sss_usable": sss_grid["usable"].astype("int8"),
            "sic_mean": sic_grid["mean"],
            "sic_n_years": sic_grid["n_years"],
        },
        attrs={**sss_grid.attrs, "sss_ice_mask": MAIN_RULE.describe()},
    )
    path = processed / "climatology_gridded.nc"
    partial = path.with_name(path.stem + ".partial.nc")
    gridded.to_netcdf(partial, engine="h5netcdf")
    partial.replace(path)

    start, end = REFERENCE_PERIOD
    main_sss = regional[
        (regional["variable"] == "sss")
        & (regional["rule"] == MAIN_RULE.name)
        & (regional["min_coverage"] == MIN_COVERAGE)
    ].set_index("month")
    sic = regional[regional["variable"] == "sic"].set_index("month")
    print(
        f"Regional climatology {start}-{end} "
        f"(SSS: {MAIN_RULE.name}, >= {MIN_COVERAGE:.0%})"
    )
    print("month   SSS mean   std  years usable |  SIC mean")
    for month in range(1, 13):
        s, c = main_sss.loc[month], sic.loc[month]
        sss_text = (
            f"{s['mean']:8.2f} {s['std']:6.2f}"
            if s["n_years"]
            else f"{'-':>8s} {'-':>6s}"
        )
        print(
            f"{month:5d} {sss_text} {int(s['n_years']):5d} {str(bool(s['usable'])):>6s}"
            f" | {c['mean']:8.1f}"
        )
    print(f"Files written to {processed}")


if __name__ == "__main__":
    main()
