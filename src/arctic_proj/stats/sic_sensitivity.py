"""Do the association results depend on the sea ice record?

The main record (SMMR/SSM/I/SSMIS) and the AMSR record go through the same
steps on the same sample, as fixed in the protocol (section 8):

- common period June 2002 to October 2021, the end of the SSS record;
- only days on which both records cover more than half of the region: the
  AMSR record has empty days, above all between AMSR-E and AMSR2 (October
  2011 to July 2012);
- only months with at least MIN_MATCHED_DAYS such days.

Each record then masks SSS, gives its own coverage, climatology, anomalies
and the six predefined tests. Any difference between the two sets of
results comes from the sea ice record alone, not from the years or days.
Results for the main record differ from the full-period ones because the
sample is shorter; they are not a replacement for them.

Run ``uv run python -m arctic_proj.stats.sic_sensitivity`` after
``arctic_proj.data.download sea-ice-amsr`` and ``arctic_proj.data.grid`` to write the
``sic_sensitivity_*.csv`` tables.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

from arctic_proj.data.continuity import SSS_END
from arctic_proj.data.download import DEFAULT_RAW_DIR, SEA_ICE_AMSR
from arctic_proj.data.grid import (
    DEFAULT_PROCESSED_DIR,
    MAJORITY,
    build_sea_ice,
    require_same_grid,
)
from arctic_proj.stats.association import correlation_table
from arctic_proj.stats.bootstrap import bootstrap_table, combine, holm_p_values
from arctic_proj.stats.regression import regression_table
from arctic_proj.surface.anomalies import build_anomalies
from arctic_proj.surface.masking import build_ice_masks
from arctic_proj.surface.seasonal import (
    monthly_from_daily,
    regional_sic_daily,
    regional_sss,
)

COMMON_PERIOD = ("2002-06-01", SSS_END)
MIN_MATCHED_DAYS = 20
RECORDS = ("ssmis", "amsr")


def covered_share(sic: xr.Dataset, region: xr.Dataset) -> xr.DataArray:
    """Share of the region's area with valid SIC on each day."""
    require_same_grid(sic, region)
    area = region["cell_area"].where(region["region_mask"].astype(bool), 0.0)
    covered = (area * sic["ice_conc_valid_fraction"]).sum(("latitude", "longitude"))
    return covered / area.sum()


def matched_days(
    a: xr.Dataset,
    b: xr.Dataset,
    region: xr.Dataset,
    period: tuple[str, str] = COMMON_PERIOD,
    min_days: int = MIN_MATCHED_DAYS,
) -> pd.DatetimeIndex:
    """Days valid in both records, in months with at least ``min_days`` of them."""
    valid = []
    for record in (a, b):
        share = covered_share(record.sel(time=slice(*period)), region)
        valid.append(pd.DatetimeIndex(share["time"].values[share.values > MAJORITY]))
    days = valid[0].intersection(valid[1])
    months = days.to_period("M")
    counts = months.value_counts()
    return days[months.isin(counts.index[counts >= min_days])]


def record_anomalies(
    sss: xr.Dataset, sic: xr.Dataset, region: xr.Dataset
) -> pd.DataFrame:
    """Monthly anomalies of SSS and SIC when ``sic`` is the sea ice record."""
    masks = build_ice_masks(sss, sic["ice_conc"])
    monthly, _ = build_anomalies(
        regional_sss(sss, masks, region),
        monthly_from_daily(regional_sic_daily(sic, region)),
    )
    return monthly


def association_results(anomalies: pd.DataFrame) -> pd.DataFrame:
    """The six tests with p-values, intervals and the ``robust`` verdict."""
    p_holm = holm_p_values(correlation_table(anomalies), regression_table(anomalies))
    return combine(bootstrap_table(anomalies), p_holm)


def record_agreement(anomalies: dict[str, pd.DataFrame]) -> pd.DataFrame:
    """Regional monthly SIC of the two records, by calendar month (AMSR - SSMIS)."""
    series = {
        name: table[table["variable"] == "sic"].set_index("time")["value"]
        for name, table in anomalies.items()
    }
    pairs = pd.DataFrame(series).dropna()
    difference = pairs["amsr"] - pairs["ssmis"]
    rows = []
    for month, group in pairs.groupby(pairs.index.month):
        d = difference.loc[group.index]
        varies = len(group) > 2 and group.std().min() > 0
        rows.append(
            {
                "month": month,
                "n_years": len(group),
                "mean_ssmis": group["ssmis"].mean(),
                "mean_amsr": group["amsr"].mean(),
                "mean_difference": d.mean(),
                "rmsd": float(np.sqrt((d**2).mean())),
                "r": group["ssmis"].corr(group["amsr"]) if varies else np.nan,
            }
        )
    return pd.DataFrame(rows)


def compare_results(results: dict[str, pd.DataFrame]) -> pd.DataFrame:
    """Results of both records side by side, with sign and verdict checks."""
    keys = ["rule", "min_coverage", "main_config", "window", "statistic"]
    columns = ["n", "estimate", "ci95_low", "ci95_high", "p_holm", "robust"]
    tables = [
        results[name][[*keys, *columns]].rename(
            columns={c: f"{c}_{name}" for c in columns}
        )
        for name in RECORDS
    ]
    out = tables[0].merge(tables[1], on=keys, validate="one_to_one")
    both = out["estimate_ssmis"].notna() & out["estimate_amsr"].notna()
    same = np.sign(out["estimate_ssmis"]) == np.sign(out["estimate_amsr"])
    out["same_sign"] = same.where(both).astype("boolean")
    out["same_verdict"] = out["robust_ssmis"] == out["robust_amsr"]
    return out


def load_amsr(raw: Path, processed: Path) -> xr.Dataset:
    """AMSR record on the common grid, built once and cached."""
    path = processed / "sic_daily_common_amsr.nc"
    if not path.exists():
        paths = [raw / r.filename() for r in SEA_ICE_AMSR]
        missing = [p.name for p in paths if not p.exists()]
        if missing:
            raise SystemExit(
                f"{missing} not found; run: "
                "uv run python -m arctic_proj.data.download sea-ice-amsr"
            )
        built = build_sea_ice(paths)
        encoding = {
            v: {"zlib": True, "complevel": 1, "dtype": "float32"}
            for v in built.data_vars
        }
        partial = path.with_name(path.stem + ".partial.nc")
        built.to_netcdf(partial, engine="h5netcdf", encoding=encoding)
        partial.replace(path)
    with xr.open_dataset(path) as ds:
        return ds[["ice_conc", "ice_conc_valid_fraction"]].load()


def main(raw: Path = DEFAULT_RAW_DIR, processed: Path = DEFAULT_PROCESSED_DIR) -> None:
    amsr = load_amsr(raw, processed)
    with (
        xr.open_dataset(processed / "sic_daily_common.nc") as sic,
        xr.open_dataset(processed / "sss_monthly_common.nc") as sss,
        xr.open_dataset(processed / "region_common.nc") as region,
    ):
        ssmis = sic[["ice_conc", "ice_conc_valid_fraction"]].load()
        sss = sss.sel(time=slice(*COMMON_PERIOD)).load()
        region = region.load()

    days = matched_days(ssmis, amsr, region)
    records = {"ssmis": ssmis.sel(time=days), "amsr": amsr.sel(time=days)}
    anomalies = {n: record_anomalies(sss, r, region) for n, r in records.items()}
    agreement = record_agreement(anomalies)
    results = compare_results(
        {n: association_results(table) for n, table in anomalies.items()}
    )
    agreement.to_csv(processed / "sic_sensitivity_records.csv", index=False)
    results.to_csv(processed / "sic_sensitivity_association.csv", index=False)

    print(f"Matched days: {len(days)} in {days.to_period('M').nunique()} months")
    print("Regional SIC, AMSR minus SSMIS (%)")
    for r in agreement.itertuples():
        print(
            f"  month {r.month:2d}  n {r.n_years:2d}  SSMIS {r.mean_ssmis:5.1f}"
            f"  difference {r.mean_difference:+5.2f}  RMSD {r.rmsd:4.2f}  r {r.r:.3f}"
        )
    print("Main configuration, SSMIS | AMSR")
    for r in results[results["main_config"]].itertuples():
        print(
            f"  {r.window:8s} {r.statistic:12s}"
            f"  n {r.n_ssmis:2d} {r.estimate_ssmis:+7.3f} p {r.p_holm_ssmis:5.3f}"
            f" {'ROBUST' if r.robust_ssmis else '      '}"
            f" | n {r.n_amsr:2d} {r.estimate_amsr:+7.3f} p {r.p_holm_amsr:5.3f}"
            f" {'ROBUST' if r.robust_amsr else ''}"
        )
    print(
        f"Same verdict in {int(results['same_verdict'].sum())} of {len(results)} tests"
    )
    print(f"Tables written to {processed}")


if __name__ == "__main__":
    main()
