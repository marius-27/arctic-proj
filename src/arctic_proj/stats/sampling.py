"""How much of the September SSS-ice slope comes from where SSS is sampled?

Regional SSS is averaged over ice-free water only, and that area changes
every year. Ice alone can therefore move the mean, even if salinity never
changes anywhere. As fixed in the protocol (section 8), each September mean
is split in two parts:

- ``sampling``: the mean of a fixed salinity field over the cells sampled
  that year. The field is the same for all years, so only the sampled area
  can change this part;
- ``local``: the mean difference from that field over the same cells.

``observed`` = ``sampling`` + ``local`` in every year, so the slopes on sea
ice add up in the same way. The fixed field is the 2010-2021 mean of
ice-free Septembers in each cell, with at least 5 years. Cells without it
are left out of all three series; ``field_share`` is the sampled area kept.

This is a diagnostic of one result, not a seventh test: slopes come with
bootstrap intervals, without p-values or a ``robust`` verdict.

Run ``uv run python -m arctic_proj.stats.sampling`` after
``arctic_proj.surface.anomalies`` to write the ``sampling_*.csv`` tables.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

from arctic_proj.data.grid import (
    DEFAULT_PROCESSED_DIR,
    area_weighted_mean,
    require_same_grid,
)
from arctic_proj.stats.association import WINDOWS, paired_years
from arctic_proj.stats.bootstrap import (
    N_RESAMPLES,
    SEED,
    block_indices,
    resample_statistics,
)
from arctic_proj.stats.periods import PERIODS
from arctic_proj.surface.climatology import gridded_climatology
from arctic_proj.surface.masking import MAIN_RULE
from arctic_proj.surface.seasonal import MIN_COVERAGE

WINDOW = WINDOWS[0]
"""September SSS against September SIC, the main result."""
PARTS = ("observed", "sampling", "local")
MOSTLY = 0.5
STATISTICS = ("pearson", "slope_simple", "slope_trend")


def split_series(
    sss: xr.Dataset, ice_free: xr.DataArray, region: xr.Dataset, month: int
) -> pd.DataFrame:
    """Observed, sampling and local regional SSS by year, for one month."""
    require_same_grid(sss, ice_free, region)
    keep = ice_free.astype(bool).sel(time=sss["time"])
    clim = gridded_climatology(sss["sos"], keep)
    fixed = clim["mean"].where(clim["usable"]).sel(month=month, drop=True)

    in_month = sss["time"].dt.month == month
    salinity = sss["sos"].where(keep).sel(time=in_month)
    fraction = sss["sos_valid_fraction"].sel(time=in_month)
    inside = region["region_mask"].astype(bool)
    area = region["cell_area"]

    used = salinity.notnull() & fixed.notnull()
    fields = {
        "observed": salinity.where(used),
        "sampling": fixed.where(used),
        "local": (salinity - fixed).where(used),
    }
    out = xr.Dataset(
        {n: area_weighted_mean(f, area, inside, fraction) for n, f in fields.items()}
    )
    weights = (area * fraction).where(inside & salinity.notnull(), 0.0)
    space = ("latitude", "longitude")
    out["field_share"] = weights.where(used, 0.0).sum(space) / weights.sum(space)
    table = out.to_dataframe()[[*PARTS, "field_share"]]
    table.index = pd.Index(table.index.year, name="year")
    return table


def slope_table(
    series: pd.DataFrame, n_resamples: int = N_RESAMPLES, seed: int = SEED
) -> pd.DataFrame:
    """Statistics of each part against ``sic``, by period, with 95 % intervals.

    The three parts share the same resampled years.
    """
    rows = []
    for period, (first, last) in PERIODS.items():
        years = series.loc[first:last].dropna(subset=[*PARTS, "sic"])
        n = len(years)
        idx = block_indices(n, np.random.default_rng(seed), n_resamples)
        for part in PARTS:
            pairs = years[[part, "sic"]].rename(columns={part: "sss"})
            estimate = resample_statistics(pairs, np.arange(n)[None, :])
            resampled = resample_statistics(pairs, idx)
            for name in STATISTICS:
                values = resampled[name][np.isfinite(resampled[name])]
                low, high = (
                    np.quantile(values, [0.025, 0.975])
                    if len(values)
                    else (np.nan, np.nan)
                )
                rows.append(
                    {
                        "period": period,
                        "part": part,
                        "statistic": name,
                        "n": n,
                        "estimate": float(estimate[name][0]),
                        "ci95_low": low,
                        "ci95_high": high,
                    }
                )
    return pd.DataFrame(rows)


def verdict(slopes: pd.DataFrame, period: str = "all") -> tuple[float, bool]:
    """Sampling share of the observed slope, and whether it is most of it.

    "Mostly sampling" needs a share of at least half *and* an interval of
    the sampling slope that excludes zero.
    """
    rows = slopes[
        (slopes["period"] == period) & (slopes["statistic"] == "slope_simple")
    ].set_index("part")
    sampling = rows.loc["sampling"]
    share = sampling["estimate"] / rows.loc["observed", "estimate"]
    excludes_zero = sampling["ci95_low"] > 0 or sampling["ci95_high"] < 0
    return float(share), bool(share >= MOSTLY and excludes_zero)


def main(processed: Path = DEFAULT_PROCESSED_DIR) -> None:
    anomalies = pd.read_csv(processed / "anomalies_monthly.csv", parse_dates=["time"])
    pairs = paired_years(anomalies, WINDOW, MAIN_RULE.name, MIN_COVERAGE)
    with (
        xr.open_dataset(processed / "sss_monthly_common.nc") as sss,
        xr.open_dataset(processed / "sss_ice_masks.nc") as masks,
        xr.open_dataset(processed / "region_common.nc") as region,
    ):
        ice_free = masks["ice_free"].sel(rule=MAIN_RULE.name, drop=True)
        parts = split_series(sss, ice_free, region, WINDOW.sss_month)

    series = parts.join(pairs.rename(columns={"sss": "sss_anomaly"}), how="inner")
    slopes = slope_table(series)
    series.to_csv(processed / "sampling_series.csv")
    slopes.to_csv(processed / "sampling_slopes.csv", index=False)

    share = series["field_share"]
    print(
        f"{len(series)} years; sampled area with a fixed field: "
        f"mean {share.mean():.1%}, lowest {share.min():.1%} ({share.idxmin()})"
    )
    for r in slopes.itertuples():
        print(
            f"  {r.period:12s} {r.statistic:12s} {r.part:9s} n {r.n:2d}"
            f" {r.estimate:+7.3f} [{r.ci95_low:+.3f}, {r.ci95_high:+.3f}]"
        )
    fraction, mostly = verdict(slopes)
    print(f"All years: sampling is {fraction:.0%} of the slope; mostly: {mostly}")
    print(f"Tables written to {processed}")


if __name__ == "__main__":
    main()
