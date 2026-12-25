"""Exclude SSS samples contaminated by sea ice.

The multi-observation SSS product has values everywhere, including under
full ice cover, where no satellite can measure salinity: there the values
come from the product's analysis, not from observations. Correlating them
with sea ice would compare the ice with an interpolation. A monthly SSS
sample is therefore kept only where the OSI SAF sea ice concentration of
that cell and month stays at or below a threshold.

Main rule (fixed 2026-12-24, before any association test): monthly mean
SIC <= 15 %, the usual ice-edge definition, applied to monthly SSS, which
is itself a monthly average. The protocol also asks for results under
alternative thresholds; those rules are listed in SENSITIVITY_RULES.

The SSS product's own ``sea_ice_fraction`` is not used: on the common grid
it matches the OSI SAF record almost exactly (correlation 0.999), so it is
not an independent check.

Run ``uv run python -m arctic_proj.surface.masking`` to write the masks for every
rule to ``data/processed/sss_ice_masks.nc``.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Literal

import xarray as xr

from arctic_proj.data.grid import DEFAULT_PROCESSED_DIR, require_same_grid


@dataclass(frozen=True)
class IceMaskRule:
    """Keep a monthly sample if a monthly SIC statistic is <= threshold (%)."""

    name: str
    statistic: Literal["mean", "max"]
    threshold: float

    def __post_init__(self) -> None:
        if self.statistic not in ("mean", "max"):
            raise ValueError(f"Unknown statistic {self.statistic!r}")
        if not 0.0 <= self.threshold <= 100.0:
            raise ValueError("Threshold must be a percentage between 0 and 100")

    def describe(self) -> str:
        what = "monthly mean" if self.statistic == "mean" else "daily maximum in month"
        return f"{what} SIC <= {self.threshold:g} %"


MAIN_RULE = IceMaskRule("mean15", "mean", 15.0)

SENSITIVITY_RULES = (
    IceMaskRule("mean5", "mean", 5.0),
    IceMaskRule("mean30", "mean", 30.0),
    IceMaskRule("max15", "max", 15.0),
)

ALL_RULES = (MAIN_RULE, *SENSITIVITY_RULES)


def monthly_sic_statistic(
    daily_sic: xr.DataArray, statistic: Literal["mean", "max"]
) -> xr.DataArray:
    """Monthly mean or maximum of daily SIC, labelled by month start."""
    resampled = daily_sic.resample(time="MS")
    return (
        resampled.mean(skipna=True)
        if statistic == "mean"
        else resampled.max(skipna=True)
    )


def ice_free(
    daily_sic: xr.DataArray, months: xr.DataArray, rule: IceMaskRule
) -> xr.DataArray:
    """True where the sample of each month passes the rule.

    Months or cells without any SIC value are False: when the ice cover is
    unknown the sample cannot be shown to be free of ice.
    """
    stat = monthly_sic_statistic(daily_sic, rule.statistic).reindex(time=months)
    keep = (stat <= rule.threshold).fillna(False).astype(bool)
    keep.name = "ice_free"
    keep.attrs = {"rule": rule.name, "description": rule.describe()}
    return keep


def mask_sss(
    sss: xr.Dataset, daily_sic: xr.DataArray, rule: IceMaskRule = MAIN_RULE
) -> xr.Dataset:
    """SSS with ``sos`` and ``sos_error`` set to NaN where the rule fails.

    The valid fraction of ``sos`` is set to 0 there as well, so area
    weighted means leave those cells out. The input is not modified.
    """
    require_same_grid(sss, daily_sic)
    keep = ice_free(daily_sic, sss["time"], rule)
    out = sss.copy()
    for name in ("sos", "sos_error"):
        if name in out:
            out[name] = (
                out[name]
                .where(keep)
                .assign_attrs(out[name].attrs, ice_mask=rule.describe())
            )
    if "sos_valid_fraction" in out:
        out["sos_valid_fraction"] = out["sos_valid_fraction"].where(keep, 0.0)
    out["ice_free"] = keep
    return out


def build_ice_masks(
    sss: xr.Dataset, daily_sic: xr.DataArray, rules=ALL_RULES
) -> xr.Dataset:
    """Ice-free masks for several rules, stacked along a ``rule`` dimension."""
    require_same_grid(sss, daily_sic)
    masks = [ice_free(daily_sic, sss["time"], r).drop_attrs() for r in rules]
    stacked = xr.concat(masks, dim="rule").assign_coords(rule=[r.name for r in rules])
    out = stacked.to_dataset(name="ice_free")
    out.attrs = {
        "main_rule": MAIN_RULE.name,
        "rules": "; ".join(f"{r.name}: {r.describe()}" for r in rules),
    }
    return out


def main(processed: Path = DEFAULT_PROCESSED_DIR) -> None:
    with (
        xr.open_dataset(processed / "sss_monthly_common.nc") as sss,
        xr.open_dataset(processed / "sic_daily_common.nc") as sic,
        xr.open_dataset(processed / "region_common.nc") as region,
    ):
        masks = build_ice_masks(sss, sic["ice_conc"].load())
        in_region = masks["ice_free"] & region["region_mask"] & sss["sos"].notnull()
        kept = in_region.sum(("time", "latitude", "longitude"))
        total = int((region["region_mask"] & sss["sos"].notnull()).sum())

    path = processed / "sss_ice_masks.nc"
    partial = path.with_name(path.stem + ".partial.nc")
    masks.astype("int8").to_netcdf(partial, engine="h5netcdf")
    partial.replace(path)

    print(f"SSS samples in the region: {total}")
    for rule in ALL_RULES:
        n = int(kept.sel(rule=rule.name))
        tag = " (main)" if rule == MAIN_RULE else ""
        print(
            f"  {rule.name:7s} {rule.describe():40s} kept {n:6d} ({n / total:.1%}){tag}"
        )
    print(f"Masks written to {path}")


if __name__ == "__main__":
    main()
