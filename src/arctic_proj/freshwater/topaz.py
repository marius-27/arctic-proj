"""Inspect the vertical salinity profiles of the TOPAZ reanalysis.

Freshwater content (optional hypothesis H4) needs full vertical profiles:
it is integrated from the surface down to the depth where salinity reaches
S_REF = 34.8. Before anything is integrated, this module checks for every
water column and month whether the profile allows it:

- are there missing levels between the surface and the deepest valid one?
- does salinity reach S_REF at some level, and at which depth?
- does it drop below S_REF again further down?
- how far above the model's sea floor does the profile end?

Only columns deeper than 300 m in TOPAZ's own bathymetry are counted. No
freshwater content is computed here, and nothing here is an observation:
TOPAZ is a model reanalysis.

Run ``uv run python -m arctic_proj.freshwater.topaz`` after
``arctic_proj.data.download topaz`` to write ``topaz_profiles_monthly.csv``.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
from tqdm.auto import tqdm

from arctic_proj.data.domain import BEAUFORT_GYRE, region_mask
from arctic_proj.data.download import DEFAULT_RAW_DIR, TOPAZ_SALINITY
from arctic_proj.data.grid import DEFAULT_PROCESSED_DIR

S_REF = 34.8
"""Reference salinity of the freshwater content (protocol section 8)."""


def check_profiles(so: xr.DataArray) -> xr.DataArray:
    """Return ``so`` ordered from the surface down, after checking its depths.

    Depths must be in metres, positive down, without duplicates, and start
    at the surface: a profile without its top layer would miss the freshest
    water.
    """
    depth = so["depth"]
    if depth.attrs.get("units") != "m" or depth.attrs.get("positive") != "down":
        raise ValueError("Depth must be in metres and positive down")
    so = so.sortby("depth")
    values = so["depth"].values
    if values[0] != 0 or np.any(np.diff(values) <= 0):
        raise ValueError("Depth levels must start at 0 m and be unique")
    return so


def reference_depth(so: xr.DataArray, s_ref: float = S_REF) -> xr.DataArray:
    """Depth (m) where a profile first reaches ``s_ref``; NaN if it never does.

    Linear interpolation between the two levels around the crossing. A
    profile already at ``s_ref`` at the surface gives 0. ``so`` must be
    ordered from the surface down (see ``check_profiles``).
    """
    reached = so >= s_ref
    below = reached.argmax("depth")
    above = (below - 1).clip(min=0)
    s1, s0 = so.isel(depth=below), so.isel(depth=above)
    z1, z0 = so["depth"].isel(depth=below), so["depth"].isel(depth=above)
    step = (s1 - s0).where(below > 0, 1.0)
    crossing = z0 + (z1 - z0) * (s_ref - s0) / step
    crossing = crossing.where(below > 0, 0.0)
    out = crossing.where(reached.any("depth")).drop_vars("depth", errors="ignore")
    return out.rename("reference_depth").assign_attrs(units="m")


def column_checks(
    so: xr.DataArray, model_depth: xr.DataArray, s_ref: float = S_REF
) -> xr.Dataset:
    """Per-column checks of the profiles (see the module docstring)."""
    so = check_profiles(so)
    valid = so.notnull()
    deepest = so["depth"].where(valid).max("depth")
    seen_ref = (so >= s_ref).cumsum("depth") > 0
    return xr.Dataset(
        {
            "has_profile": valid.any("depth"),
            # A missing level with a valid level somewhere below it.
            "has_gap": (~valid & (so["depth"] < deepest)).any("depth"),
            "reference_depth": reference_depth(so, s_ref),
            "drops_below_again": (seen_ref & (so < s_ref)).any("depth"),
            "deepest_level": deepest,
            "unsampled_depth": model_depth - deepest,
        }
    )


def summarise(checks: xr.Dataset, region: xr.DataArray) -> pd.DataFrame:
    """One row per month over the columns of ``region``.

    Fractions and mean depths are weighted by cos(latitude), the relative
    cell area on this regular grid.
    """
    has = checks["has_profile"] & region
    weights = np.cos(np.deg2rad(checks["latitude"])).where(has, 0.0)
    total = weights.sum(("latitude", "longitude"))

    def share(condition: xr.DataArray) -> xr.DataArray:
        return (weights * condition).sum(("latitude", "longitude")) / total

    ref = checks["reference_depth"]
    reaches = ref.notnull()
    ref_weights = weights.where(reaches, 0.0)
    table = xr.Dataset(
        {
            "n_columns": has.sum(("latitude", "longitude")),
            "n_missing_profile": (region & ~checks["has_profile"]).sum(
                ("latitude", "longitude")
            ),
            "n_with_gap": (has & checks["has_gap"]).sum(("latitude", "longitude")),
            "share_reaching_ref": share(reaches),
            "share_dropping_below_again": share(checks["drops_below_again"]),
            "mean_reference_depth": ref.weighted(ref_weights).mean(
                ("latitude", "longitude")
            ),
            "max_reference_depth": ref.where(has).max(("latitude", "longitude")),
            "median_unsampled_depth": checks["unsampled_depth"]
            .where(has)
            .median(("latitude", "longitude")),
        }
    )
    return table.to_dataframe().reset_index()


def profile_table(ds: xr.Dataset, progress: bool = False) -> pd.DataFrame:
    """Monthly summary of a TOPAZ file, read one month at a time."""
    depth = ds["model_depth"].load()
    region = region_mask(depth, BEAUFORT_GYRE)
    rows = [
        summarise(column_checks(ds["so"].isel(time=[i]).load(), depth), region)
        for i in tqdm(
            range(ds.sizes["time"]), desc="TOPAZ profiles", disable=not progress
        )
    ]
    return pd.concat(rows, ignore_index=True)


def main(raw: Path = DEFAULT_RAW_DIR, processed: Path = DEFAULT_PROCESSED_DIR) -> None:
    path = raw / TOPAZ_SALINITY.filename()
    if not path.exists():
        raise SystemExit(
            f"{path} not found; run: uv run python -m arctic_proj.data.download topaz"
        )
    with xr.open_dataset(path) as ds:
        levels = np.sort(ds["depth"].values)
        table = profile_table(ds, progress=True)
    processed.mkdir(parents=True, exist_ok=True)
    out = processed / "topaz_profiles_monthly.csv"
    table.to_csv(out, index=False)

    first, last = table["time"].min(), table["time"].max()
    print(f"Months: {len(table)} ({first:%Y-%m} .. {last:%Y-%m})")
    print(f"Depth levels: {len(levels)}, {levels[0]:g} to {levels[-1]:g} m")
    print(f"Columns deeper than {BEAUFORT_GYRE.min_depth:g} m, per month:")
    print(f"  with a profile:        {table['n_columns'].min()} (minimum)")
    print(f"  without a profile:     {table['n_missing_profile'].max()} (maximum)")
    print(f"  with missing levels:   {table['n_with_gap'].max()} (maximum)")
    print(
        f"Area reaching S = {S_REF}: {table['share_reaching_ref'].min():.1%}"
        f" to {table['share_reaching_ref'].max():.1%}"
    )
    print(
        "Area dropping below it again: at most "
        f"{table['share_dropping_below_again'].max():.2%}"
    )
    print(f"Mean depth of S = {S_REF} by year (m):")
    by_year = table.groupby(table["time"].dt.year)["mean_reference_depth"].mean()
    print("  " + "  ".join(f"{y}: {z:.0f}" for y, z in by_year.items()))
    print(f"Table written to {out}")


if __name__ == "__main__":
    main()
