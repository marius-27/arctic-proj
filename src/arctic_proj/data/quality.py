"""Decode fill values, units and quality flags of the raw files.

SSS (multi-observation product):

- Missing values are stored as -32767 and become NaN when the file is
  read; any value still at or below that sentinel is also set to NaN.
- Values outside physically plausible bounds are set to NaN and counted.
- ``sea_ice_fraction`` is labelled ``percent`` in the file but holds values
  from 0 to 1. It is converted to percent so that thresholds mean what they
  say; a file that already holds percent values is refused instead of
  being converted twice.
- The product has no quality flag; ``sos_error`` is its quality measure.

Sea ice (OSI SAF): ``status_flag`` is a bit field. Each bit is decoded into
its own boolean, named from the file's ``flag_meanings``.

Run ``uv run python -m arctic_proj.data.quality`` for a summary of the raw files.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import xarray as xr

from arctic_proj.data.download import DEFAULT_RAW_DIR, SEA_ICE_MAIN, SSS_MONTHLY

FILL_VALUE = -32767.0

SSS_VALID_RANGE = {
    "sos": (0.0, 42.0),
    "sos_error": (0.0, 42.0),
    "sea_ice_fraction": (0.0, 1.0),
}
"""Plausible bounds before unit conversion. Open-ocean salinity stays below
about 41; 42 leaves a margin without accepting corrupted values."""


def mask_fill_and_range(da: xr.DataArray, low: float, high: float) -> xr.DataArray:
    """Set leftover fill values and values outside [low, high] to NaN.

    The number of values rejected for being out of range (not counting
    fill values) is stored in the ``n_out_of_range`` attribute.
    """
    filled = da.where(da > FILL_VALUE)
    in_range = filled.where((filled >= low) & (filled <= high))
    rejected = int((filled.notnull() & in_range.isnull()).sum())
    return in_range.assign_attrs(da.attrs, n_out_of_range=rejected)


def fraction_to_percent(da: xr.DataArray) -> xr.DataArray:
    """Convert a 0-1 fraction to percent, refusing values already in percent."""
    if bool((da > 1.0 + 1e-6).any()):
        raise ValueError(
            f"{da.name} has values above 1: it already looks like percent, "
            "so it is not converted again"
        )
    out = da * 100.0
    out.attrs = dict(da.attrs)
    out.attrs.update(
        units="%",
        unit_note="stored as a 0-1 fraction labelled 'percent'; converted to %",
    )
    return out


def decode_sss(ds: xr.Dataset) -> xr.Dataset:
    """SSS dataset with fill values, ranges and the ice fraction unit decoded."""
    out = ds.copy()
    for name, (low, high) in SSS_VALID_RANGE.items():
        if name in out:
            out[name] = mask_fill_and_range(out[name], low, high)
    if "sea_ice_fraction" in out:
        out["sea_ice_fraction"] = fraction_to_percent(out["sea_ice_fraction"])
    return out


def decode_status_flag(flag: xr.DataArray) -> xr.Dataset:
    """Split a CF bit-field flag into one boolean per bit.

    Names and bits come from the ``flag_meanings`` and ``flag_masks``
    attributes. Where the flag itself is missing every bit is False and
    ``flag_missing`` is True.
    """
    meanings = flag.attrs["flag_meanings"].split()
    masks = [int(m) for m in np.atleast_1d(flag.attrs["flag_masks"])]
    if len(meanings) != len(masks):
        raise ValueError("flag_meanings and flag_masks have different lengths")
    for mask in masks:
        if mask <= 0 or mask & (mask - 1):
            raise ValueError(f"flag mask {mask} is not a single bit")

    missing = flag.isnull()
    bits = flag.fillna(0).astype("int64")
    decoded = {
        meaning: ((bits & mask) != 0).assign_attrs(flag_mask=mask)
        for meaning, mask in zip(meanings, masks, strict=True)
    }
    known = sum(masks)
    if bool(((bits & ~known) != 0).any()):
        raise ValueError("status_flag has bits set that flag_masks does not describe")
    decoded["flag_missing"] = missing
    return xr.Dataset(decoded)


def flag_frequencies(flags: xr.Dataset) -> dict[str, float]:
    """Share of non-missing samples with each bit set."""
    present = ~flags["flag_missing"]
    n = int(present.sum())
    return {
        name: float((flags[name] & present).sum()) / n
        for name in flags.data_vars
        if name != "flag_missing"
    }


def main(raw_dir: Path = DEFAULT_RAW_DIR) -> None:
    with xr.open_dataset(raw_dir / SSS_MONTHLY.filename()) as ds:
        sss = decode_sss(ds.squeeze("depth", drop=True)).load()
    print("SSS")
    for name in SSS_VALID_RANGE:
        da = sss[name]
        print(
            f"  {name}: {float(da.min()):.3f} .. {float(da.max()):.3f} "
            f"[{da.attrs.get('units')}], missing {float(da.isnull().mean()):.2%}, "
            f"out of range {da.attrs['n_out_of_range']}"
        )

    print("Sea ice status_flag (share of samples with each bit set)")
    for request in SEA_ICE_MAIN:
        with xr.open_dataset(raw_dir / request.filename()) as ds:
            flags = decode_status_flag(ds["status_flag"].load())
        print(f"  {request.dataset_id}")
        for name, share in flag_frequencies(flags).items():
            print(f"    {name:20s} {share:8.4%}")


if __name__ == "__main__":
    main()
