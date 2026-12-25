"""End of the usable SSS record and the check that it has no break.

The multi-year SSS product shifts to another level at the end of 2021 (see
"SSS record end" in the protocol, section 8). The analysis therefore uses
SSS until SSS_END only. ``arctic_proj.data.grid`` applies this when it writes the
SSS on the common grid, so every later step gets the same record.

The check compares the mean SSS of the whole region, before ice masking,
with the same month one year earlier. A break is a change above
BREAK_THRESHOLD in at least BREAK_MONTHS consecutive months. Smaller breaks
are not detected.
"""

from __future__ import annotations

import pandas as pd
import xarray as xr

SSS_END = "2021-10-31"
BREAK_THRESHOLD = 0.5
BREAK_MONTHS = 3


def yearly_changes(sss: xr.DataArray, region: xr.Dataset) -> pd.DataFrame:
    """Regional mean SSS by month and its change from one year earlier."""
    area = region["cell_area"].where(region["region_mask"].astype(bool), 0.0)
    mean = sss.weighted(area).mean(("latitude", "longitude")).to_series()
    mean = mean.asfreq("MS")
    out = pd.DataFrame({"sss": mean, "change": mean - mean.shift(12)})
    out.index.name = "time"
    return out


def find_breaks(change: pd.Series) -> list[pd.Timestamp]:
    """First month of every run of large changes that is long enough."""
    large = change.abs() > BREAK_THRESHOLD
    run = (large != large.shift()).cumsum()
    return [
        months.index[0]
        for _, months in large.groupby(run)
        if months.iloc[0] and len(months) >= BREAK_MONTHS
    ]


def usable_record(sss: xr.Dataset, region: xr.Dataset) -> xr.Dataset:
    """SSS until SSS_END; refuses a record that still contains a break."""
    kept = sss.sel(time=slice(None, SSS_END))
    breaks = find_breaks(yearly_changes(kept["sos"], region)["change"])
    if breaks:
        raise ValueError(
            f"SSS record has a break before its end {SSS_END}: "
            + ", ".join(f"{b:%Y-%m}" for b in breaks)
        )
    return kept
