"""The break check of the SSS record, on synthetic fields."""

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from arctic_proj.data.continuity import (
    BREAK_MONTHS,
    BREAK_THRESHOLD,
    SSS_END,
    find_breaks,
    usable_record,
    yearly_changes,
)
from arctic_proj.stats.periods import PERIODS
from arctic_proj.stats.sic_sensitivity import COMMON_PERIOD
from arctic_proj.surface.climatology import REFERENCE_PERIOD

DIMS = ("time", "latitude", "longitude")
COORDS = {"latitude": [75.0], "longitude": [-150.0, -149.0]}


def region() -> xr.Dataset:
    """One cell inside the region and one outside."""
    return xr.Dataset(
        {
            "cell_area": (DIMS[1:], [[1.0, 1.0]]),
            "region_mask": (DIMS[1:], [[True, False]]),
        },
        coords=COORDS,
    )


def record(step_from: str, step: float = 1.0) -> xr.Dataset:
    """An annual cycle to 2024, raised by ``step`` from a given month."""
    time = pd.date_range("2015-01-01", "2024-12-01", freq="MS")
    inside = 28 + np.cos(2 * np.pi * time.month / 12) + step * (time >= step_from)
    outside = 10.0 * (time.year % 2)  # must not matter
    values = np.stack([inside, outside], axis=-1)[:, None, :]
    return xr.Dataset({"sos": (DIMS, values)}, coords={"time": time, **COORDS})


def test_rules_match_the_protocol() -> None:
    assert (SSS_END, BREAK_THRESHOLD, BREAK_MONTHS) == ("2021-10-31", 0.5, 3)


def test_all_analyses_end_with_the_sss_record() -> None:
    year = pd.Timestamp(SSS_END).year
    assert COMMON_PERIOD[1] == SSS_END
    assert REFERENCE_PERIOD[1] == PERIODS["all"][1] == PERIODS["core"][1] == year


def test_a_step_is_found_once_at_its_first_month() -> None:
    changes = yearly_changes(record("2021-12-01")["sos"], region())["change"]
    assert find_breaks(changes) == [pd.Timestamp("2021-12-01")]
    assert changes.loc["2020"].abs().max() == pytest.approx(0.0)


@pytest.mark.parametrize("months, found", [(2, 0), (3, 1)])
def test_a_break_needs_three_consecutive_months(months, found) -> None:
    change = pd.Series(0.0, index=pd.date_range("2016-01-01", periods=24, freq="MS"))
    change.iloc[5 : 5 + months] = -0.6
    assert len(find_breaks(change)) == found


def test_record_is_cut_before_the_break() -> None:
    kept = usable_record(record("2021-12-01"), region())
    assert pd.Timestamp(kept["time"].values[-1]) == pd.Timestamp("2021-10-01")


def test_an_earlier_break_is_refused() -> None:
    with pytest.raises(ValueError, match="2018-04"):
        usable_record(record("2018-04-01"), region())
