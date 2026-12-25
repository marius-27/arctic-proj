"""Checks of vertical salinity profiles, on small synthetic columns."""

from datetime import date

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from arctic_proj.data.download import BEAUFORT_BBOX, REQUESTS, TOPAZ_SALINITY
from arctic_proj.freshwater.topaz import (
    S_REF,
    check_profiles,
    column_checks,
    profile_table,
    reference_depth,
)

DEPTHS = [0.0, 100.0, 200.0, 400.0]
NAN = np.nan


def columns(*profiles, depths=DEPTHS, units="m", positive="down") -> xr.DataArray:
    """One month of columns along longitude, all at 75 N."""
    data = np.array(profiles, dtype=float).T[None, :, None, :]
    lon = -150.0 + np.arange(len(profiles))
    return xr.DataArray(
        data,
        dims=("time", "depth", "latitude", "longitude"),
        coords={
            "time": pd.to_datetime(["2016-09-01"]),
            "depth": ("depth", depths, {"units": units, "positive": positive}),
            "latitude": [75.0],
            "longitude": lon,
        },
        name="so",
    )


def sea_floor(*depths) -> xr.DataArray:
    return xr.DataArray(
        [list(depths)],
        dims=("latitude", "longitude"),
        coords={
            "latitude": [75.0],
            "longitude": -150.0 + np.arange(len(depths)),
        },
        name="model_depth",
    )


def test_request_covers_the_protocol_fwc_period() -> None:
    assert (TOPAZ_SALINITY.start, TOPAZ_SALINITY.end) == (
        date(2003, 1, 1),
        date(2024, 12, 31),
    )
    assert TOPAZ_SALINITY.bbox == BEAUFORT_BBOX
    assert REQUESTS["topaz"] == (TOPAZ_SALINITY,)


def test_reference_salinity_is_the_protocol_value() -> None:
    assert S_REF == 34.8


def test_reference_depth_is_interpolated_between_levels() -> None:
    so = columns([28.0, 32.8, 34.3, 35.3])
    # From 34.3 at 200 m to 35.3 at 400 m: 34.8 is halfway.
    assert reference_depth(so).item() == pytest.approx(300.0)


def test_reference_depth_on_a_level_and_at_the_surface() -> None:
    so = columns([28.0, 32.0, 34.8, 35.0], [34.9, 35.0, 35.0, 35.0])
    np.testing.assert_allclose(reference_depth(so).values.ravel(), [200.0, 0.0])


def test_reference_depth_is_nan_when_never_reached() -> None:
    so = columns([28.0, 30.0, 32.0, 34.0], [28.0, 30.0, NAN, NAN], [NAN] * 4)
    assert reference_depth(so).isnull().all()


def test_reference_depth_uses_the_first_crossing() -> None:
    so = columns([33.8, 35.8, 34.0, 35.0])
    assert reference_depth(so).item() == pytest.approx(50.0)
    assert column_checks(so, sea_floor(500.0))["drops_below_again"].item()


def test_missing_levels_are_gaps_only_above_the_deepest_valid_one() -> None:
    so = columns(
        [28.0, NAN, 34.0, 35.0],  # hole in the middle
        [NAN, 32.0, 34.0, 35.0],  # surface missing
        [28.0, 32.0, NAN, NAN],  # ends at the sea floor
        [NAN] * 4,  # land
    )
    checks = column_checks(so, sea_floor(500.0, 500.0, 150.0, NAN))
    assert checks["has_gap"].values.ravel().tolist() == [True, True, False, False]
    assert checks["has_profile"].values.ravel().tolist() == [True, True, True, False]
    assert checks["unsampled_depth"].values.ravel()[2] == pytest.approx(50.0)


def test_order_of_levels_does_not_matter() -> None:
    so = columns([28.0, 32.8, 34.3, 35.3])
    checks = column_checks(so.isel(depth=slice(None, None, -1)), sea_floor(500.0))
    assert checks["reference_depth"].item() == pytest.approx(300.0)


@pytest.mark.parametrize(
    "changes",
    [
        {"units": "km"},
        {"positive": "up"},
        {"depths": [5.0, 100.0, 200.0, 400.0]},
        {"depths": [0.0, 100.0, 100.0, 400.0]},
    ],
)
def test_unexpected_depth_axes_are_refused(changes) -> None:
    with pytest.raises(ValueError, match="[Dd]epth"):
        check_profiles(columns([28.0, 32.0, 34.0, 35.0], **changes))


def test_table_counts_only_columns_deeper_than_300_m() -> None:
    so = columns(
        [28.0, 32.8, 34.3, 35.3],
        [28.0, 30.0, 32.0, 34.0],
        [28.0, 32.0, NAN, NAN],  # shelf: not counted
    )
    ds = xr.Dataset({"so": so, "model_depth": sea_floor(450.0, 500.0, 150.0)})
    row = profile_table(ds).iloc[0]
    assert row["n_columns"] == 2
    assert row["n_missing_profile"] == 0
    assert row["share_reaching_ref"] == pytest.approx(0.5)
    assert row["mean_reference_depth"] == pytest.approx(300.0)
    assert row["median_unsampled_depth"] == pytest.approx(75.0)
