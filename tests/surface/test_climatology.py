"""Monthly climatologies, on synthetic series and grids."""

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from arctic_proj.surface.climatology import (
    MIN_YEARS,
    REFERENCE_PERIOD,
    gridded_climatology,
    in_reference,
    monthly_climatology,
)


def series(rows, valid=None) -> pd.DataFrame:
    df = pd.DataFrame(rows, columns=["time", "x"])
    df["time"] = pd.to_datetime(df["time"])
    if valid is not None:
        df["valid"] = valid
    return df


def test_reference_period_and_minimum_years_match_protocol() -> None:
    assert REFERENCE_PERIOD == (2010, 2021)
    assert MIN_YEARS == 5


def test_in_reference_is_inclusive() -> None:
    times = pd.to_datetime(["2009-12-01", "2010-01-01", "2021-12-01", "2022-01-01"])

    assert in_reference(times).tolist() == [False, True, True, False]
    with pytest.raises(ValueError):
        in_reference(times, (2021, 2010))


def test_climatology_uses_only_reference_years() -> None:
    df = series(
        [("2009-09-01", 100.0)]
        + [(f"{y}-09-01", float(y - 2010)) for y in range(2010, 2022)]
        + [("2022-09-01", 100.0)]
    )

    clim = monthly_climatology(df, "x").set_index("month")

    assert clim.loc[9, "mean"] == pytest.approx(5.5)  # mean of 0..11
    assert clim.loc[9, "n_years"] == 12
    assert clim.loc[9, "std"] == pytest.approx(np.std(np.arange(12), ddof=1))


def test_invalid_months_are_left_out() -> None:
    df = series(
        [(f"{y}-08-01", 25.0) for y in range(2010, 2016)] + [("2016-08-01", 40.0)],
        valid=[True] * 6 + [False],
    )

    clim = monthly_climatology(df, "x", valid="valid").set_index("month")

    assert clim.loc[8, "mean"] == pytest.approx(25.0)
    assert clim.loc[8, "n_years"] == 6


def test_months_with_too_few_years_are_not_usable() -> None:
    df = series(
        [(f"{y}-07-01", 23.0) for y in (2012, 2019)]
        + [(f"{y}-09-01", 25.0) for y in range(2010, 2015)]
    )

    clim = monthly_climatology(df, "x").set_index("month")

    assert not clim.loc[7, "usable"] and clim.loc[7, "n_years"] == 2
    assert clim.loc[9, "usable"] and clim.loc[9, "n_years"] == 5


def test_every_calendar_month_has_a_row() -> None:
    clim = monthly_climatology(series([("2012-09-01", 1.0)]), "x")

    assert clim["month"].tolist() == list(range(1, 13))
    assert clim.loc[clim["month"] == 1, "n_years"].item() == 0
    assert np.isnan(clim.loc[clim["month"] == 1, "mean"].item())


def test_gridded_climatology_counts_years_per_cell() -> None:
    times = pd.date_range("2010-09-01", periods=6, freq="12MS")  # Sep 2010-2015
    values = np.stack([np.full((1, 2), 20.0 + i) for i in range(6)])
    keep = np.ones((6, 1, 2), dtype=bool)
    keep[:2, 0, 1] = False  # second cell icy in 2010 and 2011
    coords = {"time": times, "latitude": [75.0], "longitude": [-150.0, -149.0]}
    dims = ("time", "latitude", "longitude")
    field = xr.DataArray(values, dims=dims, coords=coords, attrs={"units": ".001"})
    mask = xr.DataArray(keep, dims=dims, coords=coords)

    clim = gridded_climatology(field, mask)
    sep = clim.sel(month=9)

    np.testing.assert_allclose(sep["mean"].values, [[22.5, 23.5]])
    assert sep["n_years"].values.tolist() == [[6, 4]]
    assert sep["usable"].values.tolist() == [[True, False]]
    assert clim.sizes["month"] == 12
    assert clim.sel(month=1)["n_years"].values.tolist() == [[0, 0]]
    assert clim["mean"].attrs["units"] == ".001"
    assert clim.attrs["reference_period"] == "2010-2021"


def test_gridded_climatology_ignores_years_outside_period() -> None:
    times = pd.to_datetime(["2005-09-01", "2012-09-01"])
    field = xr.DataArray(
        [[[100.0]], [[25.0]]],
        dims=("time", "latitude", "longitude"),
        coords={"time": times, "latitude": [75.0], "longitude": [-150.0]},
    )

    clim = gridded_climatology(field, min_years=1)

    assert clim.sel(month=9)["mean"].item() == pytest.approx(25.0)
