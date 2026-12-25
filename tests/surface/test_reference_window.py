"""The climatology reference window: what it includes and what it ignores."""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from arctic_proj.surface.anomalies import monthly_anomalies
from arctic_proj.surface.climatology import (
    MIN_YEARS,
    REFERENCE_PERIOD,
    gridded_climatology,
    monthly_climatology,
)

PROCESSED = Path("data/processed")


def september(values: dict[int, float]) -> pd.DataFrame:
    return pd.DataFrame(
        {
            "time": pd.to_datetime([f"{y}-09-01" for y in values]),
            "x": list(values.values()),
        }
    )


def full_record(seed: int = 0) -> pd.DataFrame:
    """Monthly series 1993-2025 with noise, a trend and a seasonal cycle."""
    rng = np.random.default_rng(seed)
    times = pd.date_range("1993-01-01", "2025-05-01", freq="MS")
    x = (
        25.0
        + 0.05 * (times.year - 1993)
        + np.sin(2 * np.pi * times.month / 12)
        + rng.normal(0, 0.5, len(times))
    )
    return pd.DataFrame({"time": times, "x": x})


# --- Boundaries ---------------------------------------------------------------------


def test_first_and_last_reference_years_are_included() -> None:
    clim = monthly_climatology(
        september({2009: 100.0, 2010: 1.0, 2021: 3.0, 2022: 100.0}), "x", min_years=1
    )

    sep = clim.set_index("month").loc[9]
    assert sep["mean"] == pytest.approx(2.0)
    assert sep["n_years"] == 2


def test_reference_window_spans_twelve_years() -> None:
    start, end = REFERENCE_PERIOD
    df = september({y: 1.0 for y in range(1993, 2026)})

    clim = monthly_climatology(df, "x").set_index("month")

    assert clim.loc[9, "n_years"] == end - start + 1 == 12


def test_usable_from_exactly_min_years() -> None:
    enough = september({2010 + i: 1.0 for i in range(MIN_YEARS)})
    short = september({2010 + i: 1.0 for i in range(MIN_YEARS - 1)})

    assert monthly_climatology(enough, "x").set_index("month").loc[9, "usable"]
    assert not monthly_climatology(short, "x").set_index("month").loc[9, "usable"]


def test_years_only_outside_the_window_give_no_climatology() -> None:
    df = september({y: 25.0 for y in range(1993, 2010)})  # 17 years, all before 2010

    out = monthly_anomalies(df, "x")

    assert (out["clim_years"] == 0).all()
    assert out["anomaly"].isna().all()


# --- Independence from data outside the window --------------------------------------


def test_changing_data_outside_the_window_changes_nothing_inside() -> None:
    base = full_record()
    altered = base.copy()
    outside = ~altered["time"].dt.year.between(*REFERENCE_PERIOD)
    altered.loc[outside, "x"] += 10.0

    a, b = monthly_anomalies(base, "x"), monthly_anomalies(altered, "x")

    np.testing.assert_allclose(a["climatology"], b["climatology"])
    inside = ~outside
    np.testing.assert_allclose(a.loc[inside, "anomaly"], b.loc[inside, "anomaly"])
    np.testing.assert_allclose(
        b.loc[outside, "anomaly"] - a.loc[outside, "anomaly"], 10.0
    )


def test_anomalies_average_to_zero_inside_the_window_only() -> None:
    out = monthly_anomalies(full_record(), "x")
    year = out["time"].dt.year
    month = out["time"].dt.month

    inside = out[year.between(*REFERENCE_PERIOD)].groupby(month)["anomaly"].mean()
    before = out[year < REFERENCE_PERIOD[0]]["anomaly"].mean()

    np.testing.assert_allclose(inside, 0.0, atol=1e-12)
    assert before < -0.3  # the trend makes early years lower than the baseline


def test_another_window_can_be_passed_explicitly() -> None:
    df = september({2005: 1.0, 2006: 3.0, 2012: 50.0})

    clim = monthly_climatology(df, "x", period=(2005, 2006), min_years=2)

    assert clim.set_index("month").loc[9, "mean"] == pytest.approx(2.0)


def test_gridded_climatology_uses_the_same_window() -> None:
    years = range(2008, 2027)
    times = pd.to_datetime([f"{y}-09-01" for y in years])
    values = np.array([100.0 if not 2010 <= y <= 2021 else float(y) for y in years])
    field = xr.DataArray(
        values[:, None, None],
        dims=("time", "latitude", "longitude"),
        coords={"time": times, "latitude": [75.0], "longitude": [-150.0]},
    )

    sep = gridded_climatology(field).sel(month=9)

    assert sep["mean"].item() == pytest.approx(2015.5)
    assert sep["n_years"].item() == 12


# --- Real files ----------------------------------------------------------------------

REAL = [PROCESSED / "anomalies_monthly.csv", PROCESSED / "climatology_gridded.nc"]


@pytest.mark.skipif(
    not all(p.exists() for p in REAL), reason="processed anomaly files not present"
)
def test_real_anomalies_average_to_zero_over_the_window() -> None:
    m = pd.read_csv(REAL[0], parse_dates=["time"])
    ref = m[m["time"].dt.year.between(*REFERENCE_PERIOD) & m["anomaly"].notna()]
    groups = ["variable", "rule", "min_coverage", ref["time"].dt.month]

    means = ref.groupby(groups, dropna=False)["anomaly"].mean()

    assert len(means) > 0
    np.testing.assert_allclose(means, 0.0, atol=1e-4)
    assert m["clim_years"].max() <= 12


@pytest.mark.skipif(
    not all(p.exists() for p in REAL), reason="processed anomaly files not present"
)
def test_real_gridded_climatology_records_its_window() -> None:
    with xr.open_dataset(REAL[1]) as g:
        assert g.attrs["reference_period"] == "2010-2021"
        assert int(g.attrs["min_years"]) == MIN_YEARS
        assert int(g["sss_n_years"].max()) <= 12
        assert int(g["sic_n_years"].max()) <= 12
