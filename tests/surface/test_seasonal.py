"""Regional monthly and seasonal series, on small synthetic data."""

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from arctic_proj.surface.seasonal import (
    COVERAGE_SENSITIVITY,
    MIN_COVERAGE,
    SEASONS,
    apply_min_coverage,
    monthly_from_daily,
    regional_sic_daily,
    regional_sss,
    season_of,
    seasonal_means,
)

COORDS = {"latitude": [75.0], "longitude": [-150.0, -145.0]}
SPATIAL = ("latitude", "longitude")


def region() -> xr.Dataset:
    return xr.Dataset(
        {
            "cell_area": (SPATIAL, [[1.0, 3.0]]),
            "region_mask": (SPATIAL, [[True, True]]),
        },
        coords=COORDS,
    )


# --- Seasons ------------------------------------------------------------------------


def test_seasons_cover_every_month_once_within_a_year() -> None:
    months = [m for months in SEASONS.values() for m in months]

    assert sorted(months) == list(range(1, 13))
    assert SEASONS == {
        "winter": (1, 2, 3, 4),
        "melt": (5, 6, 7),
        "open_water": (8, 9),
        "freeze_up": (10, 11, 12),
    }


def test_season_of() -> None:
    assert season_of(1) == "winter"
    assert season_of(7) == "melt"
    assert season_of(9) == "open_water"
    assert season_of(12) == "freeze_up"


def test_coverage_thresholds_match_protocol() -> None:
    assert MIN_COVERAGE == 0.10
    assert set(COVERAGE_SENSITIVITY) == {0.05, 0.20}


# --- Regional SSS --------------------------------------------------------------------


def test_regional_sss_uses_only_ice_free_samples() -> None:
    t = pd.to_datetime(["2012-09-01"])
    dims = ("time", *SPATIAL)
    sss = xr.Dataset(
        {
            "sos": (dims, [[[26.0, 30.0]]]),
            "sos_valid_fraction": (dims, [[[1.0, 1.0]]]),
        },
        coords={"time": t, **COORDS},
    )
    masks = xr.Dataset(
        {"ice_free": (("rule", *dims), [[[[True, True]]], [[[True, False]]]])},
        coords={"rule": ["mean15", "max15"], "time": t, **COORDS},
    )

    table = regional_sss(sss, masks, region()).set_index("rule")

    # Both cells: (26 * 1 + 30 * 3) / 4 = 29; only the first cell: 26.
    assert table.loc["mean15", "sss"] == pytest.approx(29.0)
    assert table.loc["max15", "sss"] == pytest.approx(26.0)
    assert table.loc["mean15", "coverage"] == pytest.approx(1.0)
    assert table.loc["max15", "coverage"] == pytest.approx(0.25)


def test_regional_sss_is_nan_when_everything_is_ice() -> None:
    t = pd.to_datetime(["2012-03-01"])
    dims = ("time", *SPATIAL)
    sss = xr.Dataset(
        {"sos": (dims, [[[30.0, 30.0]]]), "sos_valid_fraction": (dims, [[[1.0, 1.0]]])},
        coords={"time": t, **COORDS},
    )
    masks = xr.Dataset(
        {"ice_free": (("rule", *dims), [[[[False, False]]]])},
        coords={"rule": ["mean15"], "time": t, **COORDS},
    )

    row = regional_sss(sss, masks, region()).iloc[0]

    assert np.isnan(row["sss"])
    assert row["coverage"] == 0.0


# --- Regional SIC --------------------------------------------------------------------


def test_regional_sic_daily_and_monthly() -> None:
    t = pd.date_range("2012-09-29", periods=3)  # 29, 30 Sep and 1 Oct
    dims = ("time", *SPATIAL)
    sic = xr.Dataset(
        {
            "ice_conc": (dims, [[[0.0, 40.0]], [[20.0, 20.0]], [[80.0, 80.0]]]),
            "ice_conc_valid_fraction": (dims, np.ones((3, 1, 2))),
        },
        coords={"time": t, **COORDS},
    )

    daily = regional_sic_daily(sic, region())
    monthly = monthly_from_daily(daily)

    np.testing.assert_allclose(daily.values, [30.0, 20.0, 80.0])
    assert monthly["sic"].tolist() == pytest.approx([25.0, 80.0])
    assert monthly["n_days"].tolist() == [2, 1]


# --- Coverage threshold and seasonal means -----------------------------------


def monthly_table(rows) -> pd.DataFrame:
    df = pd.DataFrame(rows, columns=["time", "sss", "coverage"])
    df["time"] = pd.to_datetime(df["time"])
    return df


def test_min_coverage_flags_months() -> None:
    t = monthly_table(
        [
            ("2012-08-01", 25.0, 0.10),
            ("2012-09-01", 26.0, 0.09),
            ("2012-10-01", np.nan, 0.5),
        ]
    )

    out = apply_min_coverage(t, 0.10)

    assert out["valid"].tolist() == [True, False, False]
    assert (out["min_coverage"] == 0.10).all()
    with pytest.raises(ValueError):
        apply_min_coverage(t, 10)


def test_seasonal_mean_uses_only_valid_months() -> None:
    t = apply_min_coverage(
        monthly_table(
            [
                ("2012-08-01", 25.0, 0.30),
                ("2012-09-01", 27.0, 0.40),
                ("2013-08-01", 24.0, 0.02),  # fails coverage
                ("2013-09-01", 26.0, 0.20),
            ]
        ),
        0.10,
    )

    out = seasonal_means(t, "sss", valid="valid").set_index(["year", "season"])

    assert out.loc[(2012, "open_water"), "sss"] == pytest.approx(26.0)
    assert out.loc[(2012, "open_water"), "complete"]
    assert out.loc[(2013, "open_water"), "sss"] == pytest.approx(26.0)
    assert out.loc[(2013, "open_water"), "n_valid_months"] == 1
    assert not out.loc[(2013, "open_water"), "complete"]


def test_season_without_valid_months_is_nan() -> None:
    t = apply_min_coverage(monthly_table([("2012-03-01", np.nan, 0.0)]), 0.10)

    row = seasonal_means(t, "sss", valid="valid").iloc[0]

    assert row["season"] == "winter"
    assert np.isnan(row["sss"])
    assert row["n_valid_months"] == 0
    assert row["n_months"] == 4


def test_seasons_do_not_cross_years() -> None:
    sic = pd.DataFrame(
        {
            "time": pd.to_datetime(["2011-12-01", "2012-01-01", "2012-02-01"]),
            "sic": [90.0, 99.0, 100.0],
        }
    )

    out = seasonal_means(sic, "sic").set_index(["year", "season"])

    assert out.loc[(2011, "freeze_up"), "sic"] == pytest.approx(90.0)
    assert out.loc[(2012, "winter"), "sic"] == pytest.approx(99.5)


def test_seasonal_rows_follow_season_order() -> None:
    sic = pd.DataFrame(
        {
            "time": pd.date_range("2012-01-01", periods=12, freq="MS"),
            "sic": np.arange(12.0),
        }
    )

    out = seasonal_means(sic, "sic")

    assert out["season"].tolist() == list(SEASONS)
    assert out["sic"].tolist() == pytest.approx([1.5, 5.0, 7.5, 10.0])
    assert out["complete"].all()
