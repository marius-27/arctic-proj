"""Coverage of valid, ice-free SSS, on a small synthetic grid."""

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from arctic_proj.surface.coverage import (
    by_calendar_month,
    coverage_table,
    year_by_month,
)

TIMES = pd.to_datetime(["2012-03-01", "2012-09-01"])
COORDS = {"latitude": [75.0], "longitude": [-150.0, -145.0, -140.0, -135.0]}


def region(area=(1.0, 1.0, 2.0, 4.0), mask=(True, True, True, False)) -> xr.Dataset:
    dims = ("latitude", "longitude")
    return xr.Dataset(
        {
            "cell_area": (dims, np.array([area], dtype=float)),
            "region_mask": (dims, np.array([mask])),
        },
        coords=COORDS,
    )


def sss(sos, fraction) -> xr.Dataset:
    dims = ("time", "latitude", "longitude")
    return xr.Dataset(
        {
            "sos": (dims, np.array(sos, dtype=float)),
            "sos_valid_fraction": (dims, np.array(fraction, dtype=float)),
        },
        coords={"time": TIMES, **COORDS},
    )


def masks(by_rule: dict[str, list]) -> xr.Dataset:
    dims = ("rule", "time", "latitude", "longitude")
    data = np.array(list(by_rule.values()), dtype=bool)
    return xr.Dataset(
        {"ice_free": (dims, data)},
        coords={"rule": list(by_rule), "time": TIMES, **COORDS},
    )


ALL_SSS = sss(
    sos=[[[30.0, 30.0, 30.0, 30.0]], [[26.0, 26.0, 26.0, 26.0]]],
    fraction=[[[1.0, 1.0, 1.0, 1.0]], [[1.0, 1.0, 1.0, 1.0]]],
)


def test_coverage_is_share_of_region_area() -> None:
    # March: all ice. September: first and third region cells ice-free.
    m = masks({"mean15": [[[0, 0, 0, 0]], [[1, 0, 1, 1]]]})

    table = coverage_table(ALL_SSS, m, region())

    march, sept = table["coverage"].tolist()
    assert march == 0.0
    # Region area 1 + 1 + 2 = 4; valid 1 + 2 = 3 (fourth cell is outside).
    assert sept == pytest.approx(0.75)
    assert table["n_cells"].tolist() == [0, 2]
    assert table["valid_area_km2"].tolist() == pytest.approx([0.0, 3.0])


def test_partial_valid_fraction_counts_partially() -> None:
    data = sss(
        sos=[[[30.0, 30.0, 30.0, 30.0]], [[26.0, 26.0, 26.0, 26.0]]],
        fraction=[[[1.0, 1.0, 1.0, 1.0]], [[0.5, 1.0, 1.0, 1.0]]],
    )
    m = masks({"mean15": [[[0, 0, 0, 0]], [[1, 0, 0, 0]]]})

    table = coverage_table(data, m, region())

    assert table["coverage"].tolist()[1] == pytest.approx(0.5 / 4)


def test_missing_sss_does_not_count_even_if_ice_free() -> None:
    data = sss(
        sos=[[[30.0, 30.0, 30.0, 30.0]], [[np.nan, 26.0, 26.0, 26.0]]],
        fraction=[[[1.0, 1.0, 1.0, 1.0]], [[0.7, 1.0, 1.0, 1.0]]],
    )
    m = masks({"mean15": [[[0, 0, 0, 0]], [[1, 0, 0, 0]]]})

    table = coverage_table(data, m, region())

    assert table["coverage"].tolist()[1] == 0.0
    assert table["n_cells"].tolist()[1] == 0


def test_one_row_per_rule_and_month() -> None:
    m = masks(
        {
            "mean15": [[[0, 0, 0, 0]], [[1, 1, 0, 0]]],
            "max15": [[[0, 0, 0, 0]], [[1, 0, 0, 0]]],
        }
    )

    table = coverage_table(ALL_SSS, m, region())

    assert len(table) == 4
    assert set(table["rule"]) == {"mean15", "max15"}
    assert list(table.columns) == [
        "time",
        "year",
        "month",
        "rule",
        "n_cells",
        "valid_area_km2",
        "coverage",
    ]
    sept = table[table["month"] == 9].set_index("rule")["coverage"]
    assert sept["mean15"] > sept["max15"]


def test_empty_region_is_refused() -> None:
    m = masks({"mean15": [[[1, 1, 1, 1]], [[1, 1, 1, 1]]]})

    with pytest.raises(ValueError, match="no cells"):
        coverage_table(ALL_SSS, m, region(mask=(False, False, False, False)))


def table_for(rows) -> pd.DataFrame:
    t = pd.DataFrame(rows, columns=["time", "rule", "coverage"])
    t["time"] = pd.to_datetime(t["time"])
    t["year"], t["month"] = t["time"].dt.year, t["time"].dt.month
    return t


def test_calendar_month_summary_averages_years() -> None:
    t = table_for(
        [
            ("2011-09-01", "mean15", 0.2),
            ("2012-09-01", "mean15", 0.6),
            ("2012-03-01", "mean15", 0.0),
        ]
    )

    months = by_calendar_month(t)

    assert months.shape == (12, 4)
    assert months.loc[9, "mean15"] == pytest.approx(0.4)
    assert months.loc[3, "mean15"] == 0.0
    assert np.isnan(months.loc[1, "mean15"])


def test_year_by_month_for_one_rule() -> None:
    t = table_for(
        [
            ("2012-09-01", "mean15", 0.8),
            ("2012-09-01", "max15", 0.5),
            ("1996-09-01", "mean15", 0.0),
        ]
    )

    years = year_by_month(t, "mean15")

    assert list(years.index) == [1996, 2012]
    assert years.loc[2012, 9] == pytest.approx(0.8)
    assert list(years.columns) == list(range(1, 13))
    with pytest.raises(ValueError):
        year_by_month(t, "mean30")
