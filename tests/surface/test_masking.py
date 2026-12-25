"""Ice-contamination masks for monthly SSS, on synthetic data."""

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from arctic_proj.surface.masking import (
    ALL_RULES,
    MAIN_RULE,
    SENSITIVITY_RULES,
    IceMaskRule,
    build_ice_masks,
    ice_free,
    mask_sss,
    monthly_sic_statistic,
)


def daily(values_by_month: dict[str, list[float]]) -> xr.DataArray:
    """Daily SIC for one cell; each month gets its listed days from day 1."""
    times, values = [], []
    for month, month_values in values_by_month.items():
        start = pd.Timestamp(month)
        times += list(pd.date_range(start, periods=len(month_values)))
        values += month_values
    return xr.DataArray(
        np.array(values, dtype=float),
        dims="time",
        coords={"time": times},
        name="ice_conc",
    )


def months(*labels: str) -> xr.DataArray:
    return xr.DataArray(pd.to_datetime(list(labels)), dims="time")


def sss_for(labels, sos) -> xr.Dataset:
    t = pd.to_datetime(list(labels))
    sos = np.array(sos, dtype=float)
    return xr.Dataset(
        {
            "sos": ("time", sos, {"units": ".001"}),
            "sos_error": ("time", np.full(sos.shape, 0.5)),
            "sos_valid_fraction": ("time", np.ones(sos.shape)),
        },
        coords={"time": t},
    )


# --- Rules ------------------------------------------------------------------------


def test_main_rule_is_monthly_mean_at_15_percent() -> None:
    assert (MAIN_RULE.statistic, MAIN_RULE.threshold) == ("mean", 15.0)


def test_sensitivity_rules_cover_protocol_alternatives() -> None:
    rules = {(r.statistic, r.threshold) for r in SENSITIVITY_RULES}

    assert rules == {("mean", 5.0), ("mean", 30.0), ("max", 15.0)}
    assert len({r.name for r in ALL_RULES}) == len(ALL_RULES)


def test_invalid_rules_are_refused() -> None:
    with pytest.raises(ValueError):
        IceMaskRule("x", "median", 15.0)
    with pytest.raises(ValueError):
        IceMaskRule("x", "mean", 0.15 * 1000)


# --- Monthly statistic and mask -----------------------------------------------------


def test_monthly_mean_and_max() -> None:
    sic = daily({"2012-09-01": [0.0, 10.0, 50.0], "2012-10-01": [20.0, 40.0]})

    np.testing.assert_allclose(monthly_sic_statistic(sic, "mean"), [20.0, 30.0])
    np.testing.assert_allclose(monthly_sic_statistic(sic, "max"), [50.0, 40.0])


def test_threshold_is_inclusive() -> None:
    sic = daily({"2012-08-01": [15.0, 15.0], "2012-09-01": [15.0, 15.02]})

    keep = ice_free(sic, months("2012-08-01", "2012-09-01"), MAIN_RULE)

    assert keep.values.tolist() == [True, False]


def test_brief_ice_passes_the_mean_but_not_the_max_rule() -> None:
    # Ice for 3 of 30 days: mean 9 %, maximum 90 %.
    sic = daily({"2012-09-01": [90.0] * 3 + [0.0] * 27})
    m = months("2012-09-01")

    assert ice_free(sic, m, MAIN_RULE).item()
    assert not ice_free(sic, m, IceMaskRule("max15", "max", 15.0)).item()


def test_unknown_ice_cover_is_excluded() -> None:
    sic = daily({"2012-08-01": [np.nan, np.nan], "2012-09-01": [0.0]})

    keep = ice_free(sic, months("2012-08-01", "2012-09-01", "2012-10-01"), MAIN_RULE)

    # August has no SIC value, October has no SIC data at all.
    assert keep.values.tolist() == [False, True, False]


def test_mask_works_per_cell() -> None:
    t = pd.date_range("2012-09-01", periods=2)
    sic = xr.DataArray(
        [[[0.0, 80.0]], [[10.0, 90.0]]],
        dims=("time", "latitude", "longitude"),
        coords={"time": t, "latitude": [75.0], "longitude": [-150.0, -140.0]},
    )

    keep = ice_free(sic, months("2012-09-01"), MAIN_RULE)

    assert keep.dims == ("time", "latitude", "longitude")
    assert keep.values.tolist() == [[[True, False]]]


# --- Applying the mask to SSS -------------------------------------------------------


def test_mask_sss_blanks_ice_covered_samples() -> None:
    sic = daily({"2012-03-01": [99.0, 98.0], "2012-09-01": [2.0, 4.0]})
    sss = sss_for(["2012-03-01", "2012-09-01"], [30.5, 26.0])

    out = mask_sss(sss, sic)

    assert np.isnan(out["sos"].values[0]) and out["sos"].values[1] == 26.0
    assert np.isnan(out["sos_error"].values[0])
    assert out["sos_valid_fraction"].values.tolist() == [0.0, 1.0]
    assert out["ice_free"].values.tolist() == [False, True]
    assert "15" in out["sos"].attrs["ice_mask"]
    assert out["sos"].attrs["units"] == ".001"
    # Input untouched.
    assert sss["sos"].values[0] == 30.5


def test_build_ice_masks_stacks_every_rule() -> None:
    sic = daily({"2012-09-01": [90.0] * 3 + [0.0] * 27})
    sss = sss_for(["2012-09-01"], [26.0])

    masks = build_ice_masks(sss, sic)

    assert list(masks["rule"].values) == [r.name for r in ALL_RULES]
    # mean 9 %: passes mean15 and mean30, fails mean5 and max15.
    assert masks["ice_free"].values.ravel().tolist() == [True, False, True, False]
    assert masks.attrs["main_rule"] == "mean15"
