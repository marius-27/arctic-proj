"""Splitting regional SSS into sampling and local parts, on synthetic fields."""

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from arctic_proj.stats.sampling import (
    MOSTLY,
    WINDOW,
    slope_table,
    split_series,
    verdict,
)

YEARS = range(1993, 2025)
FRESH_TO_SALTY = np.array([24.0, 26.0, 28.0, 30.0])
COORDS = {"latitude": [75.0], "longitude": [-140.0, -145.0, -150.0, -155.0]}
DIMS = ("time", "latitude", "longitude")


def scene(n_open, local=0.0):
    """Four equal cells; the ``n_open`` freshest ones are ice-free each year."""
    time = pd.to_datetime([f"{y}-09-01" for y in YEARS])
    n_open = np.broadcast_to(n_open, len(time))
    salinity = FRESH_TO_SALTY + np.broadcast_to(local, len(time))[:, None]
    keep = np.arange(4) < n_open[:, None]
    coords = {"time": time, **COORDS}
    sss = xr.Dataset(
        {
            "sos": (DIMS, salinity[:, None, :]),
            "sos_valid_fraction": (DIMS, np.ones((len(time), 1, 4))),
        },
        coords=coords,
    )
    region = xr.Dataset(
        {
            "cell_area": (DIMS[1:], np.ones((1, 4))),
            "region_mask": (DIMS[1:], np.ones((1, 4), dtype=bool)),
        },
        coords=COORDS,
    )
    return sss, xr.DataArray(keep[:, None, :], coords=coords, dims=DIMS), region


@pytest.fixture
def n_open() -> np.ndarray:
    return np.random.default_rng(1).integers(1, 5, size=len(YEARS))


def test_rule_matches_the_protocol() -> None:
    assert (WINDOW.name, MOSTLY) == ("sep_lag0", 0.5)


def test_unchanging_salinity_gives_a_pure_sampling_effect(n_open) -> None:
    series = split_series(*scene(n_open), 9)
    assert np.allclose(series["local"], 0.0)
    assert np.allclose(series["sampling"], 23.0 + n_open)
    # More ice, fewer open cells: a negative slope with no change anywhere.
    slopes = slope_table(series.assign(sic=100.0 - 25.0 * n_open), n_resamples=200)
    share, mostly = verdict(slopes)
    assert share == pytest.approx(1.0)
    assert mostly


def test_a_constant_sampled_area_gives_a_pure_local_effect() -> None:
    ice = np.random.default_rng(2).normal(size=len(YEARS))
    series = split_series(*scene(3, local=-0.1 * ice), 9)
    assert np.allclose(series["sampling"], series["sampling"].iloc[0])
    share, mostly = verdict(slope_table(series.assign(sic=ice), n_resamples=200))
    assert share == pytest.approx(0.0, abs=1e-9)
    assert not mostly


def test_parts_and_their_slopes_add_up(n_open) -> None:
    rng = np.random.default_rng(3)
    series = split_series(*scene(n_open, local=rng.normal(size=len(YEARS))), 9)
    assert np.allclose(series["sampling"] + series["local"], series["observed"])
    slopes = slope_table(series.assign(sic=rng.normal(size=len(YEARS))), 50)
    for name in ("slope_simple", "slope_trend"):
        rows = slopes[(slopes["statistic"] == name) & (slopes["period"] == "all")]
        e = rows.set_index("part")["estimate"]
        assert e["sampling"] + e["local"] == pytest.approx(e["observed"])


def test_cells_without_a_fixed_value_are_left_out_and_reported() -> None:
    n_open = np.full(len(YEARS), 3)
    n_open[-4:] = 4  # the saltiest cell is open in only four years
    series = split_series(*scene(n_open), 9)
    assert series["field_share"].iloc[-1] == pytest.approx(0.75)
    assert series["field_share"].iloc[0] == pytest.approx(1.0)
    assert np.allclose(series["observed"], 26.0)
