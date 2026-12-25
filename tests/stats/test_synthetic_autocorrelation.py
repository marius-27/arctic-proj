"""Monte Carlo checks of the association tests on synthetic series.

Series of 29 years, like September in the main configuration, are drawn
with known properties. Two independent series should be called
significant in about 5 % of cases at alpha = 0.05; the checks allow for
Monte Carlo noise (about +/- 1 percentage point here) and for the slightly
conservative effective-N correction.

Measured while writing these tests (2000 draws each): with lag-1
autocorrelation 0.6 the naive t-test gives 15.9 % false positives and the
effective-N test 4.6 %; a shared trend gives 90 % with the simple model
and 4.8 % with the trend model. A 95 % moving-block bootstrap interval on
its own excludes zero in about 18 % of independent AR(1) cases, so it is
never used alone: a result must also pass the effective-N test.

Every draw is seeded, so these tests are deterministic.
"""

import numpy as np
import pandas as pd
import pytest

from arctic_proj.stats.association import correlate
from arctic_proj.stats.bootstrap import bootstrap_window
from arctic_proj.stats.regression import fit_window

N_YEARS = 29
ALPHA = 0.05


def ar1(rng: np.random.Generator, n: int, phi: float) -> np.ndarray:
    """Stationary AR(1) series with unit innovations."""
    x = np.empty(n)
    x[0] = rng.normal() / np.sqrt(1 - phi**2)
    for i in range(1, n):
        x[i] = phi * x[i - 1] + rng.normal()
    return x


def yearly(sss, sic, start: int = 1996) -> pd.DataFrame:
    return pd.DataFrame({"sss": sss, "sic": sic}, index=range(start, start + len(sss)))


def rejection_rates(phi: float, draws: int, seed: int) -> tuple[float, float]:
    rng = np.random.default_rng(seed)
    naive = eff = 0
    for _ in range(draws):
        p = yearly(ar1(rng, N_YEARS, phi), ar1(rng, N_YEARS, phi))
        c = correlate(p["sss"], p["sic"], "pearson")
        naive += c["p_naive"] < ALPHA
        eff += c["p_eff"] < ALPHA
    return naive / draws, eff / draws


# --- Independent series ---------------------------------------------------------------


def test_white_noise_gives_nominal_false_positive_rate() -> None:
    naive, eff = rejection_rates(0.0, 1000, seed=10)

    assert 0.03 <= naive <= 0.075
    assert 0.025 <= eff <= 0.075


@pytest.mark.parametrize("phi", [0.6, 0.8])
def test_effective_n_controls_autocorrelated_false_positives(phi: float) -> None:
    naive, eff = rejection_rates(phi, 1000, seed=11)

    assert naive > 0.11  # the naive test is fooled by autocorrelation
    assert eff <= 0.075  # the effective-N test is not


def test_effective_n_still_holds_with_missing_years() -> None:
    rng = np.random.default_rng(12)
    hits = 0
    draws = 800
    for _ in range(draws):
        p = yearly(ar1(rng, 37, 0.6), ar1(rng, 37, 0.6), start=1988)
        p = p.drop(rng.choice(p.index, 8, replace=False))  # 29 years left, with gaps
        hits += correlate(p["sss"], p["sic"], "pearson")["p_eff"] < ALPHA

    assert hits / draws <= 0.075


def test_spearman_is_controlled_too() -> None:
    rng = np.random.default_rng(13)
    hits = 0
    draws = 800
    for _ in range(draws):
        p = yearly(ar1(rng, N_YEARS, 0.6), ar1(rng, N_YEARS, 0.6))
        hits += correlate(p["sss"], p["sic"], "spearman")["p_eff"] < ALPHA

    assert hits / draws <= 0.075


# --- Shared trend ---------------------------------------------------------------------


def test_trend_model_rejects_a_spurious_trend_association() -> None:
    rng = np.random.default_rng(14)
    t = np.arange(N_YEARS, dtype=float)
    simple = trend = 0
    draws = 800
    for _ in range(draws):
        p = yearly(
            0.05 * t + rng.normal(scale=0.3, size=N_YEARS),
            -t + rng.normal(scale=6.0, size=N_YEARS),
        )
        simple += fit_window(p, "simple")["p_eff"] < ALPHA
        trend += fit_window(p, "trend")["p_eff"] < ALPHA

    assert simple / draws > 0.6
    assert trend / draws <= 0.075


# --- Combined rule with the bootstrap -------------------------------------------------


def test_robust_rule_keeps_false_positives_at_or_below_alpha() -> None:
    rng = np.random.default_rng(15)
    robust = 0
    draws = 300
    for _ in range(draws):
        p = yearly(ar1(rng, N_YEARS, 0.6), ar1(rng, N_YEARS, 0.6))
        boot = next(
            r
            for r in bootstrap_window(p, rng, 500, n_tests=1)
            if r["statistic"] == "pearson"
        )
        excludes_zero = boot["ci_bonf_low"] > 0 or boot["ci_bonf_high"] < 0
        p_eff = correlate(p["sss"], p["sic"], "pearson")["p_eff"]
        robust += excludes_zero and p_eff < ALPHA

    assert robust / draws <= 0.075


# --- Power ----------------------------------------------------------------------------


def test_a_real_association_is_still_detected() -> None:
    # True correlation about -0.6 between autocorrelated series.
    rng = np.random.default_rng(16)
    hits = 0
    draws = 500
    for _ in range(draws):
        sic = ar1(rng, N_YEARS, 0.6)
        sss = -0.6 * sic + 0.8 * ar1(rng, N_YEARS, 0.6)
        hits += correlate(pd.Series(sss), pd.Series(sic), "pearson")["p_eff"] < ALPHA

    assert hits / draws > 0.6


def test_a_real_association_survives_the_trend_term() -> None:
    rng = np.random.default_rng(17)
    t = np.arange(N_YEARS, dtype=float)
    hits = 0
    draws = 500
    for _ in range(draws):
        sic = -t + rng.normal(scale=6.0, size=N_YEARS)
        sss = -0.03 * sic + rng.normal(scale=0.15, size=N_YEARS)
        hits += fit_window(yearly(sss, sic), "trend")["p_eff"] < ALPHA

    assert hits / draws > 0.6
