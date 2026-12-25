"""Diagnostic charts drawn from small synthetic tables."""

import numpy as np
import pandas as pd
import pytest
from matplotlib.colors import to_hex

from arctic_proj.plots.diagnostics import (
    RULE_LABELS,
    coverage_figure,
    lag_figure,
    select,
    sensitivity_figure,
)
from arctic_proj.plots.style import AXIS, SERIES
from arctic_proj.stats.association import WINDOWS
from arctic_proj.stats.bootstrap import STATISTICS
from arctic_proj.surface.masking import ALL_RULES


def bootstrap_table(robust: set[tuple]) -> pd.DataFrame:
    """Every configuration; ``robust`` lists (rule, coverage, window, statistic)."""
    rows = []
    for rule in ALL_RULES:
        for coverage in (0.05, 0.10, 0.20):
            for i, window in enumerate(WINDOWS):
                for statistic in STATISTICS:
                    estimate = -0.1 * (i + 1)
                    rows.append(
                        {
                            "rule": rule.name,
                            "min_coverage": coverage,
                            "window": window.name,
                            "statistic": statistic,
                            "n": 20 + i,
                            "estimate": estimate,
                            "ci95_low": estimate - 0.1,
                            "ci95_high": estimate + 0.1,
                            "ci_bonf_low": estimate - 0.2,
                            "ci_bonf_high": estimate + 0.2,
                            "robust": (rule.name, coverage, window.name, statistic)
                            in robust,
                            "main_config": rule.name == "mean15" and coverage == 0.10,
                        }
                    )
    return pd.DataFrame(rows)


def markers(ax) -> list[tuple[float, str]]:
    """(estimate, fill colour) of the point markers, from top to bottom."""
    points = [line for line in ax.lines if line.get_marker() == "o"]
    points.sort(key=lambda line: line.get_ydata()[0])
    return [(p.get_xdata()[0], to_hex(p.get_markerfacecolor())) for p in points]


def test_rows_follow_the_protocol_order_whatever_the_table_order() -> None:
    table = bootstrap_table(set()).sample(frac=1, random_state=0)
    assert select(table, "pearson").index.tolist() == [w.name for w in WINDOWS]


def test_lag_figure_fills_only_robust_results() -> None:
    table = bootstrap_table({("mean15", 0.10, "sep_lag1", "pearson")})
    left, right = lag_figure(table).get_axes()
    drawn = markers(left)
    assert [x for x, _ in drawn] == pytest.approx([-0.1 * i for i in range(1, 7)])
    fills = [fill for _, fill in drawn]
    assert fills == ["#ffffff", SERIES[0], *["#ffffff"] * 4]
    assert len(markers(right)) == 2 * len(WINDOWS)


def test_sensitivity_figure_has_every_rule_and_threshold() -> None:
    assert set(RULE_LABELS) == {rule.name for rule in ALL_RULES}
    fig = sensitivity_figure(bootstrap_table({("mean30", 0.20, "sep_lag0", "pearson")}))
    axes = fig.get_axes()
    assert [ax.get_title(loc="left") for ax in axes] == [
        "Coverage ≥ 5 %",
        "Coverage ≥ 10 % (main)",
        "Coverage ≥ 20 %",
    ]
    fills = [[fill for _, fill in markers(ax)] for ax in axes]
    assert fills[2][0] == SERIES[0]  # the loosest rule is on top
    assert sum(fill == SERIES[0] for panel in fills for fill in panel) == 1


def test_coverage_figure_marks_years_below_the_minimum() -> None:
    time = pd.to_datetime(["2010-09-01", "2011-09-01", "2012-09-01"])
    table = pd.DataFrame(
        {"time": time, "rule": "mean15", "coverage": [0.099, 0.10, 0.5]}
    )
    # Another rule and a missing month must not be drawn.
    table = pd.concat(
        [
            table,
            table.assign(rule="mean30", coverage=1.0),
            pd.DataFrame(
                {
                    "time": pd.to_datetime(["2013-09-01"]),
                    "rule": "mean15",
                    "coverage": np.nan,
                }
            ),
        ]
    )
    september = coverage_figure(table).get_axes()[1]
    bars = september.patches
    assert [b.get_height() for b in bars] == pytest.approx([9.9, 10.0, 50.0])
    assert [to_hex(b.get_facecolor()) for b in bars] == [AXIS, SERIES[0], SERIES[0]]
    assert september.get_title(loc="left") == "September: 2 of 3 years used"
