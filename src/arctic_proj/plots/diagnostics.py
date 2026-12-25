"""Diagnostic charts: association by lag, its sensitivity, and coverage.

Three figures from the association and coverage tables:

- lags: the six predefined tests, as correlations and as SIC slopes with
  and without a linear trend;
- sensitivity: September, lag 0, for every ice rule and coverage threshold;
- coverage: valid share of the region by year, August to October.

Intervals are the bootstrap ones. The thick bar is the 95 % interval, the
thin one is widened for the six tests. A filled marker means the result is
robust by the protocol: Holm-adjusted p below 0.05 *and* the wide interval
excluding zero. The bootstrap alone is too permissive for series this short.

Run ``uv run python -m arctic_proj.plots.diagnostics`` after
``arctic_proj.stats.bootstrap`` and ``arctic_proj.surface.coverage`` to
write the figures to ``data/figures/``.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.axes import Axes
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from arctic_proj.data.grid import DEFAULT_PROCESSED_DIR
from arctic_proj.plots.maps import DEFAULT_FIGURE_DIR, MAP_MONTHS
from arctic_proj.plots.style import (
    AXIS,
    GRID,
    INK,
    INK_SECONDARY,
    SERIES,
    SIC_SOURCE,
    SSS_SOURCE,
    add_source,
    save,
    styled,
)
from arctic_proj.stats.association import WINDOWS
from arctic_proj.surface.masking import MAIN_RULE
from arctic_proj.surface.seasonal import COVERAGE_SENSITIVITY, MIN_COVERAGE

MONTH_NAMES = {6: "June", 7: "July", 8: "August", 9: "September", 10: "October"}
RULE_LABELS = {
    "mean30": "Monthly mean ≤ 30 %",
    "mean15": "Monthly mean ≤ 15 % (main)",
    "mean5": "Monthly mean ≤ 5 %",
    "max15": "Daily maximum ≤ 15 %",
}
"""Ice rules from the loosest to the strictest."""
SLOPE_LIMITS = (-0.1, 0.15)
"""Slope axis; intervals that leave it are marked with their end value."""


def draw_intervals(ax: Axes, rows: pd.DataFrame, y: np.ndarray, color: str) -> None:
    """Estimate, 95 % and widened intervals, one row per position in ``y``."""
    for row, position in zip(rows.itertuples(), y, strict=True):
        ax.plot(
            [row.ci_bonf_low, row.ci_bonf_high], [position] * 2, color=color, lw=1.0
        )
        ax.plot(
            [row.ci95_low, row.ci95_high], [position] * 2,
            color=color, lw=3.0, alpha=0.55, solid_capstyle="round",
        )  # fmt: skip
        ax.plot(
            row.estimate, position, marker="o", ms=7, mew=1.6, mec=color,
            mfc=color if row.robust else "white", zorder=5,
        )  # fmt: skip


def mark_cut_intervals(ax: Axes, rows: pd.DataFrame, y: np.ndarray) -> None:
    """State the end of every wide interval that leaves the slope axis."""
    low, high = SLOPE_LIMITS
    ax.set_xlim(low, high)
    for row, position in zip(rows.itertuples(), y, strict=True):
        for end, edge, sign, side in (
            (row.ci_bonf_low, low, -1, "left"),
            (row.ci_bonf_high, high, 1, "right"),
        ):
            if sign * end > sign * edge:
                arrow = "←" if sign < 0 else "→"
                ax.annotate(
                    f"{arrow} to {end:.2f}".replace("-", "−"), (edge, position),
                    xytext=(0, -5), textcoords="offset points", ha=side, va="top",
                    fontsize=7, color=INK_SECONDARY,
                )  # fmt: skip


def style_interval_axis(ax: Axes, y: np.ndarray, labels: list[str], xlabel: str):
    """Zero line, light vertical grid and row labels."""
    ax.axvline(0, color=INK_SECONDARY, lw=0.9, zorder=0)
    ax.grid(axis="x", color=GRID, lw=0.7)
    ax.set_axisbelow(True)
    ax.set_yticks(y, labels, color=INK)
    ax.set_ylim(max(y) + 0.6, min(y) - 0.6)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set_xlabel(xlabel)


def interval_legend(fig: Figure, extra: list | None = None) -> None:
    """Explain markers and bars under the panels."""
    c = INK_SECONDARY
    fig.legend(
        handles=[
            *(extra or []),
            Line2D([], [], color=c, marker="o", ms=7, lw=0, label="Robust"),
            Line2D(
                [], [], color=c, marker="o", mfc="white", mew=1.6, ms=7, lw=0,
                label="Not robust",
            ),
            Line2D([], [], color=c, lw=3, alpha=0.55, label="95 % interval"),
            Line2D([], [], color=c, lw=1, label="Interval for six tests"),
        ],
        loc="lower left", bbox_to_anchor=(0.0, 0.03), ncols=6, frameon=False,
        fontsize=8, columnspacing=1.4,
    )  # fmt: skip


def titles(fig: Figure, title: str, subtitle: str, top: float = 0.95) -> None:
    fig.text(0.01, top, title, fontsize=12, weight="bold")
    fig.text(0.01, top - 0.055, subtitle, color=INK_SECONDARY)


def select(table: pd.DataFrame, statistic: str) -> pd.DataFrame:
    """Main-configuration rows of one statistic, in the order of WINDOWS."""
    rows = table[table["main_config"] & (table["statistic"] == statistic)]
    return rows.set_index("window").loc[[w.name for w in WINDOWS]]


def lag_figure(boot: pd.DataFrame) -> Figure:
    """The six predefined tests in the main configuration."""
    pearson = select(boot, "pearson")
    simple, trend = select(boot, "slope_simple"), select(boot, "slope_trend")
    labels = [
        f"{MONTH_NAMES[w.sss_month]} SSS, {MONTH_NAMES[w.sic_month]} ice\n"
        f"lag {w.lag}, {pearson.loc[w.name, 'n']} years"
        for w in WINDOWS
    ]
    y = np.arange(len(WINDOWS), dtype=float)
    with styled():
        fig = Figure(figsize=(9.6, 5.6))
        left = fig.add_axes((0.22, 0.22, 0.34, 0.58))
        right = fig.add_axes((0.62, 0.22, 0.36, 0.58))
        draw_intervals(left, pearson, y, SERIES[0])
        style_interval_axis(left, y, labels, "Pearson correlation")
        left.set_xlim(-1, 1)
        left.set_xticks([-1, -0.5, 0, 0.5, 1])
        left.set_title("Correlation")
        draw_intervals(right, simple, y - 0.16, SERIES[0])
        draw_intervals(right, trend, y + 0.16, SERIES[1])
        style_interval_axis(
            right, y, [""] * len(y), "SSS change per percentage point of sea ice"
        )
        for rows, offset in ((simple, -0.16), (trend, 0.16)):
            mark_cut_intervals(right, rows, y + offset)
        right.set_title("Slope")
        right.set_xticks([-0.05, 0, 0.05, 0.1])
        titles(
            fig,
            "Surface salinity and sea ice anomalies, by lag",
            "Six predefined tests between years; monthly mean ice ≤ 15 %, "
            f"coverage ≥ {100 * MIN_COVERAGE:.0f} %",
        )
        interval_legend(
            fig,
            [
                Patch(color=SERIES[0], label="No trend term"),
                Patch(color=SERIES[1], label="With linear trend"),
            ],
        )
        add_source(fig, [SSS_SOURCE, SIC_SOURCE])
    return fig


def sensitivity_figure(boot: pd.DataFrame, window: str = "sep_lag0") -> Figure:
    """One test under every ice rule and coverage threshold."""
    rows = boot[(boot["window"] == window) & (boot["statistic"] == "pearson")]
    thresholds = sorted((MIN_COVERAGE, *COVERAGE_SENSITIVITY))
    y = np.arange(len(RULE_LABELS), dtype=float)
    with styled():
        fig = Figure(figsize=(9.6, 4.4))
        for i, threshold in enumerate(thresholds):
            ax = fig.add_axes((0.225 + 0.26 * i, 0.27, 0.235, 0.46))
            panel = rows[np.isclose(rows["min_coverage"], threshold)]
            panel = panel.set_index("rule").loc[list(RULE_LABELS)]
            draw_intervals(ax, panel, y, SERIES[0])
            names = list(RULE_LABELS.values()) if i == 0 else [""] * len(y)
            style_interval_axis(ax, y, names, "Pearson correlation")
            ax.set_xlim(-1, 1)
            ax.set_xticks([-0.5, 0, 0.5])
            main = " (main)" if np.isclose(threshold, MIN_COVERAGE) else ""
            ax.set_title(f"Coverage ≥ {100 * threshold:.0f} %{main}")
            for position, n in zip(y, panel["n"], strict=True):
                ax.text(
                    0.98, position, f"n = {n}", ha="right", va="center",
                    fontsize=7, color=INK_SECONDARY,
                )  # fmt: skip
        titles(
            fig,
            "September salinity and sea ice: sensitivity to the sample",
            "Same-month anomalies, ice rules from loosest to strictest; "
            "n is the number of years",
            top=0.93,
        )
        interval_legend(fig)
        add_source(fig, [SSS_SOURCE, SIC_SOURCE])
    return fig


def coverage_figure(coverage: pd.DataFrame) -> Figure:
    """Valid share of the region by year for the months used in the tests."""
    rows = coverage[coverage["rule"] == MAIN_RULE.name]
    with styled():
        fig = Figure(figsize=(9.6, 6.4))
        for i, (month, name) in enumerate(MAP_MONTHS.items()):
            ax = fig.add_axes((0.07, 0.665 - 0.255 * i, 0.91, 0.185))
            data = rows[rows["time"].dt.month == month].dropna(subset=["coverage"])
            enough = data["coverage"] >= MIN_COVERAGE
            ax.bar(
                data["time"].dt.year, 100 * data["coverage"], width=0.8,
                color=np.where(enough, SERIES[0], AXIS),
            )  # fmt: skip
            ax.axhline(100 * MIN_COVERAGE, color=INK, lw=0.9, ls=(0, (4, 3)))
            ax.grid(axis="y", color=GRID, lw=0.7)
            ax.set_axisbelow(True)
            ax.set_ylim(0, 100)
            ax.set_yticks([0, 50, 100])
            last = int(rows["time"].dt.year.max())
            ax.set_xlim(1992.3, last + 0.7)
            ax.set_xticks(range(1995, last + 1, 5))
            ax.set_ylabel("% of region")
            ax.set_title(f"{name}: {int(enough.sum())} of {len(data)} years used")
        titles(
            fig,
            "Observed part of the region, by year",
            "Share of the region with valid, ice-free salinity "
            "(monthly mean ice ≤ 15 %)",
            top=0.955,
        )
        fig.legend(
            handles=[
                Patch(color=SERIES[0], label="Used in the tests"),
                Patch(color=AXIS, label="Too little coverage, not used"),
                Line2D(
                    [], [], color=INK, lw=0.9, ls=(0, (4, 3)),
                    label=f"Minimum coverage, {100 * MIN_COVERAGE:.0f} %",
                ),
            ],
            loc="lower left", bbox_to_anchor=(0.0, 0.025), ncols=3, frameon=False,
            fontsize=8,
        )  # fmt: skip
        add_source(fig, [SSS_SOURCE, SIC_SOURCE])
    return fig


def main(
    processed: Path = DEFAULT_PROCESSED_DIR, out: Path = DEFAULT_FIGURE_DIR
) -> None:
    boot = pd.read_csv(processed / "association_bootstrap.csv")
    coverage = pd.read_csv(processed / "sss_coverage_monthly.csv", parse_dates=["time"])
    print(save(lag_figure(boot), out / "diagnostic_lags.png"))
    print(save(sensitivity_figure(boot), out / "diagnostic_sensitivity.png"))
    print(save(coverage_figure(coverage), out / "diagnostic_coverage.png"))


if __name__ == "__main__":
    main()
