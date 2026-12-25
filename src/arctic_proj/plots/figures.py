"""Export every figure of the report to ``docs/figures/``.

Each figure is written as PNG (300 dpi) and PDF. No creation date is stored
in the files, so with the same data and library versions a new export gives
the same files. The figures show aggregated results only and are versioned;
raw and processed data are not. Captions are in ``docs/figures/README.md``.

This module also draws the freshwater content comparison: TOPAZ and WHOI
July-October volumes with the published values.

Run ``uv run python -m arctic_proj.plots.figures`` after
``arctic_proj.surface.climatology``, ``arctic_proj.stats.bootstrap``,
``arctic_proj.surface.coverage`` and ``arctic_proj.freshwater.comparison``.
"""

from __future__ import annotations

from collections.abc import Iterable
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
from matplotlib.figure import Figure
from tqdm.auto import tqdm

from arctic_proj.data.domain import load_bathymetry
from arctic_proj.data.download import BATHYMETRY, DEFAULT_RAW_DIR
from arctic_proj.data.grid import DEFAULT_PROCESSED_DIR
from arctic_proj.freshwater.benchmarks import PUBLISHED, Benchmark
from arctic_proj.plots.diagnostics import (
    coverage_figure,
    lag_figure,
    sensitivity_figure,
)
from arctic_proj.plots.maps import region_figure, salinity_figure
from arctic_proj.plots.style import (
    GRID,
    INK,
    INK_SECONDARY,
    SERIES,
    add_source,
    styled,
)

REPORT_DIR = Path("docs/figures")
FORMATS = {
    "png": {"dpi": 300, "metadata": {"Software": None}},
    "pdf": {"dpi": 300, "metadata": {"CreationDate": None}},
}
FIGURES = (
    "map_region",
    "map_sss_climatology",
    "diagnostic_lags",
    "diagnostic_sensitivity",
    "diagnostic_coverage",
    "fwc_topaz_whoi",
)
FWC_SOURCES = (
    "TOPAZ: Copernicus Marine, doi.org/10.48670/moi-00007",
    "WHOI Beaufort Gyre Observing System",
    "published: Timmermans et al. 2025, doi.org/10.1029/2025JC023013",
)


def fwc_figure(
    yearly: pd.DataFrame, published: Iterable[Benchmark] = PUBLISHED
) -> Figure:
    """July-October freshwater volume by year, with published volumes.

    Only published volumes with an uncertainty are drawn; one that covers
    several years spans them as a horizontal bar.
    """
    with styled():
        fig = Figure(figsize=(9.6, 5.2))
        ax = fig.add_axes((0.08, 0.2, 0.84, 0.62))
        series = (
            ("whoi_km3", "WHOI (interpolated profiles)", SERIES[1]),
            ("topaz_jul_oct_km3", "TOPAZ (reanalysis)", SERIES[0]),
        )
        for column, label, color in series:
            s = yearly[column].dropna() / 1000.0
            ax.plot(s.index, s, color=color, lw=2, marker="o", ms=4.5, label=label)
            ax.annotate(
                label.split()[0], (s.index[-1], s.iloc[-1]), xytext=(9, 0),
                textcoords="offset points", va="center", color=INK,
            )  # fmt: skip
        handle = None
        for b in published:
            if b.kind != "volume" or b.uncertainty_km3 is None:
                continue
            middle = (b.first_year + b.last_year) / 2
            handle = ax.errorbar(
                middle, b.value_km3 / 1000.0, yerr=b.uncertainty_km3 / 1000.0,
                xerr=(b.last_year - b.first_year) / 2 or None,
                color=INK, marker="D", ms=6, mfc="white", mew=1.4, lw=1.2,
                capsize=3, ls="none", zorder=6, label="Published value",
            )  # fmt: skip
        ax.set_ylabel("Freshwater content (1000 km³)")
        ax.grid(axis="y", color=GRID, lw=0.7)
        ax.set_axisbelow(True)
        ax.set_xlim(yearly.index.min() - 0.7, yearly.index.max() + 0.7)
        ax.set_xticks(np.arange(2004, yearly.index.max() + 1, 4))
        fig.text(
            0.01, 0.94, "Freshwater content of the Beaufort Gyre Region",
            fontsize=12, weight="bold",
        )  # fmt: skip
        fig.text(
            0.01, 0.89,
            "July–October, relative to salinity 34.8; the axis does not start at zero",
            color=INK_SECONDARY,
        )  # fmt: skip
        handles, labels = ax.get_legend_handles_labels()
        unique = dict(zip(labels, handles, strict=True))
        if handle is not None:
            unique["Published value and uncertainty"] = unique.pop("Published value")
        fig.legend(
            list(unique.values()), list(unique), loc="lower left",
            bbox_to_anchor=(0.0, 0.03), ncols=3, frameon=False, fontsize=8,
        )  # fmt: skip
        add_source(fig, FWC_SOURCES)
    return fig


def export(fig: Figure, name: str, out: Path = REPORT_DIR) -> list[Path]:
    """Write one figure in every format of FORMATS."""
    out.mkdir(parents=True, exist_ok=True)
    paths = []
    with styled():
        for extension, options in FORMATS.items():
            path = out / f"{name}.{extension}"
            fig.savefig(path, **options)
            paths.append(path)
    return paths


def build_figures(raw: Path, processed: Path) -> dict[str, Figure]:
    """Every figure of the report, keyed by file name."""
    depth = load_bathymetry(raw / BATHYMETRY.filename())
    with xr.open_dataset(processed / "region_common.nc") as ds:
        region = ds["region_mask"].astype(bool).load()
    with xr.open_dataset(processed / "climatology_gridded.nc") as ds:
        climatology = ds.load()
    boot = pd.read_csv(processed / "association_bootstrap.csv")
    coverage = pd.read_csv(processed / "sss_coverage_monthly.csv", parse_dates=["time"])
    yearly = pd.read_csv(processed / "comparison_fwc_yearly.csv", index_col="year")
    figures = (
        region_figure(depth, region),
        salinity_figure(climatology, region, depth.isnull()),
        lag_figure(boot),
        sensitivity_figure(boot),
        coverage_figure(coverage),
        fwc_figure(yearly),
    )
    return dict(zip(FIGURES, figures, strict=True))


def main(
    raw: Path = DEFAULT_RAW_DIR,
    processed: Path = DEFAULT_PROCESSED_DIR,
    out: Path = REPORT_DIR,
) -> None:
    figures = build_figures(raw, processed)
    for name, fig in tqdm(figures.items(), desc="Figures", unit="figure"):
        export(fig, name, out)
    print(f"{len(figures)} figures written to {out} as {', '.join(FORMATS)}")


if __name__ == "__main__":
    main()
