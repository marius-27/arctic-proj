"""Export of the report figures and the freshwater comparison chart."""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from matplotlib.colors import to_hex
from matplotlib.figure import Figure

from arctic_proj.plots.figures import FIGURES, FORMATS, export, fwc_figure
from arctic_proj.plots.style import SERIES

CAPTIONS = Path(__file__).parents[2] / "docs" / "figures" / "README.md"


@pytest.fixture
def yearly() -> pd.DataFrame:
    years = pd.RangeIndex(2003, 2025, name="year")
    topaz = np.linspace(16_000.0, 20_000.0, len(years))
    whoi = topaz + 1_500.0
    whoi[-1] = np.nan  # the WHOI file ends in 2023
    return pd.DataFrame({"topaz_jul_oct_km3": topaz, "whoi_km3": whoi}, index=years)


def test_every_figure_has_a_caption_and_every_caption_a_figure() -> None:
    lines = CAPTIONS.read_text(encoding="utf-8").splitlines()
    captions = [line.removeprefix("## ") for line in lines if line.startswith("## ")]
    assert captions == list(FIGURES)


def test_export_writes_every_format_and_is_reproducible(tmp_path) -> None:
    def files(folder: str) -> list[bytes]:
        fig = Figure(figsize=(2, 1))
        fig.add_subplot().plot([0, 1], [0, 1])
        paths = export(fig, "chart", tmp_path / folder)
        assert [p.suffix for p in paths] == [f".{f}" for f in FORMATS]
        return [p.read_bytes() for p in paths]

    first, second = files("a"), files("b")
    assert first == second
    assert first[0].startswith(b"\x89PNG")
    assert first[1].startswith(b"%PDF")
    assert b"CreationDate" not in first[1]


def test_freshwater_series_are_drawn_in_thousand_km3(yearly) -> None:
    ax = fwc_figure(yearly).get_axes()[0]
    lines = {to_hex(li.get_color()): li for li in ax.lines if li.get_marker() == "o"}
    topaz, whoi = lines[SERIES[0]], lines[SERIES[1]]
    assert topaz.get_ydata()[0] == pytest.approx(16.0)
    assert whoi.get_xdata()[-1] == 2023
    assert "1000 km³" in ax.get_ylabel()


def test_only_published_volumes_with_uncertainty_are_drawn(yearly) -> None:
    ax = fwc_figure(yearly).get_axes()[0]
    points = [li for li in ax.lines if li.get_marker() == "D"]
    drawn = [(p.get_xdata()[0], p.get_ydata()[0]) for p in points]
    assert drawn == [(2016, 22.9), (2022, 20.1)]
