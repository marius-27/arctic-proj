"""The report: working links, runnable commands and numbers from the tables."""

import importlib.util
import re
from pathlib import Path

import pandas as pd
import pytest

DOCS = Path(__file__).parents[1] / "docs"
REPORT = (DOCS / "report.md").read_text(encoding="utf-8")
PERIODS = Path("data/processed/association_periods.csv")


def test_local_links_point_to_existing_files() -> None:
    links = re.findall(r"\]\((?!https?:)([^)#]+)", REPORT)
    assert links
    assert [link for link in links if not (DOCS / link).exists()] == []


def test_modules_named_in_the_report_exist() -> None:
    steps = REPORT.split("## 6.")[1].split("## References")[0]
    names = re.findall(r"`([a-z_]+)`", steps)
    assert len(names) == 16
    missing = [n for n in names if not importlib.util.find_spec(f"arctic_proj.{n}")]
    assert missing == []


@pytest.mark.skipif(not PERIODS.exists(), reason="results not computed")
def test_headline_correlations_match_the_results() -> None:
    table = pd.read_csv(PERIODS)
    rows = table[
        table["main_config"]
        & (table["window"] == "sep_lag0")
        & (table["statistic"] == "pearson")
    ].set_index("period")
    labels = {
        "core": "**Core period, 2010–2024**",
        "all": "All years, 1993–2024",
        "before_core": "Before the core period, 1993–2009",
    }
    for period, label in labels.items():
        row = rows.loc[period]
        r = f"{row['estimate']:.2f}".replace("-", "−")
        assert f"| {label} | {row['n']} | {r} |" in REPORT
    assert not table.loc[table["period"] == "core", "robust"].any()
