"""Published results: unchanged, complete and reproducible without raw data."""

import shutil
import zipfile
from pathlib import Path

import pandas as pd
import pytest

from arctic_proj import __version__
from arctic_proj.release import SUMS, TABLES, content, package, verify
from arctic_proj.stats.sic_sensitivity import association_results

ROOT = Path(__file__).parents[1]
DOCS = ROOT / "docs"
RESULTS = DOCS / "results"
PROCESSED = ROOT / "data" / "processed"


@pytest.fixture
def docs(tmp_path) -> Path:
    for folder in ("results", "figures"):
        shutil.copytree(DOCS / folder, tmp_path / "docs" / folder)
    return tmp_path / "docs"


def test_published_files_match_their_checksums() -> None:
    assert {p.stem for p in RESULTS.glob("*.csv")} == set(TABLES)
    assert verify(DOCS) == len((RESULTS / SUMS).read_text().splitlines())


def test_line_ends_do_not_matter_but_values_do(docs) -> None:
    table = docs / "results" / "sampling_slopes.csv"
    table.write_bytes(content(table).replace(b"\n", b"\r\n"))
    verify(docs)
    table.write_bytes(content(table).replace(b"0.", b"1.", 1))
    with pytest.raises(ValueError, match="sampling_slopes"):
        verify(docs)


def test_a_missing_or_added_file_is_refused(docs) -> None:
    (docs / "results" / "extra.csv").write_text("a\n")
    (docs / "figures" / "map_region.png").unlink()
    with pytest.raises(ValueError, match="map_region.png, results/extra.csv"):
        verify(docs)


def test_association_results_follow_from_the_published_anomalies() -> None:
    anomalies = pd.read_csv(RESULTS / "anomalies_monthly.csv", parse_dates=["time"])
    published = pd.read_csv(RESULTS / "association_bootstrap.csv")
    computed = association_results(anomalies)
    pd.testing.assert_frame_equal(
        computed[published.columns], published, rtol=1e-6, atol=1e-9, check_dtype=False
    )


def test_package_is_complete_and_repeatable(tmp_path) -> None:
    first = package(ROOT, tmp_path / "a")
    second = package(ROOT, tmp_path / "b")
    assert first.read_bytes() == second.read_bytes()
    folder = f"arctic-proj-results-{__version__}"
    with zipfile.ZipFile(first) as archive:
        names = set(archive.namelist())
    assert first.name == f"{folder}.zip"
    for name in ("LICENSE", "uv.lock", "docs/report.md", f"docs/results/{SUMS}"):
        assert f"{folder}/{name}" in names


@pytest.mark.skipif(not PROCESSED.exists(), reason="results not computed")
def test_published_tables_are_the_latest_ones() -> None:
    old = [n for n in TABLES if content(PROCESSED / f"{n}.csv")
           != content(RESULTS / f"{n}.csv")]  # fmt: skip
    assert old == []
