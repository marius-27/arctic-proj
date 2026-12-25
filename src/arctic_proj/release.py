"""Publish the result tables and package them with the report and figures.

Two steps, because the source data are not in the repository:

- ``publish`` (needs ``data/processed/``) copies the result tables to
  ``docs/results/`` and records the SHA-256 of every table and figure;
- ``package`` (needs only the repository, runs in CI) checks those sums and
  writes ``dist/arctic-proj-results-<version>.zip``.

Only aggregated results are published. The yearly WHOI values are left out:
they belong to another project, and ``freshwater.benchmarks`` downloads them
from their source.

Run ``uv run python -m arctic_proj.release publish`` after
``arctic_proj.plots.figures``, then ``uv run python -m arctic_proj.release
package``.
"""

from __future__ import annotations

import argparse
import hashlib
import zipfile
from pathlib import Path

from arctic_proj import __version__
from arctic_proj.data.grid import DEFAULT_PROCESSED_DIR

TABLES = (
    "anomalies_monthly",
    "association_bootstrap",
    "association_correlations",
    "association_periods",
    "association_regressions",
    "climatology_regional",
    "comparison_fwc_agreement",
    "comparison_fwc_published",
    "comparison_fwc_trends",
    "fwc_regional_monthly",
    "sampling_series",
    "sampling_slopes",
    "sic_sensitivity_association",
    "sic_sensitivity_records",
    "sss_continuity",
    "sss_coverage_monthly",
)
DOCS = Path("docs")
SUMS = "SHA256SUMS"
TEXT = {".csv", ".lock", ".md", ".toml", ""}
EXTRA = ("LICENSE", "README.md", "pyproject.toml", "uv.lock")
ZIP_DATE = (1980, 1, 1, 0, 0, 0)
"""Fixed, so that the same files always give the same archive."""


def content(path: Path) -> bytes:
    """File content, text with LF line ends on every system."""
    data = path.read_bytes()
    return data.replace(b"\r\n", b"\n") if path.suffix in TEXT else data


def checksums(docs: Path = DOCS) -> dict[str, str]:
    """SHA-256 of every published table and figure, by path inside ``docs``."""
    files = [
        *(docs / "results").glob("*.csv"),
        *(docs / "figures").glob("*.png"),
        *(docs / "figures").glob("*.pdf"),
    ]
    return {
        p.relative_to(docs).as_posix(): hashlib.sha256(content(p)).hexdigest()
        for p in sorted(files)
    }


def publish(processed: Path = DEFAULT_PROCESSED_DIR, docs: Path = DOCS) -> None:
    """Copy the result tables to ``docs/results`` and record all sums."""
    out = docs / "results"
    out.mkdir(parents=True, exist_ok=True)
    for name in TABLES:
        (out / f"{name}.csv").write_bytes(content(processed / f"{name}.csv"))
    lines = [f"{digest}  {name}\n" for name, digest in checksums(docs).items()]
    (out / SUMS).write_bytes("".join(lines).encode())


def verify(docs: Path = DOCS) -> int:
    """Number of files checked; raises when one is missing, new or changed."""
    text = content(docs / "results" / SUMS).decode()
    recorded = {n: d for d, n in (line.split("  ") for line in text.splitlines())}
    found = checksums(docs)
    wrong = sorted(
        name
        for name in recorded.keys() | found.keys()
        if recorded.get(name) != found.get(name)
    )
    if wrong:
        raise ValueError(f"Files do not match {SUMS}: {', '.join(wrong)}")
    return len(found)


def package(root: Path = Path("."), out: Path = Path("dist")) -> Path:
    """Zip the documents, figures, tables and environment files."""
    verify(root / "docs")
    files = [root / name for name in EXTRA]
    files += [p for p in (root / "docs").rglob("*") if p.is_file()]
    out.mkdir(parents=True, exist_ok=True)
    name = f"arctic-proj-results-{__version__}"
    path = out / f"{name}.zip"
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as archive:
        for file in sorted(files, key=lambda p: p.relative_to(root).as_posix()):
            info = zipfile.ZipInfo(
                f"{name}/{file.relative_to(root).as_posix()}", ZIP_DATE
            )
            info.compress_type = zipfile.ZIP_DEFLATED
            info.create_system = 3
            info.external_attr = 0o644 << 16
            archive.writestr(info, content(file))
    return path


def main() -> None:
    parser = argparse.ArgumentParser(description="Publish or package the results.")
    parser.add_argument("step", choices=("publish", "package"))
    if parser.parse_args().step == "publish":
        publish()
        print(f"{verify()} tables and figures recorded in {DOCS / 'results' / SUMS}")
    else:
        path = package()
        print(f"{path}: {path.stat().st_size / 1e6:.1f} MB")


if __name__ == "__main__":
    main()
