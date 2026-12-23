"""Download subsets of Copernicus Marine datasets for the Beaufort Gyre.

Only the region, variables and period the analysis needs are requested.
Files are written to ``data/raw/`` (ignored by Git) under a name built from
the request, so the same request always maps to the same file and a file
that is already there is not downloaded again.

Credentials never appear in code or in this repository: ``copernicusmarine``
reads them from its own credentials file in the user's home directory
(created once with ``copernicusmarine login``) or from environment
variables.

Run ``uv run python -m arctic_proj.download sss`` to download the SSS subset.
"""

from __future__ import annotations

import argparse
import hashlib
from collections.abc import Callable
from dataclasses import dataclass
from datetime import date
from pathlib import Path
from typing import Any

DEFAULT_RAW_DIR = Path("data/raw")


@dataclass(frozen=True)
class BoundingBox:
    """A longitude/latitude rectangle in degrees (longitudes -180 to 180)."""

    min_lon: float
    max_lon: float
    min_lat: float
    max_lat: float

    def __post_init__(self) -> None:
        if not -180 <= self.min_lon < self.max_lon <= 180:
            raise ValueError(
                f"Invalid longitudes {self.min_lon}..{self.max_lon}: "
                "need -180 <= min < max <= 180 (no dateline crossing)"
            )
        if not -90 <= self.min_lat < self.max_lat <= 90:
            raise ValueError(
                f"Invalid latitudes {self.min_lat}..{self.max_lat}: "
                "need -90 <= min < max <= 90"
            )


BEAUFORT_BBOX = BoundingBox(min_lon=-170.0, max_lon=-130.0, min_lat=70.0, max_lat=81.0)
"""Rectangle around the Beaufort Gyre Region (70-81 N, 130-170 W, protocol
section 5). It only limits the download; the region mask itself is defined
in ``feature/beaufort-domain``."""


@dataclass(frozen=True)
class SubsetRequest:
    """Everything that defines one subset download."""

    dataset_id: str
    version: str
    variables: tuple[str, ...]
    bbox: BoundingBox
    start: date
    end: date
    part: str = "default"

    def __post_init__(self) -> None:
        if not self.variables:
            raise ValueError("A subset request needs at least one variable")
        if self.start > self.end:
            raise ValueError(f"Start {self.start} is after end {self.end}")

    def filename(self) -> str:
        """File name derived from the request.

        The readable part names the dataset, version and period; the hash
        covers every field, so requests that differ in variables, region or
        part never share a file.
        """
        key = "|".join(
            [
                self.dataset_id,
                self.version,
                self.part,
                ",".join(self.variables),
                repr(
                    (
                        self.bbox.min_lon,
                        self.bbox.max_lon,
                        self.bbox.min_lat,
                        self.bbox.max_lat,
                    )
                ),
                self.start.isoformat(),
                self.end.isoformat(),
            ]
        )
        digest = hashlib.sha256(key.encode("utf-8")).hexdigest()[:8]
        return (
            f"{self.dataset_id}_{self.version}_"
            f"{self.start.isoformat()}_{self.end.isoformat()}_{digest}.nc"
        )


SSS_MONTHLY = SubsetRequest(
    dataset_id="cmems_obs-mob_glo_phy-sss_my_multi_P1M-m",
    version="202611",
    variables=("sos", "sos_error", "sea_ice_fraction"),
    bbox=BEAUFORT_BBOX,
    start=date(1993, 1, 1),
    end=date(2025, 5, 1),
)
"""Monthly multi-year SSS, with its uncertainty and the product's own ice
field, over the whole period listed in docs/data-provenance.md."""


def subset_arguments(request: SubsetRequest, output_file: Path) -> dict[str, Any]:
    """Keyword arguments for ``copernicusmarine.subset`` for one request."""
    return {
        "dataset_id": request.dataset_id,
        "dataset_version": request.version,
        "dataset_part": request.part,
        "variables": list(request.variables),
        "minimum_longitude": request.bbox.min_lon,
        "maximum_longitude": request.bbox.max_lon,
        "minimum_latitude": request.bbox.min_lat,
        "maximum_latitude": request.bbox.max_lat,
        "start_datetime": request.start.isoformat(),
        "end_datetime": request.end.isoformat(),
        "output_directory": output_file.parent,
        "output_filename": output_file.name,
        "file_format": "netcdf",
        # Only the temporary file is ever overwritten (see download_subset).
        "overwrite": True,
    }


def download_subset(
    request: SubsetRequest,
    output_dir: Path = DEFAULT_RAW_DIR,
    subset: Callable[..., Any] | None = None,
) -> Path:
    """Download a subset unless its file already exists; return its path.

    The data is first written to a temporary ``.partial.nc`` file and only
    renamed to the final name once the download has finished, so an
    interrupted download never looks like a complete file.

    ``subset`` replaces ``copernicusmarine.subset`` in tests.
    """
    target = output_dir / request.filename()
    if target.exists():
        return target

    if subset is None:
        import copernicusmarine

        subset = copernicusmarine.subset

    partial = target.with_name(target.stem + ".partial.nc")
    output_dir.mkdir(parents=True, exist_ok=True)
    subset(**subset_arguments(request, partial))
    partial.replace(target)
    return target


REQUESTS = {"sss": SSS_MONTHLY}


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("source", choices=sorted(REQUESTS))
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_RAW_DIR)
    args = parser.parse_args(argv)

    path = download_subset(REQUESTS[args.source], args.output_dir)
    print(path)


if __name__ == "__main__":
    main()
