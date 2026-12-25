"""Download subsets of Copernicus Marine datasets for the Beaufort Gyre.

Only the region, variables and period the analysis needs are requested.
Files are written to ``data/raw/`` (ignored by Git) under a name built from
the request, so the same request always maps to the same file and a file
that is already there is not downloaded again.

Credentials never appear in code or in this repository: ``copernicusmarine``
reads them from its own credentials file in the user's home directory
(created once with ``copernicusmarine login``) or from environment
variables.

Run ``uv run python -m arctic_proj.data.download sss sea-ice bathymetry`` to
download the SSS subset, the main sea ice record and the bathymetry
(``sea-ice-amsr`` adds the AMSR record used as a sensitivity check, and
``topaz`` the 3D salinity of the optional freshwater content extension).
"""

from __future__ import annotations

import argparse
import hashlib
from collections.abc import Callable, Iterable
from dataclasses import dataclass
from datetime import date
from pathlib import Path
from typing import Any

from tqdm.auto import tqdm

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
    """Everything that defines one subset download.

    ``start`` and ``end`` are inclusive whole days: daily products stamped
    at 12:00 keep their last day. Both are left out (None) for static
    datasets, such as bathymetry, which have no time axis.
    """

    dataset_id: str
    version: str
    variables: tuple[str, ...]
    bbox: BoundingBox
    start: date | None = None
    end: date | None = None
    part: str = "default"

    def __post_init__(self) -> None:
        if not self.variables:
            raise ValueError("A subset request needs at least one variable")
        if (self.start is None) != (self.end is None):
            raise ValueError("Give both start and end, or neither (static data)")
        if self.start is not None and self.start > self.end:
            raise ValueError(f"Start {self.start} is after end {self.end}")

    @property
    def is_static(self) -> bool:
        return self.start is None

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
                *self._period(),
            ]
        )
        digest = hashlib.sha256(key.encode("utf-8")).hexdigest()[:8]
        period = "_".join(dict.fromkeys(self._period()))
        return f"{self.dataset_id}_{self.version}_{period}_{digest}.nc"

    def _period(self) -> tuple[str, str]:
        if self.is_static:
            return ("static", "static")
        return (self.start.isoformat(), self.end.isoformat())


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

SEA_ICE_VARIABLES = ("ice_conc", "total_standard_uncertainty", "status_flag")

SEA_ICE_END = date(2025, 5, 31)
"""Last day of the last month of the multi-year SSS series."""


def _sea_ice(dataset_id: str, version: str, start: date, end: date) -> SubsetRequest:
    return SubsetRequest(
        dataset_id=dataset_id,
        version=version,
        variables=SEA_ICE_VARIABLES,
        bbox=BEAUFORT_BBOX,
        start=start,
        end=end,
    )


SEA_ICE_MAIN = (
    _sea_ice(
        "OSISAF-GLO-SEAICE_CONC_TIMESERIES-NH-LA-OBS",
        "202003",
        date(1993, 1, 1),
        date(2020, 12, 31),
    ),
    _sea_ice(
        "OSISAF-GLO-SEAICE_CONC_CONT_TIMESERIES-NH-LA-OBS",
        "202003",
        date(2021, 1, 1),
        SEA_ICE_END,
    ),
)
"""Main SIC record (SMMR/SSM/I/SSMIS): climate data record, then its interim
continuation, over the multi-year SSS period."""

SEA_ICE_AMSR = (
    _sea_ice(
        "osisaf_obs-si_glo_phy_sic-north_my_amsr_cdr_P1D-m",
        "202603",
        date(2002, 6, 1),
        date(2020, 12, 31),
    ),
    _sea_ice(
        "osisaf_obs-si_glo_phy_sic-north_my_amsr_icdr_P1D-m",
        "202603",
        date(2021, 1, 1),
        SEA_ICE_END,
    ),
)
"""AMSR SIC record, used only as a sensitivity check."""

BATHYMETRY = SubsetRequest(
    dataset_id="cmems_mod_glo_phy_my_0.083deg_static",
    version="202311",
    part="bathy",
    variables=("deptho",),
    bbox=BEAUFORT_BBOX,
)
"""Sea floor depth (m, positive down) of the GLORYS12 reanalysis, used for
the 300 m mask of the Beaufort Gyre Region."""

TOPAZ_SALINITY = SubsetRequest(
    dataset_id="cmems_mod_arc_phy_my_topaz4_P1M",
    version="202506",
    variables=("so", "model_depth"),
    bbox=BEAUFORT_BBOX,
    start=date(2003, 1, 1),
    end=date(2024, 12, 31),
)
"""Monthly TOPAZ salinity on all depth levels, with the model's sea floor
depth, over the freshwater content period of the protocol (2003-2024)."""


def subset_arguments(request: SubsetRequest, output_file: Path) -> dict[str, Any]:
    """Keyword arguments for ``copernicusmarine.subset`` for one request."""
    arguments = {
        "dataset_id": request.dataset_id,
        "dataset_version": request.version,
        "dataset_part": request.part,
        "variables": list(request.variables),
        "minimum_longitude": request.bbox.min_lon,
        "maximum_longitude": request.bbox.max_lon,
        "minimum_latitude": request.bbox.min_lat,
        "maximum_latitude": request.bbox.max_lat,
        "output_directory": output_file.parent,
        "output_filename": output_file.name,
        "file_format": "netcdf",
        # Lossless; land and open-ocean cells compress well.
        "netcdf_compression_level": 1,
        # Only the temporary file is ever overwritten (see download_subset).
        "overwrite": True,
    }
    if not request.is_static:
        arguments["start_datetime"] = f"{request.start.isoformat()}T00:00:00"
        arguments["end_datetime"] = f"{request.end.isoformat()}T23:59:59"
    return arguments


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


def download_all(
    requests: Iterable[SubsetRequest],
    output_dir: Path = DEFAULT_RAW_DIR,
    subset: Callable[..., Any] | None = None,
    progress: bool = True,
) -> list[Path]:
    """Download several subsets in order, with a progress bar over files.

    Each dataset is requested as one file over its whole period: the data
    is stored in chunks spanning several years, so splitting a request by
    year would transfer the same chunks many times.
    """
    requests = list(requests)
    return [
        download_subset(request, output_dir, subset)
        for request in tqdm(
            requests, desc="Datasets", unit="file", disable=not progress
        )
    ]


REQUESTS = {
    "sss": (SSS_MONTHLY,),
    "sea-ice": SEA_ICE_MAIN,
    "sea-ice-amsr": SEA_ICE_AMSR,
    "bathymetry": (BATHYMETRY,),
    "topaz": (TOPAZ_SALINITY,),
}


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("sources", nargs="+", choices=sorted(REQUESTS))
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_RAW_DIR)
    args = parser.parse_args(argv)

    requests = [r for source in args.sources for r in REQUESTS[source]]
    for path in download_all(requests, args.output_dir):
        print(path)


if __name__ == "__main__":
    main()
