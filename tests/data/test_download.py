"""Subset requests and the download step, tested offline.

``copernicusmarine.subset`` is replaced by a fake that records its arguments
and writes a small file, so no network access or credentials are needed.
"""

import dataclasses
from datetime import date
from pathlib import Path

import pytest

from arctic_proj.data.catalog import SEA_ICE_DATASETS, SIC_VARIABLES
from arctic_proj.data.download import (
    BATHYMETRY,
    BEAUFORT_BBOX,
    SEA_ICE_AMSR,
    SEA_ICE_END,
    SEA_ICE_MAIN,
    SSS_MONTHLY,
    BoundingBox,
    SubsetRequest,
    download_all,
    download_subset,
    subset_arguments,
)


def request(**changes) -> SubsetRequest:
    base = SubsetRequest(
        dataset_id="dataset_x",
        version="202611",
        variables=("sos",),
        bbox=BEAUFORT_BBOX,
        start=date(2010, 1, 1),
        end=date(2010, 12, 1),
    )
    return dataclasses.replace(base, **changes)


class FakeSubset:
    """Stands in for copernicusmarine.subset: records calls, writes a file."""

    def __init__(self) -> None:
        self.calls: list[dict] = []

    def __call__(self, **kwargs) -> None:
        self.calls.append(kwargs)
        Path(kwargs["output_directory"], kwargs["output_filename"]).write_bytes(b"x")


def test_beaufort_box_matches_protocol() -> None:
    assert BEAUFORT_BBOX == BoundingBox(-170.0, -130.0, 70.0, 81.0)


def test_sss_request_matches_provenance_manifest() -> None:
    assert SSS_MONTHLY.dataset_id == "cmems_obs-mob_glo_phy-sss_my_multi_P1M-m"
    assert SSS_MONTHLY.version == "202611"
    assert SSS_MONTHLY.variables == ("sos", "sos_error", "sea_ice_fraction")
    assert (SSS_MONTHLY.start, SSS_MONTHLY.end) == (date(1993, 1, 1), date(2025, 5, 1))


@pytest.mark.parametrize(
    "bbox",
    [
        (-130.0, -170.0, 70.0, 81.0),  # longitudes reversed
        (170.0, 190.0, 70.0, 81.0),  # beyond 180
        (-170.0, -130.0, 81.0, 70.0),  # latitudes reversed
        (-170.0, -130.0, 70.0, 91.0),  # beyond the pole
    ],
)
def test_invalid_bounding_box_is_rejected(bbox) -> None:
    with pytest.raises(ValueError):
        BoundingBox(*bbox)


def test_request_needs_variables_and_ordered_dates() -> None:
    with pytest.raises(ValueError, match="variable"):
        request(variables=())
    with pytest.raises(ValueError, match="after"):
        request(start=date(2011, 1, 1), end=date(2010, 1, 1))


def test_filename_is_readable_and_stable() -> None:
    name = request().filename()

    assert name.startswith("dataset_x_202611_2010-01-01_2010-12-01_")
    assert name.endswith(".nc")
    assert name == request().filename()


@pytest.mark.parametrize(
    "changes",
    [
        {"variables": ("sos", "sos_error")},
        {"bbox": BoundingBox(-160.0, -140.0, 72.0, 78.0)},
        {"part": "originalGrid"},
        {"version": "202507"},
    ],
)
def test_filename_changes_with_any_field(changes) -> None:
    assert request(**changes).filename() != request().filename()


def test_subset_arguments() -> None:
    args = subset_arguments(request(), Path("out/file.nc"))

    assert args == {
        "dataset_id": "dataset_x",
        "dataset_version": "202611",
        "dataset_part": "default",
        "variables": ["sos"],
        "minimum_longitude": -170.0,
        "maximum_longitude": -130.0,
        "minimum_latitude": 70.0,
        "maximum_latitude": 81.0,
        "start_datetime": "2010-01-01T00:00:00",
        "end_datetime": "2010-12-01T23:59:59",
        "output_directory": Path("out"),
        "output_filename": "file.nc",
        "file_format": "netcdf",
        "netcdf_compression_level": 1,
        "overwrite": True,
    }


def test_download_writes_partial_file_then_renames(tmp_path) -> None:
    fake = FakeSubset()

    path = download_subset(request(), tmp_path / "raw", subset=fake)

    [call] = fake.calls
    assert call["output_filename"].endswith(".partial.nc")
    assert path == tmp_path / "raw" / request().filename()
    assert [p.name for p in (tmp_path / "raw").iterdir()] == [path.name]


# --- Sea ice ----------------------------------------------------------------


def test_sea_ice_requests_use_registered_datasets_and_variables() -> None:
    families = {d.dataset_id: d.family for d in SEA_ICE_DATASETS}
    needed = tuple(v.short_name for v in SIC_VARIABLES)

    for r in SEA_ICE_MAIN:
        assert families[r.dataset_id] == "smmr-ssmi-ssmis"
    for r in SEA_ICE_AMSR:
        assert families[r.dataset_id] == "amsr"
    for r in SEA_ICE_MAIN + SEA_ICE_AMSR:
        assert r.variables == needed
        assert r.bbox == BEAUFORT_BBOX


@pytest.mark.parametrize("record", [SEA_ICE_MAIN, SEA_ICE_AMSR])
def test_sea_ice_record_is_contiguous(record) -> None:
    cdr, icdr = record

    assert (icdr.start - cdr.end).days == 1
    assert icdr.end == SEA_ICE_END


def test_main_sea_ice_covers_multi_year_sss_period() -> None:
    cdr, icdr = SEA_ICE_MAIN

    assert cdr.start == SSS_MONTHLY.start
    assert (icdr.end.year, icdr.end.month) == (
        SSS_MONTHLY.end.year,
        SSS_MONTHLY.end.month,
    )


def test_download_all_returns_paths_in_order(tmp_path) -> None:
    fake = FakeSubset()
    requests = [request(), request(variables=("sos", "sos_error"))]

    paths = download_all(requests, tmp_path, subset=fake, progress=False)

    assert paths == [tmp_path / r.filename() for r in requests]
    assert len(fake.calls) == 2


# --- Static datasets (bathymetry) -------------------------------------------


def test_static_request_sends_no_time_bounds() -> None:
    args = subset_arguments(BATHYMETRY, Path("out/bathy.nc"))

    assert "start_datetime" not in args
    assert "end_datetime" not in args
    assert args["dataset_part"] == "bathy"
    assert args["variables"] == ["deptho"]


def test_static_request_filename() -> None:
    name = BATHYMETRY.filename()

    assert name.startswith("cmems_mod_glo_phy_my_0.083deg_static_202311_static_")
    assert name.endswith(".nc")


def test_start_and_end_go_together() -> None:
    with pytest.raises(ValueError, match="both start and end"):
        request(end=None)
    with pytest.raises(ValueError, match="both start and end"):
        request(start=None)


def test_existing_file_names_did_not_change() -> None:
    # Files already downloaded must keep being found in the cache.
    assert SSS_MONTHLY.filename() == (
        "cmems_obs-mob_glo_phy-sss_my_multi_P1M-m_202611_"
        "1993-01-01_2025-05-01_22179d22.nc"
    )
    assert SEA_ICE_MAIN[0].filename() == (
        "OSISAF-GLO-SEAICE_CONC_TIMESERIES-NH-LA-OBS_202003_"
        "1993-01-01_2020-12-31_1245a4f5.nc"
    )
