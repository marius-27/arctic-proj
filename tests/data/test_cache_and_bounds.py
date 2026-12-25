"""Caching of downloads and the time bounds sent to Copernicus Marine.

Offline: ``copernicusmarine.subset`` is replaced by fakes.
"""

import dataclasses
from datetime import date, datetime
from pathlib import Path

import pytest

from arctic_proj.data.download import (
    BEAUFORT_BBOX,
    SEA_ICE_AMSR,
    SEA_ICE_MAIN,
    SSS_MONTHLY,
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
        end=date(2010, 12, 31),
    )
    return dataclasses.replace(base, **changes)


class FakeSubset:
    """Records calls and writes the requested file."""

    def __init__(self, content: bytes = b"new") -> None:
        self.calls: list[dict] = []
        self.content = content

    def __call__(self, **kwargs) -> None:
        self.calls.append(kwargs)
        target = Path(kwargs["output_directory"], kwargs["output_filename"])
        target.write_bytes(self.content)


class FailingSubset:
    """Writes part of a file, then fails, like an interrupted download."""

    def __call__(self, **kwargs) -> None:
        target = Path(kwargs["output_directory"], kwargs["output_filename"])
        target.write_bytes(b"half")
        raise ConnectionError("download interrupted")


# --- Caching ----------------------------------------------------------------


def test_existing_file_is_not_downloaded_again(tmp_path) -> None:
    cached = tmp_path / request().filename()
    cached.write_bytes(b"old")
    fake = FakeSubset()

    path = download_subset(request(), tmp_path, subset=fake)

    assert path == cached
    assert fake.calls == []
    assert cached.read_bytes() == b"old"


def test_second_call_uses_the_cache(tmp_path) -> None:
    fake = FakeSubset()

    first = download_subset(request(), tmp_path, subset=fake)
    second = download_subset(request(), tmp_path, subset=fake)

    assert first == second
    assert len(fake.calls) == 1


def test_different_request_is_not_served_from_cache(tmp_path) -> None:
    fake = FakeSubset()

    download_subset(request(), tmp_path, subset=fake)
    download_subset(request(end=date(2011, 12, 31)), tmp_path, subset=fake)

    assert len(fake.calls) == 2


def test_interrupted_download_leaves_no_final_file(tmp_path) -> None:
    with pytest.raises(ConnectionError):
        download_subset(request(), tmp_path, subset=FailingSubset())

    assert not (tmp_path / request().filename()).exists()


def test_download_is_retried_after_interruption(tmp_path) -> None:
    with pytest.raises(ConnectionError):
        download_subset(request(), tmp_path, subset=FailingSubset())

    path = download_subset(request(), tmp_path, subset=FakeSubset(b"complete"))

    assert path.read_bytes() == b"complete"
    assert [p.name for p in tmp_path.iterdir()] == [path.name]


def test_download_all_only_fetches_missing_files(tmp_path) -> None:
    cached, missing = request(), request(variables=("sos", "sos_error"))
    (tmp_path / cached.filename()).write_bytes(b"old")
    fake = FakeSubset()

    download_all([cached, missing], tmp_path, subset=fake, progress=False)

    [call] = fake.calls
    assert call["variables"] == ["sos", "sos_error"]


# --- Time bounds ------------------------------------------------------------


def sent_bounds(req: SubsetRequest) -> tuple[datetime, datetime]:
    args = subset_arguments(req, Path("out.nc"))
    return (
        datetime.fromisoformat(args["start_datetime"]),
        datetime.fromisoformat(args["end_datetime"]),
    )


@pytest.mark.parametrize("hour", [0, 12, 23])
def test_daily_steps_on_first_and_last_day_are_included(hour) -> None:
    start, end = sent_bounds(request())

    assert start <= datetime(2010, 1, 1, hour) <= end
    assert start <= datetime(2010, 12, 31, hour) <= end


def test_neighbouring_days_are_excluded() -> None:
    start, end = sent_bounds(request())

    assert datetime(2009, 12, 31, 12) < start
    assert datetime(2011, 1, 1, 0) > end


def test_single_day_request_is_valid() -> None:
    start, end = sent_bounds(request(start=date(2010, 6, 1), end=date(2010, 6, 1)))

    assert start < datetime(2010, 6, 1, 12) < end


def test_monthly_sss_keeps_last_month_only() -> None:
    start, end = sent_bounds(SSS_MONTHLY)

    assert start <= datetime(1993, 1, 1) and datetime(2025, 5, 1) <= end
    assert end < datetime(2025, 6, 1)


# Time coverage recorded in docs/data-provenance.md (catalogue, 2026-12-24).
CATALOGUE_COVERAGE = {
    "cmems_obs-mob_glo_phy-sss_my_multi_P1M-m": (date(1993, 1, 1), date(2025, 5, 1)),
    "OSISAF-GLO-SEAICE_CONC_TIMESERIES-NH-LA-OBS": (
        date(1978, 10, 25),
        date(2020, 12, 31),
    ),
    "OSISAF-GLO-SEAICE_CONC_CONT_TIMESERIES-NH-LA-OBS": (
        date(2021, 1, 1),
        date(2025, 9, 29),
    ),
    "osisaf_obs-si_glo_phy_sic-north_my_amsr_cdr_P1D-m": (
        date(2002, 6, 1),
        date(2020, 12, 31),
    ),
    "osisaf_obs-si_glo_phy_sic-north_my_amsr_icdr_P1D-m": (
        date(2021, 1, 1),
        date(2026, 12, 7),
    ),
}


@pytest.mark.parametrize(
    "req",
    [SSS_MONTHLY, *SEA_ICE_MAIN, *SEA_ICE_AMSR],
    ids=lambda r: r.dataset_id,
)
def test_requests_stay_inside_catalogue_coverage(req) -> None:
    first, last = CATALOGUE_COVERAGE[req.dataset_id]

    assert first <= req.start <= req.end <= last
