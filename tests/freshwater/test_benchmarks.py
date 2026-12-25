"""Published benchmarks and the WHOI import, tested offline."""

import hashlib

import numpy as np
import pytest
import xarray as xr

from arctic_proj.freshwater.benchmarks import (
    BENCHMARK_MONTHS,
    PUBLISHED,
    WHOI_FILENAME,
    Benchmark,
    download_whoi,
    whoi_series,
)


def whoi_file(years=(2003, 2004), scale=1.0) -> xr.Dataset:
    """Four cells of 50 x 50 km holding 10 m and 20 m of freshwater."""
    metres = np.array([[10.0] * 4, [20.0] * 4])
    return xr.Dataset(
        {
            "fwc": (("year", "grid_point"), metres),
            # 4 cells x 2500 km2 x 10 m = 100 km3, stated in 1000 km3.
            "fwc_total": ("year", scale * np.array([0.1, 0.2])),
        },
        coords={"year": list(years)},
    )


def test_published_values_match_the_protocol() -> None:
    values = {b.name: (b.value_km3, b.uncertainty_km3) for b in PUBLISHED}
    assert values["fwc_2016"] == (22_900, 1_700)
    assert values["change_2003_2016"] == (5_000, None)
    assert values["fwc_recent"] == (20_100, 3_000)
    assert BENCHMARK_MONTHS == (7, 8, 9, 10)


def test_every_benchmark_has_a_source_and_a_unique_name() -> None:
    assert all(b.source.startswith("https://doi.org/") for b in PUBLISHED)
    assert len({b.name for b in PUBLISHED}) == len(PUBLISHED)


@pytest.mark.parametrize(
    "kind, years", [("salinity", (2003, 2016)), ("volume", (2016, 2003))]
)
def test_invalid_benchmarks_are_refused(kind, years) -> None:
    with pytest.raises(ValueError):
        Benchmark("x", kind, *years, 1.0, None, "source")


def test_series_is_converted_to_km3() -> None:
    series = whoi_series(whoi_file())
    assert series["fwc_km3"].tolist() == pytest.approx([100.0, 200.0])
    assert series["area_km2"].tolist() == [10_000.0, 10_000.0]


def test_totals_in_other_units_are_refused() -> None:
    with pytest.raises(ValueError, match="do not match"):
        whoi_series(whoi_file(scale=1000.0))


def test_missing_years_are_refused() -> None:
    with pytest.raises(ValueError, match="consecutive"):
        whoi_series(whoi_file(years=(2003, 2005)))


def test_download_is_checked_and_not_repeated(tmp_path) -> None:
    calls = []

    def fake(url: str) -> bytes:
        calls.append(url)
        return b"data"

    digest = hashlib.sha256(b"data").hexdigest()
    path = download_whoi(tmp_path, fake, digest)
    assert path.read_bytes() == b"data"
    download_whoi(tmp_path, fake, digest)
    assert len(calls) == 1


def test_changed_file_is_refused_and_not_saved(tmp_path) -> None:
    with pytest.raises(ValueError, match="differs"):
        download_whoi(tmp_path, lambda url: b"new version", "0" * 64)
    assert not (tmp_path / WHOI_FILENAME).exists()
