"""Published freshwater content (FWC) values for the Beaufort Gyre Region.

Two kinds of benchmark, both relative to S = 34.8 and both from hydrographic
profiles taken between July and October:

- PUBLISHED: single values quoted from papers, with their stated
  uncertainty, each with its source;
- the WHOI Beaufort Gyre Observing System yearly series and 50 km maps,
  read from the file linked on the project's data page.

They are FWC volumes: they are never compared with SSS. This module only
imports them; comparisons are made elsewhere, by the rules in the protocol.

Run ``uv run python -m arctic_proj.freshwater.benchmarks`` to download the WHOI file
if needed, check it and write ``benchmark_fwc_whoi.csv``.
"""

from __future__ import annotations

import hashlib
import urllib.request
from collections.abc import Callable
from dataclasses import dataclass
from http.cookiejar import CookieJar
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

from arctic_proj.data.download import DEFAULT_RAW_DIR
from arctic_proj.data.grid import DEFAULT_PROCESSED_DIR

BENCHMARK_MONTHS = (7, 8, 9, 10)
"""Months in which the hydrographic profiles were taken (July-October)."""

TIMMERMANS_2025 = "https://doi.org/10.1029/2025JC023013"
PROSHUTINSKY_2019 = "https://doi.org/10.1029/2019JC015281"


@dataclass(frozen=True)
class Benchmark:
    """One published FWC value or change, in km3."""

    name: str
    kind: str  # "volume" or "change"
    first_year: int
    last_year: int
    value_km3: float
    uncertainty_km3: float | None
    source: str
    note: str = ""

    def __post_init__(self) -> None:
        if self.kind not in {"volume", "change"}:
            raise ValueError(f"Unknown kind {self.kind!r}")
        if self.first_year > self.last_year:
            raise ValueError("first_year is after last_year")


PUBLISHED = (
    Benchmark("fwc_2016", "volume", 2016, 2016, 22_900, 1_700, TIMMERMANS_2025),
    Benchmark(
        "change_2003_2016", "change", 2003, 2016, 5_000, None, TIMMERMANS_2025,
        "about 5,000 km3; no uncertainty stated",
    ),
    Benchmark(
        "fwc_recent", "volume", 2020, 2024, 20_100, 3_000, TIMMERMANS_2025,
        "'most recent 5-year period' of a 2003-2024 record, read as 2020-2024",
    ),
    Benchmark(
        "change_2003_2018", "change", 2003, 2018, 6_400, None, PROSHUTINSKY_2019,
        "'more than 6,400 km3'; cruises, moorings, ice-tethered profilers, altimetry",
    ),
)  # fmt: skip

WHOI_PAGE = (
    "https://www2.whoi.edu/site/beaufortgyre/data/freshwater-content-gridded-data/"
)
WHOI_URL = (
    "https://whoi-my.sharepoint.com/:u:/g/personal/lplueddemann_whoi_edu/"
    "EaHiBAY7-H1AgB3qtzWZJSwBrhlIlRfj_0_KvZNeX9NEdQ?e=xObB3t&download=1"
)
"""Link published on WHOI_PAGE."""
WHOI_FILENAME = "whoi_bgos_fwc_2003-2023.nc"
WHOI_SHA256 = "20df6f3e175d4f30e0812f34a23bab6800f0b3dcc1d65fd04e5b9e4c0bed973e"
"""Checksum of the file downloaded on 2026-12-25. The link has no version
number, so a different file means WHOI has updated it."""
WHOI_CELL_KM2 = 50.0 * 50.0


def fetch(url: str) -> bytes:
    """Read a URL; the WHOI link redirects and needs its cookies kept."""
    opener = urllib.request.build_opener(
        urllib.request.HTTPCookieProcessor(CookieJar())
    )
    request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with opener.open(request, timeout=60) as response:
        return response.read()


def download_whoi(
    raw: Path = DEFAULT_RAW_DIR,
    fetch: Callable[[str], bytes] = fetch,
    sha256: str = WHOI_SHA256,
) -> Path:
    """Download the WHOI file unless present; refuse unexpected contents."""
    target = raw / WHOI_FILENAME
    data = target.read_bytes() if target.exists() else fetch(WHOI_URL)
    if hashlib.sha256(data).hexdigest() != sha256:
        raise ValueError(
            f"The WHOI file differs from the one recorded on 2026-12-25; check "
            f"{WHOI_PAGE} and update data-provenance.md before using it"
        )
    if not target.exists():
        raw.mkdir(parents=True, exist_ok=True)
        partial = target.with_name(target.stem + ".partial.nc")
        partial.write_bytes(data)
        partial.replace(target)
    return target


def whoi_series(ds: xr.Dataset) -> pd.DataFrame:
    """Yearly WHOI totals in km3, checked against the sum of their own map.

    The file states totals in 1000 km3 and gives no uncertainty for them.
    The interpolation errors of single cells are not combined here: they
    are correlated, and the file does not say how.
    """
    total = ds["fwc_total"].to_series() * 1000.0
    from_map = (ds["fwc"].sum("grid_point") * WHOI_CELL_KM2 / 1000.0).to_series()
    if not np.allclose(total, from_map, rtol=0.01):
        raise ValueError("WHOI totals do not match the sum of their map")
    years = total.index.to_numpy()
    if not np.array_equal(years, np.arange(years[0], years[-1] + 1)):
        raise ValueError("WHOI years are not consecutive")
    return pd.DataFrame(
        {
            "year": years,
            "fwc_km3": total.to_numpy(),
            "area_km2": ds.sizes["grid_point"] * WHOI_CELL_KM2,
        }
    )


def main(raw: Path = DEFAULT_RAW_DIR, processed: Path = DEFAULT_PROCESSED_DIR) -> None:
    with xr.open_dataset(download_whoi(raw), engine="h5netcdf") as ds:
        series = whoi_series(ds)
    processed.mkdir(parents=True, exist_ok=True)
    out = processed / "benchmark_fwc_whoi.csv"
    series.to_csv(out, index=False)

    print("Published values (km3, relative to S = 34.8)")
    for b in PUBLISHED:
        error = "" if b.uncertainty_km3 is None else f" +/- {b.uncertainty_km3:,.0f}"
        print(f"  {b.name:17s} {b.value_km3:7,.0f}{error}  {b.source}")
    print(f"WHOI yearly series: {series['year'].min()}-{series['year'].max()}")
    for row in series.itertuples():
        print(f"  {row.year}  {row.fwc_km3:7,.0f}")
    print(f"Table written to {out}")


if __name__ == "__main__":
    main()
