"""The Beaufort Gyre Region (BGR): a geographic box and a bathymetry mask.

Following the research protocol (section 5), the BGR is the box
70-81 N, 130-170 W restricted to cells where the sea floor is deeper than
300 m, which leaves out the shelf seas inside the box.

The sea floor depth comes from the static fields of the GLORYS12 global
reanalysis (see docs/data-provenance.md). Run
``uv run python -m arctic_proj.data.domain`` to download it if needed and print
a summary of the mask.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import xarray as xr

from arctic_proj.data.download import (
    BATHYMETRY,
    BEAUFORT_BBOX,
    DEFAULT_RAW_DIR,
    BoundingBox,
    download_subset,
)


@dataclass(frozen=True)
class Region:
    """A longitude/latitude box, optionally limited to deep water."""

    name: str
    bbox: BoundingBox
    min_depth: float | None
    """Cells must be strictly deeper than this (m, positive down); None
    keeps every ocean and land cell in the box."""

    def polygon(self, points_per_edge: int = 40) -> list[tuple[float, float]]:
        """Closed (lon, lat) ring around the box.

        The edges follow meridians and parallels. Extra points along each
        edge keep the parallels curved when the box is drawn on a polar
        map projection.
        """
        if points_per_edge < 1:
            raise ValueError("points_per_edge must be at least 1")
        b = self.bbox
        corners = [
            (b.min_lon, b.min_lat),
            (b.max_lon, b.min_lat),
            (b.max_lon, b.max_lat),
            (b.min_lon, b.max_lat),
        ]
        ring = []
        for (lon0, lat0), (lon1, lat1) in zip(
            corners, corners[1:] + corners[:1], strict=True
        ):
            for f in np.linspace(0.0, 1.0, points_per_edge, endpoint=False):
                ring.append(
                    (float(lon0 + f * (lon1 - lon0)), float(lat0 + f * (lat1 - lat0)))
                )
        ring.append(ring[0])
        return ring


BEAUFORT_GYRE = Region(name="Beaufort Gyre Region", bbox=BEAUFORT_BBOX, min_depth=300.0)
"""The study region of the protocol: the box restricted to depths > 300 m."""

DEVELOPMENT_SUBREGION = Region(
    name="Development subregion",
    bbox=BoundingBox(min_lon=-160.0, max_lon=-145.0, min_lat=72.0, max_lat=78.0),
    min_depth=None,
)
"""Smaller box used only to build and test the pipeline (protocol
section 5); final results always use BEAUFORT_GYRE."""


def wrap_longitude(lon: xr.DataArray) -> xr.DataArray:
    """Longitudes in degrees east, mapped to -180..180."""
    return ((lon + 180.0) % 360.0) - 180.0


def box_mask(lat: xr.DataArray, lon: xr.DataArray, bbox: BoundingBox) -> xr.DataArray:
    """True where the point lies inside the box, edges included.

    ``lat`` and ``lon`` may be 1D coordinates (broadcast against each other)
    or 2D fields. Longitudes given as 0..360 are handled.
    """
    lon = wrap_longitude(lon)
    return (
        (lat >= bbox.min_lat)
        & (lat <= bbox.max_lat)
        & (lon >= bbox.min_lon)
        & (lon <= bbox.max_lon)
    )


def depth_mask(depth: xr.DataArray, min_depth: float) -> xr.DataArray:
    """True where the sea floor is strictly deeper than ``min_depth``.

    ``depth`` is in metres and positive down; land (NaN) is False.
    """
    if bool((depth < 0).any()):
        raise ValueError(
            "Depth must be positive down; got negative values "
            "(is this elevation instead of depth?)"
        )
    return depth > min_depth


def region_mask(depth: xr.DataArray, region: Region = BEAUFORT_GYRE) -> xr.DataArray:
    """Boolean mask of ``region`` on the grid of a sea floor depth field.

    ``depth`` needs ``latitude`` and ``longitude`` coordinates.
    """
    mask = box_mask(depth["latitude"], depth["longitude"], region.bbox)
    if region.min_depth is not None:
        mask = mask & depth_mask(depth, region.min_depth)
    mask = mask.transpose(*depth.dims)
    mask.name = "region_mask"
    mask.attrs = {
        "long_name": f"{region.name} mask",
        "min_depth_m": "none" if region.min_depth is None else region.min_depth,
    }
    return mask


def load_bathymetry(path: Path) -> xr.DataArray:
    """Sea floor depth (m, positive down) from a downloaded bathymetry file."""
    with xr.open_dataset(path) as ds:
        return ds["deptho"].load()


def main() -> None:
    path = download_subset(BATHYMETRY, DEFAULT_RAW_DIR)
    depth = load_bathymetry(path)
    in_box = box_mask(depth["latitude"], depth["longitude"], BEAUFORT_GYRE.bbox)
    mask = region_mask(depth)

    ocean = int((in_box & depth.notnull()).sum())
    print(f"Bathymetry: {path}")
    print(f"Grid: {depth.sizes['latitude']} x {depth.sizes['longitude']} cells")
    print(f"Ocean cells in box: {ocean}")
    print(
        f"Cells deeper than {BEAUFORT_GYRE.min_depth:g} m: {int(mask.sum())} "
        f"({mask.sum() / ocean:.1%} of ocean cells)"
    )
    print("Cell counts are not areas: area weighting comes with the common grid.")


if __name__ == "__main__":
    main()
