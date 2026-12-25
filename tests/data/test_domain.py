"""Region box, polygon and bathymetry mask, on small synthetic grids."""

import numpy as np
import pytest
import xarray as xr

from arctic_proj.data.domain import (
    BEAUFORT_GYRE,
    DEVELOPMENT_SUBREGION,
    Region,
    box_mask,
    depth_mask,
    region_mask,
)
from arctic_proj.data.download import BoundingBox

BOX = BoundingBox(min_lon=-170.0, max_lon=-130.0, min_lat=70.0, max_lat=81.0)


def depth_field(values, lats, lons) -> xr.DataArray:
    return xr.DataArray(
        np.array(values, dtype=float),
        dims=("latitude", "longitude"),
        coords={"latitude": lats, "longitude": lons},
    )


def test_beaufort_gyre_matches_protocol() -> None:
    assert BEAUFORT_GYRE.bbox == BOX
    assert BEAUFORT_GYRE.min_depth == 300.0


def test_development_subregion_lies_inside_beaufort_box() -> None:
    sub, box = DEVELOPMENT_SUBREGION.bbox, BEAUFORT_GYRE.bbox

    assert box.min_lon <= sub.min_lon < sub.max_lon <= box.max_lon
    assert box.min_lat <= sub.min_lat < sub.max_lat <= box.max_lat
    assert (sub.min_lon, sub.max_lon, sub.min_lat, sub.max_lat) == (
        -160.0,
        -145.0,
        72.0,
        78.0,
    )


def test_polygon_is_closed_and_follows_the_box() -> None:
    ring = BEAUFORT_GYRE.polygon(points_per_edge=10)

    assert len(ring) == 4 * 10 + 1
    assert ring[0] == ring[-1] == (-170.0, 70.0)
    for corner in [(-130.0, 70.0), (-130.0, 81.0), (-170.0, 81.0)]:
        assert corner in ring
    lons, lats = zip(*ring, strict=True)
    assert min(lons) == -170.0 and max(lons) == -130.0
    assert min(lats) == 70.0 and max(lats) == 81.0


def test_polygon_needs_at_least_one_point_per_edge() -> None:
    with pytest.raises(ValueError):
        BEAUFORT_GYRE.polygon(points_per_edge=0)


def test_box_mask_includes_edges_and_excludes_outside() -> None:
    lat = xr.DataArray([69.9, 70.0, 75.0, 81.0, 81.1], dims="latitude")
    lon = xr.DataArray([-170.1, -170.0, -150.0, -130.0, -129.9], dims="longitude")

    mask = box_mask(lat, lon, BOX)

    expected_lat = [False, True, True, True, False]
    expected_lon = [False, True, True, True, False]
    assert mask.dims == ("latitude", "longitude")
    np.testing.assert_array_equal(mask, np.outer(expected_lat, expected_lon))


def test_box_mask_handles_0_to_360_longitudes() -> None:
    lat = xr.DataArray([75.0], dims="latitude")
    lon_east = xr.DataArray([190.0, 210.0, 240.0], dims="longitude")  # -170, -150, -120

    mask = box_mask(lat, lon_east, BOX)

    np.testing.assert_array_equal(mask, [[True, True, False]])


def test_depth_mask_is_strict_and_land_is_false() -> None:
    depth = xr.DataArray([np.nan, 50.0, 300.0, 300.5, 3800.0])

    np.testing.assert_array_equal(
        depth_mask(depth, 300.0), [False, False, False, True, True]
    )


def test_negative_depth_is_rejected() -> None:
    elevation = xr.DataArray([-3000.0, -10.0, 5.0])

    with pytest.raises(ValueError, match="positive down"):
        depth_mask(elevation, 300.0)


def test_region_mask_combines_box_and_depth() -> None:
    depth = depth_field(
        [[1000.0, 1000.0, 1000.0], [np.nan, 200.0, 2000.0]],
        lats=[69.0, 75.0],
        lons=[-175.0, -150.0, -140.0],
    )

    mask = region_mask(depth, BEAUFORT_GYRE)

    # Row 69 N is outside the box; at 75 N: land, shelf (200 m), deep basin.
    np.testing.assert_array_equal(mask, [[False, False, False], [False, False, True]])
    assert mask.dims == depth.dims
    assert mask.name == "region_mask"


def test_region_without_min_depth_keeps_whole_box() -> None:
    depth = depth_field(
        [[np.nan, 50.0, 3000.0]], lats=[75.0], lons=[-155.0, -150.0, -120.0]
    )
    region = Region("box only", BOX, min_depth=None)

    np.testing.assert_array_equal(region_mask(depth, region), [[True, True, False]])


def test_mask_follows_dimension_order_of_depth() -> None:
    depth = depth_field([[3000.0, 100.0]], lats=[75.0], lons=[-150.0, -140.0]).T

    mask = region_mask(depth, BEAUFORT_GYRE)

    assert mask.dims == ("longitude", "latitude")
    np.testing.assert_array_equal(mask, [[True], [False]])
