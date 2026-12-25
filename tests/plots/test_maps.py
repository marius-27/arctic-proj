"""Map geometry and contents, drawn from small synthetic fields."""

import numpy as np
import pytest
import xarray as xr

from arctic_proj.data.grid import COMMON_GRID, EARTH_RADIUS_KM
from arctic_proj.plots.maps import (
    MAP_MONTHS,
    SSS_LIMITS,
    mask_outline,
    project,
    region_figure,
    salinity_figure,
    usable_in_region,
)
from arctic_proj.plots.style import save


def field(values) -> xr.DataArray:
    return xr.DataArray(
        np.broadcast_to(values, COMMON_GRID.shape).copy(),
        dims=("latitude", "longitude"),
        coords={"latitude": COMMON_GRID.lat, "longitude": COMMON_GRID.lon},
    )


def climatology(sss=26.0, n_years=10, usable=1) -> xr.Dataset:
    ds = xr.Dataset(
        {
            "sss_mean": field(sss),
            "sss_n_years": field(n_years),
            "sss_usable": field(usable),
        }
    )
    ds = ds.expand_dims(month=np.arange(1, 13)).copy(deep=True)
    ds.attrs["reference_period"] = "2010-2024"
    return ds


def texts(fig) -> str:
    axes = " ".join(
        f"{a.get_title(loc='left')} {a.get_ylabel()}" for a in fig.get_axes()
    )
    return axes + " " + " ".join(t.get_text() for t in fig.texts)


def test_projection_is_centred_on_the_pole_and_middle_meridian() -> None:
    assert project(90.0, -150.0) == pytest.approx((0.0, 0.0), abs=1e-9)
    x, y = project(75.0, -150.0)
    assert x == pytest.approx(0.0)
    assert y < 0
    assert project(75.0, -140.0)[0] > 0  # east is to the right


def test_projected_distances_match_the_sphere_near_the_pole() -> None:
    y1, y2 = project(np.array([89.0, 88.0]), -150.0)[1]
    assert y1 - y2 == pytest.approx(EARTH_RADIUS_KM * np.pi / 180, rel=1e-3)


def test_projection_keeps_angles() -> None:
    # Conformal: a small step north and an equal one east have equal lengths.
    d = 1e-4
    lat, lon = 73.0, -135.0
    x0, y0 = project(lat, lon)
    north = np.hypot(*np.subtract(project(lat + d, lon), (x0, y0)))
    east_step = d / np.cos(np.deg2rad(lat))
    east = np.hypot(*np.subtract(project(lat, lon + east_step), (x0, y0)))
    assert north == pytest.approx(east, rel=1e-4)


def test_outline_of_one_cell_is_its_four_edges() -> None:
    mask = field(False)
    mask[10, 20] = True
    segments = mask_outline(mask)
    assert len(segments) == 4
    assert segments[..., 0].min() == pytest.approx(COMMON_GRID.lat_edges[10])
    assert segments[..., 0].max() == pytest.approx(COMMON_GRID.lat_edges[11])
    assert segments[..., 1].min() == pytest.approx(COMMON_GRID.lon_edges[20])
    assert segments[..., 1].max() == pytest.approx(COMMON_GRID.lon_edges[21])


def test_outline_of_the_whole_box_and_of_nothing() -> None:
    n_lat, n_lon = COMMON_GRID.shape
    assert len(mask_outline(field(True))) == 2 * (n_lat + n_lon)
    assert len(mask_outline(field(False))) == 0


def test_salinity_is_shown_only_where_usable_and_in_the_region() -> None:
    clim = climatology()
    clim["sss_usable"][:, 0, :] = 0
    region = field(True)
    region[:, 0] = False
    shown = usable_in_region(clim, region, 9)
    assert not shown[0].any()
    assert not shown[:, 0].any()
    assert shown[1:, 1:].all()


def test_salinity_figure_states_months_units_period_and_sources() -> None:
    fig = salinity_figure(climatology(), field(True), field(False))
    text = texts(fig)
    for expected in (*MAP_MONTHS.values(), "practical scale", "2010–2024", "15 %"):
        assert expected in text
    assert "moi-00051" in text and "moi-00136" in text


def test_all_salinity_panels_share_one_scale() -> None:
    fig = salinity_figure(climatology(), field(True), field(False))
    limits = [
        m.get_clim()
        for ax in fig.get_axes()
        for m in ax.collections
        if m.get_array() is not None and m.get_cmap().name == "project_blue"
    ]
    assert limits.count(SSS_LIMITS) >= len(MAP_MONTHS)


def test_figures_are_written_as_png(tmp_path) -> None:
    depth = field(3000.0)
    depth[:3] = np.nan
    fig = region_figure(depth, depth > 300)
    assert "Sea floor depth (m)" in texts(fig)
    path = save(fig, tmp_path / "new" / "map.png", dpi=50)
    assert path.read_bytes().startswith(b"\x89PNG")
