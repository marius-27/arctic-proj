"""Maps of the Beaufort Gyre Region and its surface salinity.

Maps use a polar stereographic projection of the sphere, centred on the
region's middle meridian, so no mapping package or external coastline is
needed: land is where the bathymetry has no sea floor depth.

Salinity is drawn only where the climatology is usable (at least five valid
years) and inside the region. Region cells without enough valid years are
grey: absence of data is shown, never filled in.

Run ``uv run python -m arctic_proj.plots.maps`` after
``arctic_proj.surface.climatology`` to write the maps to ``data/figures/``.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import xarray as xr
from matplotlib.axes import Axes
from matplotlib.collections import LineCollection
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from arctic_proj.data.domain import BEAUFORT_GYRE, load_bathymetry
from arctic_proj.data.download import BATHYMETRY, BEAUFORT_BBOX, DEFAULT_RAW_DIR
from arctic_proj.data.grid import (
    DEFAULT_PROCESSED_DIR,
    EARTH_RADIUS_KM,
    centres_to_edges,
)
from arctic_proj.plots.style import (
    AXIS,
    BATHYMETRY_SOURCE,
    BLUES,
    INK,
    INK_SECONDARY,
    LAND,
    NO_DATA,
    ORANGES,
    SIC_SOURCE,
    SSS_SOURCE,
    add_source,
    save,
    styled,
)
from arctic_proj.surface.climatology import MIN_YEARS

DEFAULT_FIGURE_DIR = Path("data/figures")
CENTRAL_LONGITUDE = (BEAUFORT_BBOX.min_lon + BEAUFORT_BBOX.max_lon) / 2
MAP_MONTHS = {8: "August", 9: "September", 10: "October"}
"""Months with a usable regional SSS climatology."""
SSS_LIMITS = (22, 29)
"""Colour limits; only values below the lower one occur outside them."""


def project(lat, lon) -> tuple[np.ndarray, np.ndarray]:
    """Polar stereographic x, y (km), the central meridian pointing down."""
    lat, lon = np.deg2rad(lat), np.deg2rad(np.asarray(lon) - CENTRAL_LONGITUDE)
    rho = 2 * EARTH_RADIUS_KM * np.tan(np.pi / 4 - lat / 2)
    return rho * np.sin(lon), -rho * np.cos(lon)


def mask_outline(mask: xr.DataArray) -> np.ndarray:
    """Borders between True and False cells, as (n, 2, 2) lat/lon segments."""
    m = np.pad(mask.transpose("latitude", "longitude").values.astype(bool), 1)
    lat = centres_to_edges(mask["latitude"].values)
    lon = centres_to_edges(mask["longitude"].values)
    segments = []
    # Borders along parallels, between a cell and the one north of it.
    for i, j in np.argwhere(m[:-1, 1:-1] != m[1:, 1:-1]):
        segments.append([(lat[i], lon[j]), (lat[i], lon[j + 1])])
    # Borders along meridians, between a cell and the one east of it.
    for i, j in np.argwhere(m[1:-1, :-1] != m[1:-1, 1:]):
        segments.append([(lat[i], lon[j]), (lat[i + 1], lon[j])])
    return np.array(segments, dtype=float).reshape(-1, 2, 2)


def draw_field(ax: Axes, field: xr.DataArray, **kwargs):
    """Draw a latitude/longitude field cell by cell; missing cells stay empty."""
    field = field.transpose("latitude", "longitude")
    lon, lat = np.meshgrid(
        centres_to_edges(field["longitude"].values),
        centres_to_edges(field["latitude"].values),
    )
    x, y = project(lat, lon)
    values = np.ma.masked_invalid(field.values.astype(float))
    return ax.pcolormesh(x, y, values, rasterized=True, **kwargs)


def draw_flat(ax: Axes, where: xr.DataArray, color: str, zorder: float) -> None:
    """Fill the cells where a condition holds with one colour."""
    draw_field(ax, where.where(where), cmap=ListedColormap([color]), zorder=zorder)


def draw_base(ax: Axes, land: xr.DataArray, region: xr.DataArray) -> None:
    """Land, region outline, meridians and parallels, without axes."""
    b = BEAUFORT_BBOX
    draw_flat(ax, land, LAND, zorder=3)
    segments = mask_outline(region)
    x, y = project(segments[..., 0], segments[..., 1])
    outline = LineCollection(np.stack([x, y], axis=-1), colors=INK, linewidths=1.1)
    outline.set(zorder=5, capstyle="round")
    ax.add_collection(outline)

    lats, lons = np.linspace(b.min_lat, b.max_lat, 60), np.linspace(-170, -130, 60)
    for lon in range(-170, -129, 10):
        ax.plot(*project(lats, lon), color=AXIS, lw=0.5, zorder=4)
        if lon in (b.min_lon, b.max_lon):
            continue  # the corner labels would collide between panels
        ax.annotate(
            f"{-lon}°W", project(b.min_lat, lon), xytext=(0, -4),
            textcoords="offset points", ha="center", va="top",
            fontsize=7, color=INK_SECONDARY,
        )  # fmt: skip
    for lat in (70, 75, 80):
        ax.plot(*project(lat, lons), color=AXIS, lw=0.5, zorder=4)
        ax.annotate(
            f"{lat}°N", project(lat, b.max_lon), xytext=(5, 0),
            textcoords="offset points", ha="left", va="center",
            fontsize=7, color=INK_SECONDARY,
        )  # fmt: skip
    ax.set_aspect("equal")
    ax.axis("off")


def region_figure(depth: xr.DataArray, region: xr.DataArray) -> Figure:
    """Sea floor depth and the study region on the common grid."""
    with styled():
        fig = Figure(figsize=(6.2, 5.4))
        ax = fig.add_axes((0.02, 0.12, 0.78, 0.76))
        levels = [0, 300, 1000, 2000, 3000, 4000]
        colors = BLUES(np.linspace(0.0, 0.85, len(levels) - 1))
        mesh = draw_field(
            ax, depth, cmap=ListedColormap(colors),
            norm=BoundaryNorm(levels, len(colors)), zorder=2,
        )  # fmt: skip
        draw_base(ax, depth.isnull(), region)
        bar = fig.colorbar(
            mesh, cax=fig.add_axes((0.86, 0.25, 0.025, 0.5)), spacing="uniform"
        )
        bar.set_label("Sea floor depth (m)")
        bar.outline.set_visible(False)
        fig.text(0.02, 0.94, "Beaufort Gyre Region", fontsize=12, weight="bold")
        fig.text(
            0.02, 0.905,
            f"70–81°N, 130–170°W, sea floor deeper than {BEAUFORT_GYRE.min_depth:g} m",
            color=INK_SECONDARY,
        )  # fmt: skip
        fig.legend(
            handles=[
                Line2D([], [], color=INK, lw=1.1, label="Study region"),
                Patch(color=LAND, label="Land"),
            ],
            loc="lower left", bbox_to_anchor=(0.01, 0.025), ncols=2, frameon=False,
        )  # fmt: skip
        add_source(fig, [BATHYMETRY_SOURCE])
    return fig


def usable_in_region(
    climatology: xr.Dataset, region: xr.DataArray, month: int
) -> xr.DataArray:
    """Region cells whose SSS climatology rests on enough years."""
    return (climatology["sss_usable"].sel(month=month) == 1) & region


def salinity_figure(
    climatology: xr.Dataset, region: xr.DataArray, land: xr.DataArray
) -> Figure:
    """Mean SSS (top) and number of valid years (bottom), August to October."""
    first, last = map(int, climatology.attrs["reference_period"].split("-"))
    n_reference = last - first + 1
    with styled():
        fig = Figure(figsize=(9.6, 7.0))
        meshes = {}
        for col, (month, name) in enumerate(MAP_MONTHS.items()):
            data = climatology.sel(month=month)
            usable = usable_in_region(climatology, region, month)
            years = data["sss_n_years"].where(region & (data["sss_n_years"] > 0))
            rows = (
                (data["sss_mean"].where(usable),
                 {"cmap": BLUES, "vmin": SSS_LIMITS[0], "vmax": SSS_LIMITS[1]}),
                (years, {"cmap": ORANGES, "vmin": 0, "vmax": n_reference}),
            )  # fmt: skip
            for row, (field, options) in enumerate(rows):
                ax = fig.add_axes((0.01 + 0.295 * col, 0.515 - 0.415 * row, 0.27, 0.36))
                draw_flat(ax, region, NO_DATA, zorder=1)
                meshes[row] = draw_field(ax, field, zorder=2, **options)
                draw_base(ax, land, region)
                if row == 0:
                    ax.set_title(name)
        for row, (label, extend) in enumerate(
            (("Mean salinity (practical scale)", "min"),
             (f"Valid years, of {n_reference}", "neither"))
        ):  # fmt: skip
            cax = fig.add_axes((0.915, 0.565 - 0.415 * row, 0.014, 0.26))
            bar = fig.colorbar(meshes[row], cax=cax, extend=extend)
            bar.set_label(label)
            if row == 1:
                bar.set_ticks(np.linspace(0, n_reference, 4).round().astype(int))
            bar.outline.set_visible(False)
        period = climatology.attrs["reference_period"].replace("-", "–")
        fig.text(
            0.01, 0.955, f"Surface salinity in ice-free water, {period}",
            fontsize=12, weight="bold",
        )  # fmt: skip
        fig.text(
            0.01, 0.925,
            "Months with monthly mean sea ice concentration ≤ 15 % only; "
            f"salinity shown where at least {MIN_YEARS} years are valid",
            color=INK_SECONDARY,
        )  # fmt: skip
        fig.legend(
            handles=[
                Patch(
                    color=NO_DATA,
                    label=f"No data (top: under {MIN_YEARS} valid years; bottom: none)",
                ),
                Patch(color=LAND, label="Land"),
                Line2D([], [], color=INK, lw=1.1, label="Study region"),
            ],
            loc="lower left", bbox_to_anchor=(0.0, 0.02), ncols=3, frameon=False,
        )  # fmt: skip
        add_source(fig, [SSS_SOURCE, SIC_SOURCE, BATHYMETRY_SOURCE])
    return fig


def main(
    raw: Path = DEFAULT_RAW_DIR,
    processed: Path = DEFAULT_PROCESSED_DIR,
    out: Path = DEFAULT_FIGURE_DIR,
) -> None:
    depth = load_bathymetry(raw / BATHYMETRY.filename())
    with xr.open_dataset(processed / "region_common.nc") as ds:
        region = ds["region_mask"].astype(bool).load()
    with xr.open_dataset(processed / "climatology_gridded.nc") as ds:
        climatology = ds.load()
    print(save(region_figure(depth, region), out / "map_region.png"))
    figure = salinity_figure(climatology, region, depth.isnull())
    print(save(figure, out / "map_sss_climatology.png"))


if __name__ == "__main__":
    main()
