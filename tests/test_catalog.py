"""Catalogue parsing, tested offline on a fake catalogue.

The fake objects mirror the structure returned by ``copernicusmarine.describe``
(product -> dataset -> version -> part -> service -> variable -> coordinate),
so these tests need neither network access nor credentials.
"""

from datetime import UTC, datetime
from types import SimpleNamespace as NS

import pytest

from arctic_proj.catalog import (
    SSS_STANDARD_NAME,
    parse_catalogue,
    select_with_variable,
)

MS_UNIT = "milliseconds since 1970-01-01 00:00:00Z (no leap seconds)"
JAN_1993_MS = 725846400000
MAY_2025_MS = 1746057600000


def time_coord(values=None, minimum=None, maximum=None, unit=MS_UNIT):
    return NS(
        coordinate_id="time",
        coordinate_unit=unit,
        values=values,
        minimum_value=minimum,
        maximum_value=maximum,
    )


def variable(short_name, standard_name, units, time=None):
    coordinates = [NS(coordinate_id="latitude")] + ([time] if time else [])
    return NS(
        short_name=short_name,
        standard_name=standard_name,
        units=units,
        coordinates=coordinates,
    )


def catalogue(datasets):
    return NS(products=[NS(product_id="PRODUCT_X", datasets=datasets)])


def dataset(dataset_id, variables, service_name="arco-geo-series", retired=None):
    part = NS(
        name="default",
        retired_date=retired,
        services=[
            NS(service_name="original-files", variables=[]),
            NS(service_name=service_name, variables=variables),
        ],
    )
    return NS(
        dataset_id=dataset_id,
        versions=[NS(label="202611", parts=[part])],
    )


def test_reads_identifiers_variables_and_time_list() -> None:
    time = time_coord(values=[MAY_2025_MS, JAN_1993_MS])
    cat = catalogue(
        [
            dataset(
                "sss_monthly",
                [
                    variable("sos", SSS_STANDARD_NAME, ".001", time),
                    variable("sea_ice_fraction", "sea_ice_area_fraction", "percent"),
                ],
            )
        ]
    )

    [info] = parse_catalogue(cat)

    assert (info.product_id, info.dataset_id, info.version, info.part) == (
        "PRODUCT_X",
        "sss_monthly",
        "202611",
        "default",
    )
    assert [v.short_name for v in info.variables] == ["sos", "sea_ice_fraction"]
    assert info.time_start == datetime(1993, 1, 1, tzinfo=UTC)
    assert info.time_end == datetime(2025, 5, 1, tzinfo=UTC)
    assert info.retired_date is None


def test_time_from_minimum_and_maximum() -> None:
    time = time_coord(minimum=JAN_1993_MS, maximum=MAY_2025_MS)
    cat = catalogue([dataset("d", [variable("sos", SSS_STANDARD_NAME, ".001", time)])])

    [info] = parse_catalogue(cat)

    assert info.time_start == datetime(1993, 1, 1, tzinfo=UTC)
    assert info.time_end == datetime(2025, 5, 1, tzinfo=UTC)


def test_missing_time_coordinate_gives_none() -> None:
    cat = catalogue([dataset("d", [variable("sos", SSS_STANDARD_NAME, ".001")])])

    [info] = parse_catalogue(cat)

    assert info.time_start is None
    assert info.time_end is None


def test_unknown_time_unit_is_rejected() -> None:
    time = time_coord(values=[0, 1], unit="days since 1950-01-01")
    cat = catalogue([dataset("d", [variable("sos", SSS_STANDARD_NAME, ".001", time)])])

    with pytest.raises(ValueError, match="Unsupported time unit"):
        parse_catalogue(cat)


def test_falls_back_to_any_service_with_variables() -> None:
    sss = variable("sos", SSS_STANDARD_NAME, ".001")
    cat = catalogue([dataset("d", [sss], service_name="arco-time-series")])

    [info] = parse_catalogue(cat)

    assert [v.short_name for v in info.variables] == ["sos"]


def test_keeps_retired_date() -> None:
    sss = variable("sos", SSS_STANDARD_NAME, ".001")
    cat = catalogue([dataset("old", [sss], retired="2027-01-12T13:00:00.000Z")])

    [info] = parse_catalogue(cat)

    assert info.retired_date == "2027-01-12T13:00:00.000Z"


def test_select_keeps_only_datasets_with_salinity() -> None:
    cat = catalogue(
        [
            dataset("with_sss", [variable("sos", SSS_STANDARD_NAME, ".001")]),
            dataset("density_only", [variable("dos", "sea_surface_density", "kg/m3")]),
        ]
    )

    selected = select_with_variable(parse_catalogue(cat), SSS_STANDARD_NAME)

    assert [d.dataset_id for d in selected] == ["with_sss"]
