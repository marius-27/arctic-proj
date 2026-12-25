"""Catalogue parsing, tested offline on a fake catalogue.

The fake objects mirror the structure returned by ``copernicusmarine.describe``
(product -> dataset -> version -> part -> service -> variable -> coordinate),
so these tests need neither network access nor credentials.
"""

from datetime import UTC, datetime
from types import SimpleNamespace as NS

import pytest

from arctic_proj.data.catalog import (
    SEA_ICE_DATASETS,
    SEA_ICE_PRODUCT_ID,
    SIC_STANDARD_NAME,
    SIC_VARIABLES,
    SSS_STANDARD_NAME,
    DatasetInfo,
    RegisteredDataset,
    VariableInfo,
    check_registered,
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


# --- Sea ice registry -------------------------------------------------------


def catalogue_entry(dataset_id, variables, part="default", retired=None):
    """A DatasetInfo as parse_catalogue would return it."""
    return DatasetInfo(
        product_id=SEA_ICE_PRODUCT_ID,
        dataset_id=dataset_id,
        version="202603",
        part=part,
        variables=tuple(variables),
        time_start=None,
        time_end=None,
        retired_date=retired,
    )


SIC_IN_CATALOGUE = [
    VariableInfo("ice_conc", "sea_ice_area_fraction", "%"),
    VariableInfo(
        "total_standard_uncertainty", "sea_ice_area_fraction standard_error", "%"
    ),
    VariableInfo("status_flag", "sea_ice_area_fraction status_flag", ""),
]

REGISTERED = RegisteredDataset(
    family="test",
    product_id=SEA_ICE_PRODUCT_ID,
    dataset_id="sic_north",
    part="default",
    variables=SIC_VARIABLES,
)


def test_registered_dataset_matching_catalogue_has_no_problems() -> None:
    entries = [catalogue_entry("sic_north", SIC_IN_CATALOGUE)]

    assert check_registered([REGISTERED], entries) == []


def test_missing_dataset_or_part_is_reported() -> None:
    entries = [catalogue_entry("sic_north", SIC_IN_CATALOGUE, part="originalGrid")]

    [problem] = check_registered([REGISTERED], entries)

    assert "not in catalogue" in problem


def test_missing_variable_is_reported() -> None:
    entries = [catalogue_entry("sic_north", SIC_IN_CATALOGUE[:1])]

    problems = check_registered([REGISTERED], entries)

    assert problems == [
        "sic_north: missing variable total_standard_uncertainty",
        "sic_north: missing variable status_flag",
    ]


def test_changed_units_are_reported() -> None:
    fraction = VariableInfo("ice_conc", "sea_ice_area_fraction", "1")
    entries = [catalogue_entry("sic_north", [fraction, *SIC_IN_CATALOGUE[1:]])]

    [problem] = check_registered([REGISTERED], entries)

    assert "ice_conc" in problem and "expected" in problem


def test_missing_units_count_as_empty() -> None:
    flag = VariableInfo("status_flag", "sea_ice_area_fraction status_flag", None)
    entries = [catalogue_entry("sic_north", [*SIC_IN_CATALOGUE[:2], flag])]

    assert check_registered([REGISTERED], entries) == []


def test_retirement_date_is_reported() -> None:
    entries = [catalogue_entry("sic_north", SIC_IN_CATALOGUE, retired="2027-01-12")]

    [problem] = check_registered([REGISTERED], entries)

    assert "retirement date 2027-01-12" in problem


def test_sea_ice_registry_is_northern_hemisphere_sic() -> None:
    ids = [d.dataset_id for d in SEA_ICE_DATASETS]

    assert len(ids) == len(set(ids))
    for dataset in SEA_ICE_DATASETS:
        assert dataset.product_id == SEA_ICE_PRODUCT_ID
        assert "-SH-" not in dataset.dataset_id
        assert "south" not in dataset.dataset_id
        assert dataset.variables[0].standard_name == SIC_STANDARD_NAME
