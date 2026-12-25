"""Discover and register datasets in the Copernicus Marine catalogue.

Dataset identifiers, versions, variables and time coverage are read from the
live catalogue instead of being copied by hand, so they can be checked
against the research protocol before any data is downloaded.

Run ``uv run python -m arctic_proj.data.catalog`` to print what the catalogue
currently offers for the SSS product and to check the registered sea ice
datasets against it.
"""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass
from datetime import UTC, datetime
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from copernicusmarine import (
        CopernicusMarineCatalogue,
        CopernicusMarineCoordinate,
        CopernicusMarinePart,
        CopernicusMarineVariable,
    )

SSS_PRODUCT_ID = "MULTIOBS_GLO_PHY_S_SURFACE_MYNRT_015_013"
"""Multi-observation global SSS product named in the research protocol."""

SSS_STANDARD_NAME = "sea_surface_salinity"
"""CF standard name that identifies the salinity variable in a dataset."""

SEA_ICE_PRODUCT_ID = "SEAICE_GLO_SEAICE_L4_REP_OBSERVATIONS_011_009"
"""OSI SAF sea ice concentration records named in the research protocol."""

SIC_STANDARD_NAME = "sea_ice_area_fraction"
"""CF standard name of sea ice concentration (SIC)."""

_PREFERRED_SERVICE = "arco-geo-series"
_TIME_UNIT_PREFIX = "milliseconds since 1970-01-01"


@dataclass(frozen=True)
class VariableInfo:
    """A variable as described by the catalogue."""

    short_name: str
    standard_name: str | None
    units: str | None


@dataclass(frozen=True)
class DatasetInfo:
    """One version (and part) of a Copernicus Marine dataset."""

    product_id: str
    dataset_id: str
    version: str
    part: str
    variables: tuple[VariableInfo, ...]
    time_start: datetime | None
    time_end: datetime | None
    retired_date: str | None

    def has_variable(self, standard_name: str) -> bool:
        """Return True if a variable with this CF standard name is present."""
        return any(v.standard_name == standard_name for v in self.variables)


@dataclass(frozen=True)
class RegisteredVariable:
    """A variable the project needs, as the catalogue is expected to name it."""

    short_name: str
    standard_name: str
    units: str


@dataclass(frozen=True)
class RegisteredDataset:
    """A dataset the project intends to use, with the variables it needs."""

    family: str
    product_id: str
    dataset_id: str
    part: str
    variables: tuple[RegisteredVariable, ...]


SIC_VARIABLES = (
    RegisteredVariable("ice_conc", SIC_STANDARD_NAME, "%"),
    RegisteredVariable(
        "total_standard_uncertainty", f"{SIC_STANDARD_NAME} standard_error", "%"
    ),
    RegisteredVariable("status_flag", f"{SIC_STANDARD_NAME} status_flag", ""),
)
"""Concentration, its total uncertainty and the per-pixel status flags."""


def _sea_ice(family: str, dataset_id: str) -> RegisteredDataset:
    return RegisteredDataset(
        family=family,
        product_id=SEA_ICE_PRODUCT_ID,
        dataset_id=dataset_id,
        part="default",
        variables=SIC_VARIABLES,
    )


SEA_ICE_DATASETS = (
    # SMMR, SSM/I and SSMIS family: the OSI-450-a1 climate data record
    # (from 1978) continued by the OSI-430-a interim record.
    _sea_ice("smmr-ssmi-ssmis", "OSISAF-GLO-SEAICE_CONC_TIMESERIES-NH-LA-OBS"),
    _sea_ice("smmr-ssmi-ssmis", "OSISAF-GLO-SEAICE_CONC_CONT_TIMESERIES-NH-LA-OBS"),
    # AMSR-E and AMSR2 family: the OSI-458 climate data record (from 2002)
    # continued by the OSI-438 interim record.
    _sea_ice("amsr", "osisaf_obs-si_glo_phy_sic-north_my_amsr_cdr_P1D-m"),
    _sea_ice("amsr", "osisaf_obs-si_glo_phy_sic-north_my_amsr_icdr_P1D-m"),
)
"""Northern hemisphere SIC candidates. Each family is a climate data record
plus its interim continuation; which family the analysis uses is recorded in
the source provenance manifest, not here."""


def parse_catalogue(catalogue: CopernicusMarineCatalogue) -> list[DatasetInfo]:
    """Flatten a catalogue into one record per dataset, version and part."""
    records = []
    for product in catalogue.products:
        for dataset in product.datasets:
            for version in dataset.versions:
                for part in version.parts:
                    variables = _part_variables(part)
                    start, end = _time_bounds(variables)
                    records.append(
                        DatasetInfo(
                            product_id=product.product_id,
                            dataset_id=dataset.dataset_id,
                            version=version.label,
                            part=part.name,
                            variables=tuple(
                                VariableInfo(v.short_name, v.standard_name, v.units)
                                for v in variables
                            ),
                            time_start=start,
                            time_end=end,
                            retired_date=part.retired_date,
                        )
                    )
    return records


def select_with_variable(
    datasets: Iterable[DatasetInfo], standard_name: str
) -> list[DatasetInfo]:
    """Keep only the datasets that contain the given CF standard name."""
    return [d for d in datasets if d.has_variable(standard_name)]


def check_registered(
    registered: Iterable[RegisteredDataset], datasets: Iterable[DatasetInfo]
) -> list[str]:
    """Compare registered datasets with the catalogue and list the problems.

    An empty list means every registered dataset and variable was found with
    the expected standard name and units, and none has a retirement date.
    """
    found = {(d.dataset_id, d.part): d for d in datasets}
    problems = []
    for reg in registered:
        info = found.get((reg.dataset_id, reg.part))
        if info is None:
            problems.append(f"{reg.dataset_id} (part {reg.part}): not in catalogue")
            continue
        if info.retired_date:
            problems.append(f"{reg.dataset_id}: retirement date {info.retired_date}")
        actual = {v.short_name: v for v in info.variables}
        for var in reg.variables:
            got = actual.get(var.short_name)
            if got is None:
                problems.append(f"{reg.dataset_id}: missing variable {var.short_name}")
            elif (got.standard_name, got.units or "") != (var.standard_name, var.units):
                problems.append(
                    f"{reg.dataset_id}: {var.short_name} is "
                    f"{got.standard_name!r} [{got.units!r}], expected "
                    f"{var.standard_name!r} [{var.units!r}]"
                )
    return problems


def describe_product(product_id: str) -> list[DatasetInfo]:
    """Query the Copernicus Marine catalogue for every dataset of a product.

    Needs network access but no credentials: the catalogue is public.
    """
    import copernicusmarine

    catalogue = copernicusmarine.describe(
        product_id=product_id, disable_progress_bar=True
    )
    return parse_catalogue(catalogue)


def discover_sss_datasets(product_id: str = SSS_PRODUCT_ID) -> list[DatasetInfo]:
    """Datasets of the SSS product that contain sea surface salinity."""
    return select_with_variable(describe_product(product_id), SSS_STANDARD_NAME)


def _part_variables(part: CopernicusMarinePart) -> list[CopernicusMarineVariable]:
    """Variables of a part, read from the preferred service if it has any.

    Every service of a part describes the same variables; the preferred one
    is chosen so that the time coordinate is read from a consistent place.
    """
    services = [s for s in part.services if s.variables]
    if not services:
        return []
    for service in services:
        if service.service_name == _PREFERRED_SERVICE:
            return list(service.variables)
    return list(services[0].variables)


def _time_bounds(
    variables: list[CopernicusMarineVariable],
) -> tuple[datetime | None, datetime | None]:
    """First and last time step, as UTC datetimes, or None if unknown."""
    for variable in variables:
        for coordinate in variable.coordinates:
            if coordinate.coordinate_id == "time":
                return _coordinate_bounds(coordinate)
    return None, None


def _coordinate_bounds(
    coordinate: CopernicusMarineCoordinate,
) -> tuple[datetime | None, datetime | None]:
    # The catalogue gives either an explicit list of time steps or a
    # minimum and maximum value; both use the same unit.
    if coordinate.values:
        low, high = min(coordinate.values), max(coordinate.values)
    else:
        low, high = coordinate.minimum_value, coordinate.maximum_value
    if low is None or high is None:
        return None, None
    unit = coordinate.coordinate_unit
    if not unit or not unit.startswith(_TIME_UNIT_PREFIX):
        raise ValueError(f"Unsupported time unit in catalogue: {unit!r}")
    return _from_epoch_ms(low), _from_epoch_ms(high)


def _from_epoch_ms(value: float) -> datetime:
    return datetime.fromtimestamp(value / 1000, tz=UTC)


def _format(dataset: DatasetInfo) -> str:
    start = dataset.time_start.date() if dataset.time_start else "?"
    end = dataset.time_end.date() if dataset.time_end else "?"
    retired = f", retired {dataset.retired_date}" if dataset.retired_date else ""
    variables = ", ".join(f"{v.short_name} [{v.units}]" for v in dataset.variables)
    return (
        f"{dataset.dataset_id} (version {dataset.version}, part {dataset.part})\n"
        f"  time: {start} .. {end}{retired}\n"
        f"  variables: {variables}"
    )


def main() -> None:
    print("== Sea surface salinity ==")
    for dataset in discover_sss_datasets():
        print(_format(dataset))

    print("\n== Registered sea ice datasets ==")
    sea_ice = describe_product(SEA_ICE_PRODUCT_ID)
    by_key = {(d.dataset_id, d.part): d for d in sea_ice}
    for reg in SEA_ICE_DATASETS:
        info = by_key.get((reg.dataset_id, reg.part))
        if info is not None:
            print(f"[{reg.family}] {_format(info)}")

    problems = check_registered(SEA_ICE_DATASETS, sea_ice)
    for problem in problems:
        print(f"PROBLEM: {problem}")
    if problems:
        raise SystemExit(1)
    print("\nAll registered sea ice datasets match the catalogue.")


if __name__ == "__main__":
    main()
