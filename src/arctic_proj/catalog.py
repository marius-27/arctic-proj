"""Discover sea surface salinity datasets in the Copernicus Marine catalogue.

Dataset identifiers, versions, variables and time coverage are read from the
live catalogue instead of being copied by hand, so they can be checked
against the research protocol before any data is downloaded.

Run ``uv run python -m arctic_proj.catalog`` to print what the catalogue
currently offers for the SSS product.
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


def discover_sss_datasets(product_id: str = SSS_PRODUCT_ID) -> list[DatasetInfo]:
    """Query the Copernicus Marine catalogue for datasets that contain SSS.

    Needs network access but no credentials: the catalogue is public.
    """
    import copernicusmarine

    catalogue = copernicusmarine.describe(
        product_id=product_id, disable_progress_bar=True
    )
    return select_with_variable(parse_catalogue(catalogue), SSS_STANDARD_NAME)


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
    for dataset in discover_sss_datasets():
        print(_format(dataset))


if __name__ == "__main__":
    main()
