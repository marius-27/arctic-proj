# Arctic Freshwater & Salinity Research

Reproducible study of the association between sea ice retreat, sea surface
salinity (SSS) and freshwater dynamics in the Beaufort Gyre, based on
Copernicus Marine data.

Results, methods and the verdict on each hypothesis are in the
[report](docs/report.md). What they cannot show, and other possible causes, is in
[limitations.md](docs/limitations.md).

The research question, hypotheses, data sources and interpretation rules
are fixed in advance in the [research protocol](docs/research-protocol.md).
What satellite salinity can and cannot show in this region is explained in
[sss-limitations.md](docs/sss-limitations.md).

## Data

Sources, versions and time coverage are recorded in
[data-provenance.md](docs/data-provenance.md). To set up a Copernicus
Marine account without exposing credentials and download the data, see
[data-access.md](docs/data-access.md):

```
uv run copernicusmarine login
uv run python -m arctic_proj.data.download sss sea-ice
```

## Demonstration notebook

[src/demo.ipynb](src/demo.ipynb) walks through the project and lets you change
the settings of the tests. It needs no downloaded data.

```
uv run --group notebook jupyter lab src/demo.ipynb
```

## Development

Requires [uv](https://docs.astral.sh/uv/).

```
uv sync
uv run ruff check .
uv run ruff format --check .
uv run pytest
```

## Layout

| Folder in `src/arctic_proj/` | Contents |
|---|---|
| `data/` | Catalogue, download, common grid, checks of the source data |
| `surface/` | Ice masking, coverage, regional series, anomalies |
| `stats/` | Association tests and their sensitivity |
| `freshwater/` | Freshwater content and its comparison with published values |
| `plots/` | Maps, charts and the figures of the report |

Tests follow the same folders in `tests/`. The order in which to run the
modules is in the [report](docs/report.md#6-reproducing-the-results).

## License

The code is under the [MIT License](LICENSE). It does not cover the source
data: Copernicus Marine and WHOI data keep their own terms. Sources and
versions are in [data-provenance.md](docs/data-provenance.md).
