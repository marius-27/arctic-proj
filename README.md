# Arctic Freshwater & Salinity Research

Reproducible study of the association between sea ice retreat, sea surface
salinity (SSS) and freshwater dynamics in the Beaufort Gyre, based on
Copernicus Marine data.

Status: work in progress. No results have been computed yet.

The research question, hypotheses, data sources and interpretation rules
are fixed in advance in the [research protocol](docs/research-protocol.md).

## Development

Requires [uv](https://docs.astral.sh/uv/).

```
uv sync
uv run ruff check .
uv run ruff format --check .
uv run pytest
```
