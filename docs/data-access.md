# Data access and credentials

Downloading Copernicus Marine data needs a free account. This page sets it
up so that credentials never enter the repository, the shell history or
the code.

Reading the catalogue (`python -m arctic_proj.data.catalog`) and running the
tests need no account. CI never downloads data and has no credentials.

## 1. Create an account

Register at <https://data.marine.copernicus.eu/register>.

## 2. Log in once

```
uv run copernicusmarine login
```

Type the username and password when prompted. Do not pass them as
`--username` / `--password` options: a command line is saved in the shell
history (on Windows, PowerShell keeps it in
`%APPDATA%\Microsoft\Windows\PowerShell\PSReadLine\ConsoleHost_history.txt`).

The credentials are stored in your home directory, outside the project:

```
~/.copernicusmarine/.copernicusmarine-credentials
```

`copernicusmarine` reads them from there on every download; the code in
`src/arctic_proj/` never handles them.

Check that they work:

```
uv run copernicusmarine login --check-credentials-valid
```

The expected message is `Valid credentials from configuration file.`

### Alternative: environment variables

`copernicusmarine` also reads `COPERNICUSMARINE_SERVICE_USERNAME` and
`COPERNICUSMARINE_SERVICE_PASSWORD`. Use them only where a credentials
file is not possible (for example a GitHub Actions secret), never in a
committed `.env` or script.

## 3. Download the data

```
uv run python -m arctic_proj.data.download sss sea-ice
```

| Source | Contents | On disk |
|---|---|---|
| `sss` | Monthly SSS, 1993-01 to 2025-05 | about 130 MB |
| `sea-ice` | Daily main SIC record, 1993-01-01 to 2025-05-31 | about 1.3 GB |
| `sea-ice-amsr` | Daily AMSR SIC record (sensitivity check), 2002-06-01 to 2025-05-31 | about 0.8 GB (estimate) |
| `topaz` | Monthly 3D salinity of the TOPAZ reanalysis (optional freshwater content), 2003-01 to 2024-12 | about 470 MB |

Files go to `data/raw/`, which Git ignores. A file that already exists is
not downloaded again; an interrupted download is simply restarted. Which
datasets and versions these are is recorded in
[data-provenance.md](data-provenance.md).

## What never goes into the repository

- credentials, in any form (`.copernicusmarine-credentials`, `.netrc`,
  `_netrc`, `motuclient-python.ini`, `.env`);
- downloaded or raw data (`data/`).

`.gitignore` excludes all of these. Before each commit, check what is
staged:

```
git status
git diff --cached --stat
```

To confirm a file is ignored:

```
git check-ignore -v <path>
```

## If credentials are exposed

If a password ever reaches a commit, a log or a screenshot, change it on
the Copernicus Marine website at once and run `copernicusmarine login
--force-overwrite` with the new one. Deleting the commit is not enough:
anything pushed may already have been copied.
