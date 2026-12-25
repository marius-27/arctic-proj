# Data source provenance

Checked against the Copernicus Marine catalogue on **2026-12-24** with
`copernicusmarine` 2.5.3. No data has been downloaded yet: this file
records what the catalogue states about each source, and which sources the
analysis uses.

Re-run the check before downloading:

```
uv run python -m arctic_proj.data.catalog
```

It lists the SSS datasets and compares the registered sea ice datasets with
the catalogue (exit code 1 on any mismatch). The 3D product is not part of
that check. If anything here changes, this file is updated in a separate
commit that states what changed.

## Selection

| Role | Status | Dataset(s) |
|---|---|---|
| Sea surface salinity (SSS) | Main | `cmems_obs-mob_glo_phy-sss_my_multi_P1M-m` |
| SSS update | Secondary: overlap comparison first | `cmems_obs-mob_glo_phy-sss_nrt_multi_P1M-m` |
| Sea ice concentration (SIC) | Main | SMMR/SSM/I/SSMIS record, northern hemisphere |
| Sea ice concentration (SIC) | Sensitivity check | AMSR record, northern hemisphere |
| 3D salinity | Optional (H4) | `cmems_mod_arc_phy_my_topaz4_P1M` |
| Sea floor depth | Main: 300 m region mask | `cmems_mod_glo_phy_my_0.083deg_static`, part `bathy` |

Time coverage below is the first and last time step listed by the catalogue.

## 1. Sea surface salinity

- **Product:** `MULTIOBS_GLO_PHY_S_SURFACE_MYNRT_015_013`, Multi Observation
  Global Ocean Sea Surface Salinity and Sea Surface Density, Level 4
- **DOI:** 10.48670/moi-00051

| Dataset | Version | Part | Time coverage | Retirement |
|---|---|---|---|---|
| `cmems_obs-mob_glo_phy-sss_my_multi_P1M-m` | 202611 | default | 1993-01-01 .. 2025-05-01 | none |
| `cmems_obs-mob_glo_phy-sss_nrt_multi_P1M-m` | 202611 | default | 2024-07-01 .. 2026-11-01 | none |

Both datasets are monthly. The multi-year and near-real-time series overlap
from 2024-07 to 2025-05.

Variables:

| Variable | CF standard name | Catalogue unit | Use |
|---|---|---|---|
| `sos` | `sea_surface_salinity` | `.001` | Main SSS variable |
| `sos_error` | `sea_surface_salinity_error` | `0.001` | Stated uncertainty |
| `sea_ice_fraction` | `sea_ice_area_fraction` | `percent` | Product's own ice field; candidate for ice-contamination masking, to be compared with SIC in `feature/sss-quality` |

`dos` and `dos_error` (surface density) are in the same datasets and are
not used.

Not used:

- the daily datasets (`..._P1D-m`);
- the older near-real-time datasets without the `-m` suffix
  (`cmems_obs-mob_glo_phy-sss_nrt_multi_P1M` and `..._P1D`, version
  202607), which have a retirement date of 2027-01-12.

## 2. Sea ice concentration

- **Product:** `SEAICE_GLO_SEAICE_L4_REP_OBSERVATIONS_011_009`, Global
  Ocean Sea Ice Concentration CDRs and ICDRs from PMW data (OSI SAF)
- **DOI:** 10.48670/moi-00136

Each family is a climate data record (CDR) continued by an interim climate
data record (ICDR). All datasets are daily and are aggregated to monthly in
this project. Only northern hemisphere datasets are used, part `default`.

**Main: SMMR, SSM/I and SSMIS family (OSI-450-a1 + OSI-430-a)**

| Dataset | Record | Version | Time coverage |
|---|---|---|---|
| `OSISAF-GLO-SEAICE_CONC_TIMESERIES-NH-LA-OBS` | CDR | 202003 | 1978-10-25 .. 2020-12-31 |
| `OSISAF-GLO-SEAICE_CONC_CONT_TIMESERIES-NH-LA-OBS` | ICDR | 202003 | 2021-01-01 .. 2025-09-29 |

**Sensitivity check: AMSR-E and AMSR2 family (OSI-458 + OSI-438)**

| Dataset | Record | Version | Time coverage |
|---|---|---|---|
| `osisaf_obs-si_glo_phy_sic-north_my_amsr_cdr_P1D-m` | CDR | 202603 | 2002-06-01 .. 2020-12-31 |
| `osisaf_obs-si_glo_phy_sic-north_my_amsr_icdr_P1D-m` | ICDR | 202603 | 2021-01-01 .. 2026-12-07 |

None of these datasets has a retirement date.

Variables, identical in all four datasets:

| Variable | CF standard name | Catalogue unit | Use |
|---|---|---|---|
| `ice_conc` | `sea_ice_area_fraction` | `%` | Main SIC variable |
| `total_standard_uncertainty` | `sea_ice_area_fraction standard_error` | `%` | Stated uncertainty |
| `status_flag` | `sea_ice_area_fraction status_flag` | none | Per-pixel status, for quality masking |

The datasets also contain `algorithm_standard_uncertainty`,
`smearing_standard_uncertainty` and `raw_ice_conc_values`, which are not
used.

### Why this family is the main source

- It covers the whole multi-year SSS series (1993-01 to 2025-05) with a
  single family of sensors.
- The AMSR family starts in 2002-06; using it as the main source would drop
  the first nine and a half years of the SSS series.
- The AMSR family is used only on the period both cover, to show whether a
  result depends on the choice of SIC record.

### Consequences

- With the main sources, the common SSS and SIC period is 1993-01 to
  2025-05, limited by the multi-year SSS series. The core analysis period
  (2010–2024) is fully covered.
- The CDR to ICDR change on 2021-01-01 falls inside the core period. The
  continuity of the series across it has to be checked.
- The main SIC record ends on 2025-09-29; the product description states
  that OSI-450 and OSI-430 are frozen from April 2026. Extending the
  analysis past 2025-09 would need the AMSR ICDR, so that is decided only
  if the 2025–2026 update is carried out.

## 3. 3D salinity (optional, H4)

- **Product:** `ARCTIC_MULTIYEAR_PHY_002_003`, Arctic Ocean Physics
  Reanalysis
- **DOI:** 10.48670/moi-00007

| Dataset | Version | Parts | Time coverage | Retirement |
|---|---|---|---|---|
| `cmems_mod_arc_phy_my_topaz4_P1M` | 202506 | default, originalGrid | 1991-01-01 .. 2026-08-01 | none |

The dataset contains the salinity variable `so` (catalogue unit `1e-3`).
The part `default` is used: a regular 0.125° grid, bilinearly regridded by
the producer from the 12.5 km model grid.

Checked 2026-12-25 on the Beaufort box, 2003-01 to 2024-12 (264 months),
with `uv run python -m arctic_proj.freshwater.topaz`, over the 23 181 columns deeper
than 300 m in the model's own bathymetry (`model_depth`):

- 40 fixed depth levels, 0 to 4000 m;
- every column has a profile every month, without missing levels between
  the surface and its deepest valid level;
- salinity reaches 34.8 over 90.9 % to 95.1 % of the area, depending on
  the month; the other columns end before reaching it;
- it drops below 34.8 again further down over at most 0.13 % of the area;
- the yearly mean depth of the 34.8 level lies between 496 m and 579 m.

The vertical coverage therefore allows a freshwater content relative to
34.8, once a rule for columns that never reach it is fixed in the protocol.
These are model fields, not observations; the depth of the 34.8 level has
not been compared with measurements here.

## 4. Bathymetry

Added 2026-12-24, for the 300 m mask of the Beaufort Gyre Region
(protocol section 5).

- **Product:** `GLOBAL_MULTIYEAR_PHY_001_030`, static fields of the GLORYS12
  global ocean reanalysis

| Dataset | Version | Part | Time coverage |
|---|---|---|---|
| `cmems_mod_glo_phy_my_0.083deg_static` | 202311 | bathy | static (no time axis) |

| Variable | CF standard name | Unit | Use |
|---|---|---|---|
| `deptho` | `sea_floor_depth_below_geoid` | `m` | Sea floor depth, positive down; NaN on land |

The grid is 1/12° (about 0.083°), finer than the SSS (0.125°) and SIC
(0.2° and coarser) grids. In the Beaufort box (70–81°N, 130–170°W) it has
133 × 481 cells; 51 819 of the 62 380 ocean cells are deeper than 300 m
(cell counts, not areas).

This is a model bathymetry, smoothed to the reanalysis grid. It is chosen
because it comes from the same catalogue and download code as the other
sources and its resolution is finer than every analysis grid. A dedicated
Arctic compilation such as IBCAO would resolve shelf breaks and ridges
more precisely; if the region mask turns out to be sensitive to the
300 m isobath, that comparison is worth making.

## 5. External sources

Not part of the Copernicus catalogue. Checked 2026-12-25 with
`uv run python -m arctic_proj.freshwater.benchmarks`.

**WHOI Beaufort Gyre Observing System, gridded freshwater content**

- **Page:** https://www2.whoi.edu/site/beaufortgyre/data/freshwater-content-gridded-data/
- **File:** NetCDF linked on that page, 157 627 bytes, without a version
  number; its SHA-256 is recorded in `benchmarks.py`, and a changed file is
  refused
- **Period:** yearly, 2003 to 2023, from CTD, XCTD and UCTD profiles taken
  between July and October
- **Method:** optimal interpolation on a 50 km grid (Proshutinsky et al.
  2009), relative to S = 34.8, where the sea floor is deeper than 300 m
- **Area:** 409 cells of 2500 km², 1.02 million km²

| Variable | Unit | Use |
|---|---|---|
| `fwc_total` | 1000 km³ | Yearly regional volume |
| `fwc` | m | Checked against `fwc_total` |
| `error` | m | Interpolation error per cell; not used |

Points to note:

- The page describes the region as 70–80°N, while Timmermans et al. (2025)
  use 70–81°N, as this project does. Cell centres in the file reach 80.5°N.
- The file has no uncertainty for the yearly totals, although the page says
  it does.
- Values differ slightly between releases: 2016 is 23 162 km³ in this file
  and 22 900 ± 1 700 km³ in Timmermans et al. (2025).

## Citation

The final report cites each product by DOI, dataset ID, version, period
used and access date.
