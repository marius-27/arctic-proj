# Research protocol: sea ice and surface salinity in the Beaufort Gyre

Status: pre-analysis protocol. No project results have been computed.
Numbers quoted below are published results attributed to their authors,
not outputs of this project.

This document fixes the question, hypotheses, data, methods and
interpretation rules **before** any data is analysed. Parameters that can
only be set after inspecting data coverage are listed as *to be decided*
together with the rule that will decide them. Any later change to this
protocol is made in a separate commit that states the reason.

## 1. Research question

In the Beaufort Gyre region, how does sea surface salinity (SSS) vary with
sea ice concentration (SIC) and seasonal ice retreat? Do these associations
remain after controlling for seasonality, spatial coverage and observation
quality?

## 2. Hypotheses

- **H1.** In some areas and months, SIC anomalies are associated with SSS
  anomalies. The sign and strength of the association are open questions
  to be tested, not assumed.
- **H2.** The association changes with season, with position relative to
  the ice edge and with the chosen time lag.
- **H3.** Apparent associations may change after excluding ice-contaminated
  pixels and months with poor coverage.
- **H4 (optional).** A 3D salinity product allows computing freshwater
  content (FWC) and a conceptual comparison with hydrographic literature,
  without any guarantee of reproducing the same values.

A positive, negative or non-significant association are all acceptable
outcomes, provided the analysis is sound.

## 3. SSS versus freshwater content

- **SSS** is a property of the surface layer, usually expressed on the
  practical salinity scale.
- **FWC** is a volume (km³), obtained by integrating over depth and area
  relative to a reference salinity.

SSS values are never compared numerically with FWC values. FWC is computed
only from full vertical profiles (H4), never from a single surface layer.

## 4. Data sources

All Copernicus datasets are identified by product ID, dataset ID and
version, with their valid period stated explicitly. The identifiers below
were checked against the Copernicus Marine catalogue on 2026-12-24; versions,
time coverage and variables are recorded in
[data-provenance.md](data-provenance.md).

| Role | Product / dataset | Use |
|---|---|---|
| Main SSS | `MULTIOBS_GLO_PHY_S_SURFACE_MYNRT_015_013` / `cmems_obs-mob_glo_phy-sss_my_multi_P1M-m` | Monthly multi-year series |
| SSS update | same product / `cmems_obs-mob_glo_phy-sss_nrt_multi_P1M-m` | Near-real-time months; overlap with the multi-year series is compared, not blindly merged |
| Main sea ice | `SEAICE_GLO_SEAICE_L4_REP_OBSERVATIONS_011_009`, northern hemisphere SMMR/SSM/I/SSMIS record (OSI-450-a1 + OSI-430-a) | Daily SIC aggregated to monthly; used for masking and seasonal retreat |
| Sea ice sensitivity | same product, northern hemisphere AMSR record (OSI-458 + OSI-438) | Repeats the SIC analyses on the common period to test dependence on the SIC record |
| 3D salinity (optional) | `ARCTIC_MULTIYEAR_PHY_002_003` / `cmems_mod_arc_phy_my_topaz4_P1M` | FWC extension, only if salinity on depth levels is confirmed |
| Bathymetry | `GLOBAL_MULTIYEAR_PHY_001_030` / `cmems_mod_glo_phy_my_0.083deg_static`, part `bathy` | Sea floor depth for the 300 m region mask |
| External validation | WHOI Beaufort Gyre Observing System gridded FWC | Independent comparison; not Copernicus |

Raw data and credentials are never committed. Only metadata,
configuration and aggregated results are versioned.

## 5. Study domain and periods

- **Region:** Beaufort Gyre Region (BGR), approximately 70–81°N,
  130–170°W, restricted to basins deeper than 300 m, following
  Timmermans et al. (2025).
- **Development subregion:** 72–78°N, 145–160°W, used only to build and
  test the pipeline. Final maps and statistics use the documented BGR mask.
- **Core surface analysis:** 2010–2021, SSS until October 2021 (changed
  2026-12-25 from 2010–2024 because of a break in the SSS product, see
  section 8).
- **2025–2026 update:** included only after checking continuity between
  the multi-year and near-real-time series.
- **FWC benchmark (optional):** 2003–2024, if compatible 3D data exist.
- **Satellite era:** the multi-observation SSS series starts before the
  satellite salinity missions (SMOS from 2009, SMAP from 2015). Analyses
  are labelled by period so multi-observation and satellite-era results are
  not mixed.

## 6. Methods

1. Fix the region, seasons, variables, periods and validity rules before
   analysis, as named constants in the versioned code (for example
   `masking.py`, `grid.py`, `seasonal.py`), each covered by tests.
2. Download SSS and SIC separately. For each product, record source,
   resolution, coverage, units and stated uncertainty.
3. Bring variables onto a common grid without presenting interpolation as
   added resolution. Original data are kept.
4. Build two cohorts:
   - (a) valid open-water pixels for SSS;
   - (b) the fixed BGR area for sea ice context.

   The fraction of available SSS data is reported.
5. Compute area-weighted regional means, monthly climatologies and
   anomalies for SSS and SIC.
6. Test Pearson and Spearman correlations and regressions with seasonal
   and temporal terms. Lags of 0–3 months are explored only on predefined
   windows.
7. Assess robustness with bootstrap by year or block, control of temporal
   autocorrelation, per-season analyses and sensitivity to ice-mask
   thresholds.
8. Optional FWC: integrate vertical profiles relative to
   S<sub>ref</sub> = 34.8, checking reference depth, density, bathymetry
   and units.

## 7. Metrics

- **SSS anomaly:** SSS′(t, m) = SSS(t, m) − climatology of month m.
- **SIC anomaly:** SIC′(t, m) = SIC(t, m) − climatology of month m.
- **Spatial means** are weighted by true cell area. The number of valid
  cells is reported for every month.
- **Seasonal retreat** may also be defined as the date SIC first drops
  below an explicitly stated threshold.
- **FWC per column (optional):**
  FWC = ∫ (S<sub>ref</sub> − S(z)) / S<sub>ref</sub> dz, integrated down to
  the depth where S(z) reaches S<sub>ref</sub>. Regional volume =
  ∫ FWC(x, y) dA.

## 8. Parameters fixed before interpretation

These are set and committed before any association result is interpreted.

| Parameter | Status | Decision rule |
|---|---|---|
| Climatology reference period | 2010–2021 for SSS and SIC, at least 5 valid years per calendar month (fixed 2026-12-24 as 2010–2024, changed 2026-12-25, see "SSS record end") | Original reason for 2010–2024: Chosen after checking valid SSS coverage: the core period, entirely in the satellite salinity era; 2011–2020 would leave only 10 years (Sep 10, Aug 9, Oct 5). No anomaly for months below 5 years |
| Ice threshold for SSS masking | Monthly mean OSI SAF SIC ≤ 15 % (fixed 2026-12-24) | A monthly SSS sample is kept only if this holds in its cell; results also reported for ≤ 5 %, ≤ 30 % and daily maximum ≤ 15 % |
| Common grid | 0.25° latitude × 1° longitude (fixed 2026-12-24) | Not finer than the ~25 km native SIC resolution; edges on SSS cell edges; conservative regridding |
| Region mask on the common grid | More than 50 % of cell area deeper than 300 m (fixed 2026-12-24) | Majority rule on the GLORYS12 static bathymetry |
| Minimum valid coverage per month | 10 % of the region's area (fixed 2026-12-24) | Share of the region with valid, ice-free SSS; set from the coverage tables before any association test; results also reported for 5 % and 20 % |
| Seasons | Winter Jan–Apr, melt May–Jul, open water Aug–Sep, freeze-up Oct–Dec (fixed 2026-12-24) | Follow the sea ice cycle; never cross a year boundary; a seasonal value records how many valid months it rests on |
| Lags and test windows | 0–3 months on predefined windows only (fixed 2026-12-24) | Main: September SSS anomaly vs SIC anomaly of September, August, July and June of the same year (lags 0–3). Secondary: August and October SSS vs SIC of the same month (lag 0). Six tests in all; no other window is tested as a hypothesis |
| Autocorrelation control | Effective sample size and moving-block bootstrap (fixed 2026-12-24) | p-values from a t-test with N<sub>eff</sub> − 2 degrees of freedom, N<sub>eff</sub> = N (1 − r<sub>1</sub>r<sub>2</sub>) / (1 + r<sub>1</sub>r<sub>2</sub>) (Bretherton et al. 1999), r<sub>1</sub>, r<sub>2</sub> the lag-1 autocorrelations of the two series between consecutive valid years, a negative product set to 0. Confidence intervals from a moving-block bootstrap over years (blocks of 3 years). The more conservative of the two is reported |
| Multiple comparisons | Holm–Bonferroni over the six tests, α = 0.05 (fixed 2026-12-24) | Applied per method (Pearson, Spearman) to the effective-N p-values |
| Main configuration | Ice rule monthly mean SIC ≤ 15 %, coverage ≥ 10 % (fixed 2026-12-24) | The other ice rules and coverage thresholds are sensitivity analyses (H3), reported alongside but not used to choose a result |
| SSS record end | The SSS analysis ends in October 2021. This applies to the climatology, anomalies, the six tests, the periods (1993–2021, 2010–2021, 1993–2009), the sea ice record comparison, the sampling check, SSS trends and SSS figures (fixed 2026-12-25) | **Set after the results to 2024 were known**, because the product is not continuous. The mean SSS of the whole region, before ice masking, never changed by more than 0.41 between the same months of consecutive years up to October 2021. It then changed by 1.0–1.4 in every month from January to May 2022 and by 1.1 in September 2022. From 2022 the winter fields are nearly identical every year, at another level. The step is in the original file; its cause is not confirmed. Continuity rule, checked by the code: a break is a change above 0.5 in at least three consecutive months. The first such month is December 2021; November 2021 is also left out because its change (0.29) is more than twice the largest earlier one for November (0.13). Smaller breaks, for example when SMOS data begin, would not be detected. All other rules stay the same. Results to 2024 are reported as superseded, next to the new ones, and are not used for a verdict. When this was fixed, one new result had been seen: the split of the September slope without 2022–2024, still with the old climatology. FWC does not use this product and keeps its period |
| Sea ice record sensitivity | Both SIC records on the same sample: June 2002 to October 2021 (until 2026-12-25: to December 2024), only days on which each covers more than half of the region, only months with at least 20 such days (fixed 2026-12-25) | Set after checking which days the AMSR record holds, before running any test with it. The record is empty between AMSR-E and AMSR2 (5 October 2011 to 23 July 2012), so October 2011 to July 2012 are left out for both; no other month falls below 20 days. Masks, coverage, climatology, anomalies and the six tests are repeated with each record. A result is said to depend on the record if its sign or its robust verdict changes |
| Sampling check of the September result | Each September mean SSS (main configuration) is split into a sampling part, the mean of one fixed salinity field over the cells sampled that year, and a local part, the mean difference from that field over the same cells (fixed 2026-12-25) | Set after the September association and the salinity map were known, before computing either part. The fixed field is the 2010–2021 mean (until 2026-12-25: 2010–2024) of ice-free Septembers in each cell with at least 5 such years; cells without it are left out of all parts and their area is reported. The slopes of the two parts on SIC add up to the observed slope. The 1993–2021 slope (until 2026-12-25: 1993–2024) is called mostly sampling if the sampling part is at least half of it and its 95 % block-bootstrap interval excludes zero. Results for the other periods and with a trend term are reported but do not change this verdict. This is a diagnostic, not a seventh test |
| S<sub>ref</sub> for FWC | 34.8 | Fixed, following the reference literature |
| FWC integration depth | First depth where S(z) reaches S<sub>ref</sub>; otherwise the deepest valid level (fixed 2026-12-25) | Set after checking profile completeness, before any FWC is computed. S is linear between model levels. In 5–9 % of the area the profile ends before reaching S<sub>ref</sub>; leaving those columns out would omit real freshwater, so their contribution is included and also reported separately |
| FWC regional volume | Column FWC on the TOPAZ grid, averaged conservatively onto the common grid, summed over the region mask as FWC × cell area × valid fraction (fixed 2026-12-25) | Same region as the SSS and SIC analyses; no extrapolation to cells without profiles; covered area reported. Computed for every month of 2003–2024; the seasonal window for comparison with published values is fixed before that comparison |
| FWC comparison window | Mean of July–October of each year (fixed 2026-12-25) | The months in which the published hydrographic profiles were taken (Timmermans et al. 2025; WHOI data page). Taken from their method, not from agreement with the values. Monthly and annual TOPAZ volumes had already been computed and seen when this was fixed, but not the July–October means. The annual mean is reported as a sensitivity check |
| FWC comparison statistics | TOPAZ minus WHOI over the common years 2003–2023: mean difference, RMSD, Pearson correlation with and without linear trend; linear trends of both series over 2003–2016 and 2003–2023 (fixed 2026-12-25) | 2003–2016 is the published period of increase. p-values use the effective sample size, as for the association tests. WHOI is the reference, but it is an interpolation of sparse summer profiles, not an error-free truth |
| SSS and FWC trends | September SSS anomaly trend over the same periods, compared with FWC by sign only (fixed 2026-12-25) | SSS and FWC are different quantities (section 3); a different sign is not a mismatch (section 10) |

## 9. Published benchmarks

| Benchmark | Published result | Use in this project |
|---|---|---|
| Beaufort Gyre FWC, 2016 | 22,900 ± 1,700 km³ [1] | FWC benchmark only, never for SSS |
| FWC change 2003–2016 | increase of about 5,000 km³ [1] | Direction check for the optional 3D series |
| FWC, most recent 5 years of 2003–2024 | about 20,100 ± 3,000 km³ [1] | Do not assume FWC rises monotonically |
| Polar satellite SSS | reduced radiometric sensitivity in cold water; contamination near ice and coast [2] | Quality control and masking are results in themselves |
| Independent in situ data | WHOI/BGOS gridded FWC with errors from CTD/XCTD/UCTD profiles [3] | Secondary comparison if the 3D branch is implemented |

## 10. Interpretation rules

- FWC is compared with FWC only for the same region, depths,
  S<sub>ref</sub> and seasonal window.
- A different sign or relationship in SSS is not a physical "mismatch"
  with FWC trends.
- 2025–2026 values are not extrapolated from published articles.
- Robust, adjusted results take priority over raw correlations.
- Associations are not interpreted as causation. Conclusions discuss
  alternative mechanisms: river input, advection, wind and circulation,
  precipitation, freezing and melting.
- Statistical comparisons never use cells without observations or
  ice-contaminated pixels.

## 11. Risks and mitigations

| Risk | Mitigation |
|---|---|
| SSS contamination near ice and coast | Exclude with thresholds and flags; report coverage |
| SSS values under ice come from the product's analysis, not from observations (present under full ice cover, with lower stated error than over open water) | Never used: excluded by the ice threshold; the remaining sample is mostly July–October and its extent varies strongly between years, so coverage is reported with every result |
| Multi-observation SSS from 1993 is not satellite SSS from 1993 | Separate multi-observation analysis from the SMOS (2009+) and SMAP (2015+) periods |
| Mistaking melt for a causal relationship | Regressions with seasonality and lags; discuss wind, rivers and advection |
| FWC derived from a single level | Not allowed: without vertical profiles only SSS is delivered |
| Different resolutions and incomplete sampling | Conservative interpolation where appropriate; area weighting; sensitivity to pixel selection |
| NRT and multi-year series overlap (2024-07 to 2025-05) | Check revisions and differences on the overlap; treat as distinct series if needed |

## References

1. Timmermans et al. (2025). Introduction to the Special Collection on the
   Arctic Ocean's Changing Beaufort Gyre. https://doi.org/10.1029/2025JC023013
2. Comparison between SMOS and SMAP SSS and SASSIE in situ measurements
   (2025). Journal of Atmospheric and Oceanic Technology.
   https://journals.ametsoc.org/view/journals/atot/42/8/JTECH-D-24-0053.1.xml
3. WHOI Beaufort Gyre Exploration Project, gridded freshwater content.
   https://www2.whoi.edu/site/beaufortgyre/data/freshwater-content-gridded-data/
4. Copernicus Marine, Global Sea Surface Salinity and Density,
   DOI 10.48670/moi-00051.
5. Copernicus Marine, Global Sea Ice Concentration (OSI SAF),
   DOI 10.48670/moi-00136.
6. Copernicus Marine, Arctic Ocean Physics Reanalysis,
   DOI 10.48670/moi-00007.
7. Bretherton, C. S., Widmann, M., Dymnikov, V. P., Wallace, J. M. and
   Bladé, I. (1999). The effective number of spatial degrees of freedom of
   a time-varying field. Journal of Climate, 12, 1990–2009.
8. Künsch, H. R. (1989). The jackknife and the bootstrap for general
   stationary observations. Annals of Statistics, 17, 1217–1241.
9. Holm, S. (1979). A simple sequentially rejective multiple test
   procedure. Scandinavian Journal of Statistics, 6, 65–70.

The final report cites each Copernicus product with dataset version,
period and access date.
