# Sea ice and surface salinity in the Beaufort Gyre: report

All numbers come from this repository's code and follow the
[research protocol](research-protocol.md). The result tables are in
[results](results/README.md) and the figures in [figures](figures/README.md).

## Summary

- **Main result: no robust association.** In the main configuration none of
  the six predefined tests links surface salinity (SSS) and sea ice
  concentration (SIC) robustly, in 2010–2021 or in 1993–2021. For September
  the correlation is −0.10 (12 years) and −0.54 (26 years).
- **The longer period is a borderline case.** Its adjusted p-value is 0.049,
  but the interval widened for six tests includes zero, and with a linear
  trend the slope is far from significant.
- **Masking decides much of the answer.** Over 1993–2021 the correlation goes
  from −0.71, robust, to −0.18 as less water near the ice is kept.
- **The salinity product breaks at the end of 2021.** Later salinity is not
  used. Results to 2024, computed before the break was found, are superseded
  (section 3.5).
- **Freshwater content (FWC) is a separate result.** The TOPAZ reanalysis is
  on average 7.2 % below WHOI estimates over 2003–2023 but follows a similar
  course.

A non-robust result is not proof of no association: the series are short.
Nor is an association proof that ice loss changes salinity: rivers, wind,
circulation and sampling are discussed in [limitations.md](limitations.md).

## 1. Question and hypotheses

How does SSS vary with SIC and seasonal ice retreat in the Beaufort Gyre
Region, and does the association remain after controlling for seasonality,
coverage and data quality? The four hypotheses are judged in section 4.

## 2. Data and methods

| Role | Source |
|---|---|
| SSS | Copernicus Marine multi-observation analysis, monthly, 1/8°, used until October 2021 |
| Sea ice | OSI SAF record from SMMR/SSM/I/SSMIS, daily; AMSR record as a check |
| 3D salinity | TOPAZ reanalysis, monthly, 40 levels, 2003–2024 |
| Reference FWC | WHOI Beaufort Gyre Observing System, yearly, 2003–2023 |

Dataset identifiers, versions and access dates are in
[data-provenance.md](data-provenance.md).

1. **Region.** 70–81°N, 130–170°W, sea floor deeper than 300 m, on a common
   grid of 0.25° × 1° ([map](figures/map_region.png)).
2. **Ice mask.** Monthly SSS is kept only where monthly mean SIC ≤ 15 %. A
   month counts only if this leaves at least 10 % of the region.
3. **Anomalies.** Area-weighted regional means minus the 2010–2021 mean of
   the same calendar month.
4. **Tests.** September SSS against SIC of September, August, July and June
   (lags 0–3); August and October SSS against SIC of the same month.
5. **Robustness.** A result is *robust* only if its p-value, corrected for
   autocorrelation and for six tests (Holm), is below 0.05 **and** the block
   bootstrap interval widened for six tests excludes zero.
6. **FWC.** Integral of (34.8 − S)/34.8 from the surface to the depth where
   salinity S reaches 34.8, or to the deepest valid level.

Rules were committed before the results they govern, with these exceptions,
each decided after earlier results were known:

- **Split by period.** The protocol named a core period, but the first tests
  used all years from 1993. Both are now reported.
- **End in October 2021.** Set after the break in the salinity product was
  found. The core period and climatology changed from 2010–2024 to 2010–2021.
- **Sampling check.** Designed after the September result and the salinity
  map were known.

## 3. Results

### 3.1 What can be observed

Usable regional SSS exists only for August to October; winter and most of
the melt season are not observed. September coverage ranges from 0.1 % of
the region (1996) to 81.6 % (2012)
([coverage](figures/diagnostic_coverage.png)).

| 2010–2021 mean | August | September | October |
|---|---|---|---|
| SSS in ice-free water | 24.55 | 25.36 | 26.44 |
| Valid years | 10 | 12 | 5 |
| SIC, whole region (%) | 38.6 | 34.9 | 66.6 |

Ice-free surface water is freshest in the south-east of the region and
saltiest in the west ([map](figures/map_sss_climatology.png)).

### 3.2 Association between SSS and sea ice

September SSS against September SIC, main configuration:

| Period or check | Years | Pearson r | Adjusted p | Robust |
|---|---|---|---|---|
| **Core period, 2010–2021** | 12 | −0.10 | 1.00 | no |
| All years, 1993–2021 | 26 | −0.54 | 0.049 | no |
| Before the core period, 1993–2009 | 14 | −0.60 | 0.12 | no |
| 2002–2021, days shared with AMSR | 20 | −0.30 | 0.99 | no |
| 2002–2021, AMSR ice record | 20 | −0.30 | 1.00 | no |

- **Core period.** No test is robust in any of the 12 combinations of ice
  rule and coverage threshold.
- **All years.** The slope is −0.019 salinity units per percentage point of
  ice. The interval of the correlation widened for six tests is −0.79 to
  +0.05. Spearman gives −0.53 (p = 0.061).
- **Trend.** With a linear trend the slope falls to −0.009 (p = 1.0), while
  SSS rises by 0.40 per decade (p = 0.018, not corrected for multiple tests).
  Much of the raw association may reflect two series that both changed.
- **Other tests.** No other lag or month is robust in the main
  configuration ([lags](figures/diagnostic_lags.png)). October rests on
  7 years.
- **Ice record.** Both records give the same verdict in all 288 tests, but
  nothing is robust in that shorter period with either. The sign differs in
  12 of the 244 tests with an estimate from both, all close to zero.
- **Sampled area.** Less ice also means that other water is measured. Applying
  each year's ice mask to one unchanging salinity field reproduces 91 % of the
  1993–2021 slope, but the 95 % interval of that part includes zero. It is a
  plausible explanation, not an established one.

### 3.3 Sensitivity to the ice mask

September, lag 0, 1993–2021 ([figure](figures/diagnostic_sensitivity.png)):

| Ice rule | Coverage ≥ 5 % | ≥ 10 % | ≥ 20 % |
|---|---|---|---|
| Monthly mean ≤ 30 % | −0.71 (robust) | −0.71 (robust) | −0.68 (robust) |
| Monthly mean ≤ 15 % | −0.56 (robust) | −0.54 | −0.23 |
| Monthly mean ≤ 5 % | −0.43 | −0.31 | −0.10 |
| Daily maximum ≤ 15 % | −0.41 | −0.18 | −0.05 |

The association is strongest when the most water near the ice is kept.
That is where satellite salinity is least reliable (see
[sss-limitations.md](sss-limitations.md)). The protocol fixed the main
configuration in advance, so the robust results with other rules do not
change the verdict.

### 3.4 Freshwater content

July–October volumes ([figure](figures/fwc_topaz_whoi.png)):

| | TOPAZ | Reference |
|---|---|---|
| 2016 (km³) | 20,200 | 22,900 ± 1,700 (Timmermans et al. 2025) |
| 2020–2024 (km³) | 20,273 | 20,100 ± 3,000 (same) |
| Change 2003–2016 (km³) | +3,824 | about +5,000 (same); +6,236 (WHOI file) |
| Mean difference from WHOI, 2003–2023 | −1,531 km³ (−7.2 %) | |

- The two yearly series correlate at 0.93, and at 0.86 without their trends.
  Because they change slowly, this is not significant after correction for
  autocorrelation (p = 0.74 and 0.09).
- Both rise over 2003–2023, by 194 (TOPAZ) and 217 km³ per year (WHOI),
  neither significant after the same correction.
- Agreement in 2020–2024 does not validate TOPAZ, which is otherwise low.

FWC and SSS are different quantities and are not compared numerically.

### 3.5 Superseded results

The mean September SSS of the whole region, before ice masking, was
26.1–26.6 in every year to 2021 and 27.3–27.5 in 2022–2024. The step is in
the original product file; its cause is not confirmed. The results below
include those years and are kept only for transparency:

| Result | To 2024 (superseded) | To 2021 |
|---|---|---|
| September correlation, all years | −0.58, robust | −0.54, not robust |
| September correlation, core period | −0.24, not robust | −0.10, not robust |
| Sampling check | mostly sampling (61 %) | not established (91 %, interval includes zero) |
| September SSS trend from 2003 | +0.063 per year (p = 0.025) | +0.026 per year (p = 0.25) |

## 4. Verdict on the hypotheses

| Hypothesis | Verdict | Reason |
|---|---|---|
| **H1.** SIC and SSS anomalies are associated in some areas and months | Not supported | No robust test in the main configuration in any period. Robust only with looser rules for ice or coverage. Only regional means were tested, not separate areas |
| **H2.** The association changes with season, distance to the ice edge and lag | Not established | Estimates differ between lags and months, but the differences themselves were not tested. Distance to the ice edge was not analysed |
| **H3.** Associations may change after excluding ice-contaminated pixels and poorly covered months | Supported | The September result for 1993–2021 gains or loses robustness with the ice rule and coverage threshold |
| **H4 (optional).** A 3D product allows computing FWC and a conceptual comparison | Supported | FWC was computed from full profiles; TOPAZ is lower than WHOI |

## 5. What would prove these findings wrong

| Finding | It would be contradicted by |
|---|---|
| No robust association in 2010–2021 | A robust result with the same rules after more years are added, or with independent in situ salinity |
| The 1993–2021 association is not robust | A robust result, also with the trend term, in a longer continuous series |
| The product breaks at the end of 2021 | In situ salinity showing a real change of about 1 across the whole region within months |
| The association depends on water near the ice | A similar correlation under all four ice rules with more accurate salinity near the ice |
| TOPAZ underestimates FWC | A revised WHOI series, or another profile-based estimate, at or below TOPAZ in most years |

## 6. Reproducing the results

After setting up access as in [data-access.md](data-access.md):

```
uv sync
uv run python -m arctic_proj.data.download sss sea-ice sea-ice-amsr bathymetry topaz
```

Then run these modules in order with `uv run python -m arctic_proj.<name>`:
`data.grid`, `surface.masking`, `surface.coverage`, `surface.seasonal`,
`surface.climatology`, `surface.anomalies`, `stats.association`,
`stats.regression`, `stats.bootstrap`, `stats.periods`,
`stats.sic_sensitivity`, `stats.sampling`, `freshwater.topaz`,
`freshwater.fwc`, `freshwater.benchmarks`, `freshwater.comparison`,
`plots.figures`.

Finally, `uv run python -m arctic_proj.release publish` copies the tables to
`docs/results/`. The association tests can also be repeated without any
download, from the published anomalies: the test suite does this.

## References

Data products and versions are listed in
[data-provenance.md](data-provenance.md), methods references in the
[protocol](research-protocol.md#references).

- Timmermans et al. (2025). Introduction to the Special Collection on the
  Arctic Ocean's Changing Beaufort Gyre. https://doi.org/10.1029/2025JC023013
- Proshutinsky et al. (2009). Beaufort Gyre freshwater reservoir: State and
  variability from observations. https://doi.org/10.1029/2008JC005104
