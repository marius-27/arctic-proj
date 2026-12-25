# Sea ice and surface salinity in the Beaufort Gyre: report

All numbers come from this repository's code and follow the
[research protocol](research-protocol.md). Tables are written to
`data/processed/` and figures to [figures](figures/README.md).

## Summary

- **Main result: no robust association in the core period.** In 2010–2024,
  none of the six predefined tests links surface salinity (SSS) and sea ice
  concentration (SIC) robustly. For September the correlation is −0.24
  (15 years, adjusted p = 1.0).
- **Over 1993–2024 there is a negative September association**, −0.58
  (29 years, adjusted p = 0.036): less ice goes with saltier surface water.
  It does not survive a linear trend term, stricter ice masks or a shorter
  period, so it is not presented as an established relationship.
- **Masking decides much of the answer.** The correlation goes from −0.70 to
  −0.31 depending on how much water near the ice is kept.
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
| SSS | Copernicus Marine multi-observation analysis, monthly, 1/8° |
| Sea ice | OSI SAF record from SMMR/SSM/I/SSMIS, daily; AMSR record as a check |
| 3D salinity | TOPAZ reanalysis, monthly, 40 levels, 2003–2024 |
| Reference FWC | WHOI Beaufort Gyre Observing System, yearly, 2003–2023 |

Dataset identifiers, versions and access dates are in
[data-provenance.md](data-provenance.md).

1. **Region.** 70–81°N, 130–170°W, sea floor deeper than 300 m, on a common
   grid of 0.25° × 1° ([map](figures/map_region.png)).
2. **Ice mask.** Monthly SSS is kept only where monthly mean SIC ≤ 15 %. A
   month counts only if this leaves at least 10 % of the region.
3. **Anomalies.** Area-weighted regional means minus the 2010–2024 mean of
   the same calendar month.
4. **Tests.** September SSS against SIC of September, August, July and June
   (lags 0–3); August and October SSS against SIC of the same month.
5. **Robustness.** A result is *robust* only if its p-value, corrected for
   autocorrelation and for six tests (Holm), is below 0.05 **and** the block
   bootstrap interval widened for six tests excludes zero.
6. **FWC.** Integral of (34.8 − S)/34.8 from the surface to the depth where
   salinity S reaches 34.8, or to the deepest valid level.

Rules were committed before the results they govern, with one exception.
The protocol names 2010–2024 as the core period, but the first tests used
all years from 1993. The split by period was added after those results were
known. It uses the period set in the protocol, and both are reported.

## 3. Results

### 3.1 What can be observed

Usable regional SSS exists only for August to October; winter and most of
the melt season are not observed. September coverage ranges from 0.1 % of
the region (1996) to 81.6 % (2012)
([coverage](figures/diagnostic_coverage.png)).

| 2010–2024 mean | August | September | October |
|---|---|---|---|
| SSS in ice-free water | 24.99 | 25.65 | 26.53 |
| Valid years | 13 | 15 | 7 |
| SIC, whole region (%) | 37.8 | 33.1 | 64.2 |

Ice-free surface water is freshest in the south-east of the region and
saltiest in the west ([map](figures/map_sss_climatology.png)).

### 3.2 Association between SSS and sea ice

September SSS against September SIC, main configuration:

| Period or check | Years | Pearson r | Adjusted p | Robust |
|---|---|---|---|---|
| **Core period, 2010–2024** | 15 | −0.24 | 1.00 | no |
| All years, 1993–2024 | 29 | −0.58 | 0.036 | yes |
| Before the core period, 1993–2009 | 14 | −0.60 | 0.12 | no |
| 2002–2024, days shared with AMSR | 23 | −0.40 | 0.56 | no |
| 2002–2024, AMSR ice record | 23 | −0.41 | 0.53 | no |

- **Core period.** No test is robust in any of the 12 combinations of ice
  rule and coverage threshold.
- **All years.** The slope is −0.026 salinity units per percentage point of
  ice. Spearman gives the same correlation (−0.58, p = 0.027), but its wide
  interval includes zero, so it is not robust.
- **Trend.** With a linear trend the slope falls to −0.008 (p = 1.0), while
  SSS rises by 0.59 per decade (p = 0.001). The raw association mostly
  reflects two series that both changed over the period.
- **Other tests.** No other lag or month is robust in the main
  configuration ([lags](figures/diagnostic_lags.png)). October rests on
  9 years.
- **Ice record.** Both records give the same verdict in all 288 tests, but
  nothing is robust in that shorter period with either. The sign differs in
  14 tests, all with estimates close to zero.

### 3.3 Sensitivity to the ice mask

September, lag 0, all years ([figure](figures/diagnostic_sensitivity.png)):

| Ice rule | Coverage ≥ 5 % | ≥ 10 % | ≥ 20 % |
|---|---|---|---|
| Monthly mean ≤ 30 % | −0.70 (robust) | −0.70 (robust) | −0.64 (robust) |
| Monthly mean ≤ 15 % | −0.61 (robust) | −0.58 (robust) | −0.33 |
| Monthly mean ≤ 5 % | −0.51 | −0.41 | −0.23 |
| Daily maximum ≤ 15 % | −0.49 | −0.31 | −0.19 |

The association is strongest when the most water near the ice is kept.
That is where satellite salinity is least reliable (see
[sss-limitations.md](sss-limitations.md)).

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

## 4. Verdict on the hypotheses

| Hypothesis | Verdict | Reason |
|---|---|---|
| **H1.** SIC and SSS anomalies are associated in some areas and months | Not supported in the core period; raw association only over 1993–2024 | Robust in September for all years, not in 2010–2024 or with a trend. Only regional means were tested, not separate areas |
| **H2.** The association changes with season, distance to the ice edge and lag | Not established | Estimates differ between lags and months, but the differences themselves were not tested. Distance to the ice edge was not analysed |
| **H3.** Associations may change after excluding ice-contaminated pixels and poorly covered months | Supported | The September result gains or loses robustness with the ice rule and coverage threshold |
| **H4 (optional).** A 3D product allows computing FWC and a conceptual comparison | Supported | FWC was computed from full profiles; TOPAZ is lower than WHOI |

## 5. What would prove these findings wrong

| Finding | It would be contradicted by |
|---|---|
| No robust association in 2010–2024 | A robust result with the same rules after more years are added, or with independent in situ salinity |
| The 1993–2024 association mostly reflects a shared trend | A SIC slope that stays robust with the trend term in a longer series |
| The association depends on water near the ice | A similar correlation under all four ice rules with more accurate salinity near the ice |
| TOPAZ underestimates FWC | A revised WHOI series, or another profile-based estimate, at or below TOPAZ in most years |

## 6. Reproducing the results

After setting up access as in [data-access.md](data-access.md):

```
uv sync
uv run python -m arctic_proj.download sss sea-ice sea-ice-amsr bathymetry topaz
```

Then run these modules in order with `uv run python -m arctic_proj.<name>`:
`grid`, `masking`, `coverage`, `seasonal`, `climatology`, `anomalies`,
`association`, `regression`, `bootstrap`, `periods`, `sic_sensitivity`,
`topaz`, `fwc`, `benchmarks`, `comparison`, `figures`.

## References

Data products and versions are listed in
[data-provenance.md](data-provenance.md), methods references in the
[protocol](research-protocol.md#references).

- Timmermans et al. (2025). Introduction to the Special Collection on the
  Arctic Ocean's Changing Beaufort Gyre. https://doi.org/10.1029/2025JC023013
- Proshutinsky et al. (2009). Beaufort Gyre freshwater reservoir: State and
  variability from observations. https://doi.org/10.1029/2008JC005104
