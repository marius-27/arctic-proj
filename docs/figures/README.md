# Figures

Written by `uv run python -m arctic_proj.plots.figures` as PNG (300 dpi) and PDF.
Do not edit them by hand: change the code and export again. They show
aggregated results only. "Main configuration" means monthly mean sea ice
concentration ≤ 15 % and valid salinity over at least 10 % of the region.

## map_region

Sea floor depth and the study region: 70–81°N, 130–170°W, where more than
half of a 0.25° × 1° cell is deeper than 300 m. Source: GLORYS12 static
bathymetry.

## map_sss_climatology

Top: mean surface salinity in ice-free water, 2010–2021, for the three
months with a usable regional climatology. Bottom: number of valid years in
each cell. Salinity is drawn only where at least five years are valid; grey
areas are not estimated. Colours below 22 share the lightest step.

## diagnostic_lags

The six predefined tests between yearly anomalies, main configuration.
Left: Pearson correlation. Right: regression slope of salinity on sea ice,
without and with a linear trend. Thick bars are 95 % moving-block bootstrap
intervals, thin bars the intervals widened for six tests. A filled marker
means robust: Holm-adjusted p below 0.05 and the wide interval excluding
zero. No test is robust. An interval that leaves the slope axis is marked
with its end value. Spearman correlations are not drawn; for September at
lag 0 the value is −0.53, also not robust. Years 1993–2021.

## diagnostic_sensitivity

The September, lag 0 correlation for every ice rule and minimum coverage,
with the same markers and intervals. The stricter the ice rule, the less
water near the ice is kept. Years 1993–2021.

## diagnostic_coverage

Share of the region with valid, ice-free salinity in each year. Years below
the 10 % minimum are not used in the tests.

## fwc_topaz_whoi

July–October freshwater volume relative to salinity 34.8. TOPAZ is a model
reanalysis; WHOI is an interpolation of hydrographic profiles, whose file
gives no uncertainty for the yearly totals. Published values are from
Timmermans et al. (2025); the horizontal bar marks their most recent
five-year period, read as 2020–2024. Freshwater content is not comparable
with surface salinity.
