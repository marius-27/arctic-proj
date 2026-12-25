# Limits of satellite sea surface salinity in the Beaufort Gyre

What the surface salinity (SSS) used here can and cannot show. Statements
from the literature carry a reference; numbers marked *this project* come
from the tables in `data/processed/` (main configuration unless stated:
monthly mean sea ice concentration ≤ 15 %, coverage ≥ 10 %).

## 1. The product is an analysis, not a satellite image

The SSS product (`MULTIOBS_GLO_PHY_S_SURFACE_MYNRT_015_013`) is a gap-free
Level-4 analysis. It combines SMOS and SMAP salinity, in situ salinity and
satellite sea surface temperature by optimal interpolation [1]. Three
consequences:

- **A value is not an observation.** The field is complete even under full
  ice cover, where L-band satellites cannot see the ocean. *This project:*
  the mean stated error is 0.30 in the excluded samples, which are mostly
  ice-covered, and 0.57 in the retained open water. A low stated error is
  therefore not evidence of a good value here.
- **The inputs change over time.** SMOS data start in 2010 and SMAP data in
  2015; earlier years rest on other information. A step or trend across
  those years may come from the observing system.
- **The grid is finer than the measurement.** The product is on a 1/8°
  grid, while satellite footprints are about 40–100 km [2]. The common grid
  of this project adds no resolution either.

## 2. Measurement limits in cold, icy water

Measuring salinity from space relies on microwave emission at L-band. In
polar waters [2]:

- the signal is less sensitive to salinity when the water is cold;
- land and sea ice contaminate the large footprint;
- few in situ measurements exist to check the result.

Houndegnonto et al. (2025) [2] compared satellite SSS with in situ data
from the SASSIE campaign in the Beaufort Sea, autumn 2022:

| | SMOS (LOCEAN) | SMAP (JPL) |
|---|---|---|
| Correlation with in situ | 0.66 | 0.78 |
| Mean difference, satellite − in situ (g/kg) | −1.04 ± 1.46 | −0.48 ± 1.79 |
| RMSD (g/kg) | 1.79 | 1.85 |
| RMSD within 150 km of the ice edge (g/kg) | below 2.5 | above 4 |

Below 1.5 °C, the RMSD of both was about 1–4 g/kg. These figures describe
individual satellite products in one season, **not** the monthly analysis
used here; they indicate the difficulty of the region, not the error of our
values.

Part of the difference is real: satellites sense the top few centimetres,
in situ instruments often sample metres below. Where meltwater forms a thin
fresh layer, both can be right [2].

## 3. What is left after ice masking

Removing ice-contaminated samples is necessary, but it decides which water
is seen. *This project*, mean share of the region with valid SSS, by month:

| Ice rule | Jun | Jul | Aug | Sep | Oct | Nov–May |
|---|---|---|---|---|---|---|
| Monthly mean ≤ 15 % (main) | 0.9 % | 4.1 % | 21.5 % | 34.9 % | 9.5 % | below 0.1 % |
| Monthly mean ≤ 5 % | 0.4 % | 2.6 % | 13.7 % | 29.2 % | 6.0 % | below 0.1 % |
| Monthly mean ≤ 30 % | 1.7 % | 6.5 % | 31.6 % | 41.3 % | 15.2 % | at most 0.2 % |
| Daily maximum ≤ 15 % | 0.3 % | 2.0 % | 9.7 % | 25.5 % | 4.0 % | below 0.1 % |

- **No annual cycle.** The data describe August to October, mainly
  September. Winter and most of the melt season are not observed.
- **The sample changes from year to year.** September coverage ranges from
  0.1 % (1996) to 81.6 % (2012). In a heavy-ice year the regional mean
  describes a narrow strip of open water; in a light-ice year, most of the
  gyre.
- **Coverage depends on sea ice**, the variable SSS is compared with. Part
  of any SSS–ice association can come from *where* salinity was sampled
  rather than from how it changed.

## 4. Consequences for the results of this project

- **September SSS–ice association.** The correlation in the main
  configuration is −0.58 (29 years, Holm-adjusted p = 0.036). It depends on
  the sample: with coverage ≥ 20 % it is −0.33 and not significant, and with
  the stricter ice rules at coverage ≥ 10 % it is −0.41 (mean ≤ 5 %) and
  −0.31 (daily maximum ≤ 15 %), neither significant. With the looser rule
  (mean ≤ 30 %) it is stronger, −0.70, and significant. So the more water
  near the ice is kept, the stronger the association. In the main
  configuration it is also not significant once a linear trend is included,
  and in the core period 2010–2024 it is only −0.24 (15 years).
- **SSS trend.** The September anomaly rises by 0.063 per year over
  2003–2023 (p = 0.025, not corrected for multiple tests) and shows no trend
  over 2003–2016. The longer period spans the arrival of SMOS and SMAP and
  large changes in coverage, so it is not read as a physical salinification.
- **SSS and freshwater content.** Over 2003–2023 surface salinity and
  freshwater content both have positive slopes, although only the SSS one
  is significant. This is not a contradiction: SSS describes the surface in
  the ice-free part of the region in September, and freshwater content the
  water column down to S = 34.8 over the whole region. One cannot be
  inferred from the other.

## 5. Not tested here

- The effect of distance to the coast and to the ice edge. The ice rule acts
  on monthly means in each cell, so a retained cell can still lie within a
  footprint of ice.
- The error of the monthly analysis against independent in situ salinity in
  the Beaufort Gyre.
- Whether the change of satellites causes a step in the series.

## References

1. Copernicus Marine, Multi Observation Global Ocean Sea Surface Salinity
   and Sea Surface Density, product description,
   https://doi.org/10.48670/moi-00051 (read 2026-12-25). Method: Droghei,
   Buongiorno Nardelli and Santoleri (2018), Frontiers in Marine Science, 5,
   https://doi.org/10.3389/fmars.2018.00084
2. Houndegnonto, O. J., Fournier, S., Fenty, I. G., Steele, M. and Pacini, A.
   (2025). Comparison between SMOS and SMAP Sea Surface Salinity and SASSIE
   In Situ Measurements in the Arctic Ocean. Journal of Atmospheric and
   Oceanic Technology, 42.
   https://journals.ametsoc.org/view/journals/atot/42/8/JTECH-D-24-0053.1.xml
