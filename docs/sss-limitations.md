# Limits of satellite sea surface salinity in the Beaufort Gyre

What the surface salinity (SSS) used here can and cannot show. Statements
from the literature carry a reference; numbers marked *this project* come
from the tables in `data/processed/` (main configuration unless stated:
monthly mean sea ice concentration ≤ 15 %, coverage ≥ 10 %).

## 1. The product is an analysis, not a satellite image

The SSS product (`MULTIOBS_GLO_PHY_S_SURFACE_MYNRT_015_013`) is a gap-free
Level-4 analysis. It combines SMOS and SMAP salinity, in situ salinity and
satellite sea surface temperature by optimal interpolation [1]. Four
consequences:

- **A value is not an observation.** The field is complete even under full
  ice cover, where L-band satellites cannot see the ocean. *This project:*
  the mean stated error is 0.30 in the excluded samples, which are mostly
  ice-covered, and 0.60 in the retained open water. A low stated error is
  therefore not evidence of a good value here.
- **The inputs change over time.** SMOS data start in 2010 and SMAP data in
  2015; earlier years rest on other information. A step or trend across
  those years may come from the observing system.
- **The series breaks at the end of 2021.** *This project:* the September
  mean of the whole region, before ice masking, is 26.1–26.6 in every year
  from 1993 to 2021 and 27.3–27.5 in 2022–2024. From 2022 the winter fields
  are nearly identical every year, at another level than before. This
  suggests a change of the product's background field, not of the ocean, but
  the cause is not confirmed. The step is in the original file. Salinity
  after October 2021 is therefore not used.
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
is seen. *This project*, mean share of the region with valid SSS, by month, 1993–2021:

| Ice rule | Jun | Jul | Aug | Sep | Oct | Nov–May |
|---|---|---|---|---|---|---|
| Monthly mean ≤ 15 % (main) | 1.0 % | 4.2 % | 20.1 % | 32.6 % | 8.1 % | at most 0.1 % |
| Monthly mean ≤ 5 % | 0.5 % | 2.6 % | 12.9 % | 27.0 % | 5.1 % | below 0.1 % |
| Monthly mean ≤ 30 % | 1.9 % | 6.6 % | 29.7 % | 38.9 % | 13.4 % | at most 0.2 % |
| Daily maximum ≤ 15 % | 0.4 % | 2.1 % | 9.1 % | 23.3 % | 3.6 % | below 0.1 % |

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
  configuration is −0.54 for 1993–2021 (26 years) and −0.10 in the core
  period 2010–2021 (12 years), not robust in either. It depends on the
  sample: with the looser ice rule (mean ≤ 30 %) it is −0.71 and robust, with
  stricter rules at coverage ≥ 10 % it is −0.31 (mean ≤ 5 %) and −0.18 (daily
  maximum ≤ 15 %). So the more water near the ice is kept, the stronger the
  association.
- **SSS trend.** The September anomaly changes by 0.026 per year over
  2003–2021 (p = 0.25) and by 0.000 over 2003–2016 (p = 0.99): no significant
  trend. An earlier version of this project found +0.063 per year to 2023
  (p = 0.025); that came from the break in the product.
- **SSS and freshwater content.** SSS describes the surface in the ice-free
  part of the region in September, and freshwater content the water column
  down to S = 34.8 over the whole region. One cannot be inferred from the
  other.

## 5. Not tested here

- The effect of distance to the coast and to the ice edge. The ice rule acts
  on monthly means in each cell, so a retained cell can still lie within a
  footprint of ice.
- The error of the monthly analysis against independent in situ salinity in
  the Beaufort Gyre.
- Whether the start of SMOS or SMAP data causes a smaller step. The check
  used here detects only changes above 0.5 in three consecutive months.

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
