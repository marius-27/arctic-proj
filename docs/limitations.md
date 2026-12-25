# Limitations and alternative drivers

This page says what the [results](report.md) cannot show and what else could
explain them. Limits of the salinity product itself are in
[sss-limitations.md](sss-limitations.md). Numbers without a reference come
from this project; numbered references are studies by others, cited from
their abstracts.

**In short:** the project measures associations. It does not separate melt,
rivers, wind, circulation, precipitation and sampling, so no result here is
evidence that sea ice loss *causes* a change in surface salinity (SSS).

## 1. Limitations of the analysis

- **Few years.** The core period has 12 September values. With 12
  independent years, a correlation must reach about ±0.58 for p < 0.05, and
  about ±0.72 when the strictest of the six tests (Holm) applies. Weaker real
  associations would be missed, so "not robust" does not mean "absent".
- **A break in the salinity product.** The product shifts to another level at
  the end of 2021, so later salinity is not used (see
  [sss-limitations.md](sss-limitations.md), section 1). This was found after
  the first results. Smaller breaks could still be present.
- **Late summer only.** Usable SSS exists for August to October. Nothing is
  shown about winter or most of the melt season.
- **One regional mean.** Local changes of opposite sign can cancel. Separate
  areas and distance to the ice edge were not tested.
- **A changing sample.** SSS is averaged over ice-free water only, and that
  area differs every year. Sea ice concentration (SIC) is averaged over the
  whole region. The two do not describe the same water.
- **Shared trends.** Both series changed over 1993–2021. A linear trend term
  removes only the linear part of any shared change.
- **Order of the analysis.** The split by period was added after the
  all-years results were known (see the [report](report.md), section 2).
- **Similar ice records.** The two sea ice records are both passive microwave
  products of the same provider. Their agreement does not exclude an error
  they share, for example over wet or thin ice.
- **Freshwater content from a model.** It comes from the TOPAZ reanalysis,
  which is 7.2 % below WHOI on average. The two are not fully independent if
  the reanalysis used the same profiles; this was not checked.

## 2. The sign of the September association

Melting ice adds nearly fresh water. If local melt dominated, years with less
ice should have *fresher* surface water, a **positive** correlation between
SIC and SSS. The correlation found is **negative** (−0.54 for 1993–2021,
−0.10 for 2010–2021), but not robust in either period.

Simple dilution by melt therefore does not explain it. This does not show
that melt is unimportant: another process may outweigh it, or the sampling
may hide it. Possible reasons for a negative sign:

- **Sampling.** Ice-free water is freshest in the south-east of the region
  and saltiest in the west. If the ice-free area extends into saltier water
  in light-ice years, the mean rises without any local change. Tested by
  splitting each September mean into the effect of the sampled area and the
  local change: the sampled area accounts for 91 % of the 1993–2021 slope,
  but the 95 % interval of its part includes zero (−0.024 to +0.003), so by
  the protocol the slope cannot be called mostly sampling.
- **Mixing (not tested).** Open water is more exposed to wind, which can mix saltier water
  up from below.
- **Data near the ice (not tested separately).** The association weakens as water near the ice is
  removed, and salinity is least reliable there.

## 3. Alternative drivers

| Driver | What other studies report | Why it matters here | In this project |
|---|---|---|---|
| **Melt and freezing** | Melt and retreat diluted Canada Basin surface water in 2003–2007; the effect weakened later [1] | Acts on SSS and SIC together, and its strength can change between periods | SIC only; no ice thickness or melt volume |
| **Rivers** | Plume water of the Mackenzie went with ice forming about 3 weeks earlier than in saltier water nearby [2]. In 2003–2004 Eurasian runoff was found across the Canada Basin surface, North American runoff mainly near the Mackenzie [3] | River water lowers SSS and can also change the ice, so the influence can run from salinity to ice | No river data |
| **Wind and circulation** | Freshwater growth in 2003–2018 is attributed to persistent anticyclonic winds, with melt, a westward turn of Mackenzie water and Pacific water contributing [4]. Sea ice changes how wind acts on the gyre [5] | Wind moves both ice and surface water, and can link them without melt | No wind or current data |
| **Advection** | Sources of the gyre's freshwater vary with the atmospheric circulation; Pacific water increased between the late 1980s and early 2000s [6] | SSS can change because water arrives from elsewhere, months or years later | Lags of 0–3 months only |
| **Precipitation and evaporation** | Precipitation is among the established freshwater sources of the Arctic Ocean [6] | Adds fresh water directly, or as snow released at melt | No precipitation data |

These drivers also act together, so adding one of them to the regression
would not isolate the effect of ice.

## 4. Surface salinity is not freshwater content

Freshwater content can grow because wind gathers and deepens the fresh layer,
with little change at the surface. The mean seasonal cycle reflects both this
pumping and the melting and freezing of ice [7]. The two results of the
project are therefore reported separately and neither is used to explain the
other.

## 5. What could separate the drivers

- **Sampling:** repeat the September test on a fixed area that is ice-free in
  every year used. The split in section 2 is approximate, because the fixed
  salinity field comes from recent years only.
- **Rivers and advection:** water samples with oxygen isotopes and barium,
  which distinguish melt from river water and its origin [3].
- **Wind:** wind stress curl and ice drift as further predictors, with rules
  fixed beforehand and more years than are available now.
- **Melt:** ice thickness and drift, to estimate the volume of melt water.
- **All together:** the salt budget of an ocean model, checked against in
  situ profiles.

## References

1. Zhang et al. (2020). Two Decades of Ocean Acidification in the Surface
   Waters of the Beaufort Gyre, Arctic Ocean: Effects of Sea Ice Melt and
   Retreat From 1997–2016. https://doi.org/10.1029/2019GL086421
2. Zahn et al. (2026). Mackenzie River Freshwater Controls Early Sea Ice
   Formation in the Eastern Beaufort Sea. https://doi.org/10.1029/2025GL118871
3. Guay et al. (2009). Differentiating fluvial components of upper Canada
   Basin waters on the basis of measurements of dissolved barium combined
   with other physical and chemical tracers.
   https://doi.org/10.1029/2008JC005099
4. Proshutinsky et al. (2019). Analysis of the Beaufort Gyre Freshwater
   Content in 2003–2018. https://doi.org/10.1029/2019JC015281
5. Timmermans et al. (2025). Introduction to the Special Collection on the
   Arctic Ocean's Changing Beaufort Gyre.
   https://doi.org/10.1029/2025JC023013
6. Kelly et al. (2019). On the Origin of Water Masses in the Beaufort Gyre.
   https://doi.org/10.1029/2019JC015022
7. Proshutinsky et al. (2009). Beaufort Gyre freshwater reservoir: State and
   variability from observations. https://doi.org/10.1029/2008JC005104
