# Result tables

Written by `uv run python -m arctic_proj.release publish`. Do not edit them by
hand. They hold aggregated results, not source data. `SHA256SUMS` lists the
checksum of every table and figure; the tests and the package step check it.

| Table | Contents |
|---|---|
| `anomalies_monthly` | Monthly regional SSS and SIC, climatology and anomalies, for every ice rule and coverage threshold |
| `association_correlations` | The six tests: correlations with effective sample size and Holm-adjusted p-values |
| `association_regressions` | The same tests as regressions, with and without a linear trend |
| `association_bootstrap` | Bootstrap intervals and the `robust` verdict |
| `association_periods` | The same results for 1993–2021, 2010–2021 and 1993–2009 |
| `climatology_regional` | Regional 2010–2021 climatology by calendar month |
| `sampling_series`, `sampling_slopes` | September SSS split into sampled area and local change |
| `sic_sensitivity_association`, `sic_sensitivity_records` | Results with each sea ice record, and their agreement |
| `sss_continuity` | Regional mean SSS to 2025 before ice masking and its change from one year earlier, showing the break |
| `sss_coverage_monthly` | Share of the region with valid, ice-free SSS |
| `fwc_regional_monthly` | Monthly freshwater content from TOPAZ |
| `comparison_fwc_agreement`, `comparison_fwc_trends`, `comparison_fwc_published` | TOPAZ compared with WHOI and published values |

The yearly WHOI values are not copied here. They are available from their
source, listed in [data-provenance.md](../data-provenance.md).

These tables were generated using E.U. Copernicus Marine Service Information.
Products, versions and DOIs are in
[data-provenance.md](../data-provenance.md).
