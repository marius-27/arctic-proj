"""The association tests by period, so observing systems are not mixed.

The protocol (section 5) sets 2010-2021 as the core period of the surface
analysis and asks for results labelled by period: the SSS product starts
in 1993, before satellites measured salinity. The tests in
``arctic_proj.stats.association`` use every valid year from 1993. Here the same
six tests, with the same rules, are run on each period separately.

Anomalies are not recomputed: they always refer to the 2010-2021
climatology. Holm's correction covers the six tests within a period, not
the three periods, which are labels of one analysis and not new hypotheses.

Run ``uv run python -m arctic_proj.stats.periods`` after
``arctic_proj.surface.anomalies`` to write ``association_periods.csv``.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from arctic_proj.data.grid import DEFAULT_PROCESSED_DIR
from arctic_proj.stats.sic_sensitivity import association_results

PERIODS = {
    "all": (1993, 2021),
    "core": (2010, 2021),
    "before_core": (1993, 2009),
}


def in_period(anomalies: pd.DataFrame, period: tuple[int, int]) -> pd.DataFrame:
    """Rows whose year lies in the period, both ends included."""
    first, last = period
    return anomalies[anomalies["time"].dt.year.between(first, last)]


def period_table(anomalies: pd.DataFrame) -> pd.DataFrame:
    """Results of the six tests in every period, for every configuration."""
    tables = []
    for name, (first, last) in PERIODS.items():
        table = association_results(in_period(anomalies, (first, last)))
        table.insert(0, "period", name)
        table.insert(1, "first_year", first)
        table.insert(2, "last_year", last)
        tables.append(table)
    return pd.concat(tables, ignore_index=True)


def main(processed: Path = DEFAULT_PROCESSED_DIR) -> None:
    anomalies = pd.read_csv(processed / "anomalies_monthly.csv", parse_dates=["time"])
    table = period_table(anomalies)
    table.to_csv(processed / "association_periods.csv", index=False)

    print("Main configuration by period")
    for r in table[table["main_config"]].itertuples():
        print(
            f"  {r.first_year}-{r.last_year} {r.window:8s} {r.statistic:12s}"
            f" n {r.n:2d} {r.estimate:+7.3f} [{r.ci95_low:+.2f}, {r.ci95_high:+.2f}]"
            f" p {r.p_holm:5.3f}{'  ROBUST' if r.robust else ''}"
        )
    counts = table.groupby("period", sort=False)["robust"].agg(["sum", "size"])
    for name, row in counts.iterrows():
        print(f"Robust, {name}: {row['sum']} of {row['size']}")
    print(f"Table written to {processed / 'association_periods.csv'}")


if __name__ == "__main__":
    main()
