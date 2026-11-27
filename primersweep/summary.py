"""Coverage statistics and text summaries."""

import math
import re
from typing import Optional

import click
import pandas as pd

from primersweep.scoring import NOT_ASSESSABLE, RISK_LEVELS
from primersweep.utils import logger


def collection_year(date: str) -> Optional[int]:
    """Year from an NCBI collection date ('2021', '2021-03', '2021-03-04')."""
    m = re.match(r"(\d{4})", date or "")
    return int(m.group(1)) if m else None


def wilson_interval(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    """95% Wilson score interval for a proportion k/n."""
    if n == 0:
        return float("nan"), float("nan")
    p = k / n
    denom = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / denom
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / denom
    return max(0.0, centre - half), min(1.0, centre + half)


def risk_table(df: pd.DataFrame, by: list[str]) -> pd.DataFrame:
    """
    Risk counts per group. Coverage is low-risk genomes as a share of
    assessable genomes (those whose sequences span the target locus), with a
    95% Wilson interval.
    """
    table = df.groupby(by)["overall_risk"].value_counts().unstack(fill_value=0)
    table = table.reindex(columns=[*RISK_LEVELS, NOT_ASSESSABLE], fill_value=0)
    table["assessable"] = table[list(RISK_LEVELS)].sum(axis=1)
    table["coverage_pct"] = (table["low"] / table["assessable"] * 100).round(1)
    ci = [wilson_interval(k, n) for k, n in zip(table["low"], table["assessable"])]
    table["ci_low_pct"] = [round(lo * 100, 1) for lo, _ in ci]
    table["ci_high_pct"] = [round(hi * 100, 1) for _, hi in ci]
    table.columns.name = None
    return table.reset_index()


def summarise_results(rows: list[dict]) -> pd.DataFrame:
    df = pd.DataFrame(rows)
    if "collection_date" not in df:
        df["collection_date"] = ""
    df["year"] = pd.array([collection_year(d) for d in df["collection_date"].fillna("")],
                          dtype="Int64")

    click.echo("\n=== Mutation Risk Distribution and Coverage (per genome) ===")
    click.echo(risk_table(df, ["pair_id"]).to_string(index=False))

    if df["year"].notna().any():
        click.echo("\n=== Temporal Trends (risk by collection year) ===")
        click.echo(risk_table(df.dropna(subset=["year"]), ["pair_id", "year"])
                   .to_string(index=False))
        undated = df.loc[df["year"].isna(), "genome_id"].nunique()
        if undated:
            logger.info(f"{undated} genomes lack a collection date and are "
                        f"omitted from temporal trends.")
    else:
        logger.warning("No collection dates available; skipping temporal trends.")

    return df
