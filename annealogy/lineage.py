"""Approximate lineage tree (mashtree) and poorly covered clades."""

import collections
import os
import random
import shutil
import subprocess
from pathlib import Path
from typing import Optional

import click
import pandas as pd
from Bio import Phylo, SeqIO

from annealogy.plotting import plot_tree
from annealogy.scoring import NOT_ASSESSABLE, RISK_LEVELS
from annealogy.summary import wilson_interval
from annealogy.utils import logger, safe_name


def find_mashtree() -> Optional[str]:
    """mashtree lives in its own pixi environment; located via $MASHTREE."""
    env = os.environ.get("MASHTREE")
    if env and Path(env).exists():
        return env
    return shutil.which("mashtree")


def build_mashtree(genome_accs: dict[str, list[str]], genomes_fna: Path,
                   tree_dir: Path, mashtree: str, *, threads: int) -> Phylo.BaseTree.Tree:
    """
    Approximate NJ tree of whole genomes (all segments of an isolate pooled)
    from mash distances. Tips are named by genome_id.
    """
    if tree_dir.exists():
        shutil.rmtree(tree_dir)
    tree_dir.mkdir(parents=True)

    tip_names: dict[str, str] = {}
    files = []
    seqs = SeqIO.index(str(genomes_fna), "fasta")
    try:
        for i, (genome_id, accs) in enumerate(sorted(genome_accs.items())):
            tip = f"t{i:05d}"
            tip_names[tip] = genome_id
            path = tree_dir / f"{tip}.fasta"
            with open(path, "w") as f:
                for acc in accs:
                    f.write(f">{acc}\n{seqs[acc].seq}\n")
            files.append(str(path))
    finally:
        seqs.close()

    out = tree_dir / "mashtree.dnd"
    env = dict(os.environ)
    env["PATH"] = f"{Path(mashtree).parent}{os.pathsep}{env.get('PATH', '')}"
    cmd = [mashtree, "--numcpus", str(threads), "--mindepth", "0",
           "--outtree", str(out), "--tempdir", str(tree_dir / "tmp"), *files]
    result = subprocess.run(cmd, capture_output=True, text=True, env=env)
    if result.returncode != 0:
        raise RuntimeError(f"mashtree failed: {result.stderr[-2000:]}")

    tree = Phylo.read(out, "newick")
    for tip in tree.get_terminals():
        tip.name = tip_names[tip.name]
    tree.root_at_midpoint()
    tree.ladderize()
    return tree


def _clade_tips(tree) -> dict[int, list[str]]:
    """id(clade) -> names of its tips, computed once."""
    tips: dict[int, list[str]] = {}

    def walk(clade):
        if clade.is_terminal():
            tips[id(clade)] = [clade.name]
        else:
            tips[id(clade)] = [t for c in clade.clades for t in walk(c)]
        return tips[id(clade)]

    walk(tree.root)
    return tips


def poor_clades(tree, pair_df: pd.DataFrame, min_clade: int,
                poor_coverage: float) -> list[dict]:
    """
    Poorly covered lineages: clades with at least `min_clade` assessable
    genomes and coverage below `poor_coverage` percent that contain no
    well-covered descendant clade of `min_clade` or more genomes. Poor clades
    that still contain a well-covered sublineage are split further, so the
    reported clades are the specific failing lineages, not e.g. a whole
    subtype.
    """
    info = pair_df.set_index("genome_id")
    info = info[info["overall_risk"].isin(RISK_LEVELS)]
    is_low = (info["overall_risk"] == "low").to_dict()

    # Post-order: (assessable, low, contains a well-covered clade) per clade
    stats: dict[int, tuple[int, int, bool]] = {}

    def walk(clade) -> tuple[int, int, bool]:
        if clade.is_terminal():
            n = int(clade.name in is_low)
            low = int(is_low.get(clade.name, False))
            good_below = False
        else:
            kids = [walk(c) for c in clade.clades]
            n = sum(k[0] for k in kids)
            low = sum(k[1] for k in kids)
            good_below = any(k[2] for k in kids)
        good_here = n >= min_clade and low / n * 100 >= poor_coverage
        stats[id(clade)] = (n, low, good_below)
        return n, low, good_below or good_here

    walk(tree.root)
    tips = _clade_tips(tree)
    found = []
    stack = list(reversed(tree.root.clades))
    while stack:
        clade = stack.pop()
        n, low, good_below = stats[id(clade)]
        if n < min_clade:
            continue
        if low / n * 100 < poor_coverage and not good_below:
            rows = info.loc[info.index.intersection(tips[id(clade)])]
            found.append(_describe_clade(rows, low, n, len(found) + 1))
        else:
            stack.extend(reversed(clade.clades))
    return found


def _describe_clade(rows: pd.DataFrame, low: int, n: int, idx: int) -> dict:
    ci_lo, ci_hi = wilson_interval(low, n)
    failing = collections.Counter()
    amplified = rows["overall_risk"] != "no_match"
    for role in ("fwd", "rev", "probe"):
        # an oligo's no_match within an amplicon means the probe does not bind
        failing[role] = int((amplified & rows[f"{role}_risk"]
                             .isin(["high", "moderate", "no_match"])).sum())
    failing["no amplification"] = int((~amplified).sum())
    failing["amplicon too large"] = int(rows["amplicon_too_large"].sum())
    # moderate overall risk can come from >=3 mismatches summed across oligos,
    # each of which is individually low risk
    all_low = (rows[[f"{r}_risk" for r in ("fwd", "rev", "probe")]]
               .isin(["low", "n/a"]).all(axis=1))
    failing["aggregate mismatches"] = int(((rows["overall_risk"] == "moderate") & all_low).sum())
    subtypes = collections.Counter(s for s in rows["subtype"] if s)
    years = rows["year"].dropna()
    recent = rows.sort_values("collection_date", ascending=False).index[:3]
    return {
        "clade": f"C{idx}",
        "assessable": n,
        "coverage_pct": round(low / n * 100, 1),
        "ci_low_pct": round(ci_lo * 100, 1),
        "ci_high_pct": round(ci_hi * 100, 1),
        "main_failure": ", ".join(f"{k} ({v})" for k, v in failing.most_common(2) if v),
        "subtypes": ", ".join(f"{k} ({v})" for k, v in subtypes.most_common(3)),
        "years": f"{int(years.min())}-{int(years.max())}" if len(years) else "",
        "examples": "; ".join(recent),
        "_tips": set(rows.index),
    }


def lineage_tree(df: pd.DataFrame, metadata: dict[str, dict], genomes_fna: Path,
                 workdir: Path, prefix: Path, tree_size: int, seed: Optional[int],
                 min_clade: int, poor_coverage: float, *, threads: int,
                 taxon_name: str) -> None:
    """Build a mashtree of assessable genomes and report poorly covered clades."""
    mashtree = find_mashtree()
    if mashtree is None:
        logger.warning("mashtree not found (set $MASHTREE or run via `pixi run "
                       "annealogy`); skipping lineage tree.")
        return

    assessable = sorted(df.loc[df["overall_risk"] != NOT_ASSESSABLE, "genome_id"].unique())
    if len(assessable) < 3:
        logger.warning("Fewer than 3 assessable genomes; skipping lineage tree.")
        return
    if len(assessable) > tree_size:
        assessable = sorted(random.Random(seed).sample(assessable, tree_size))
    keep = set(assessable)
    genome_accs: dict[str, list[str]] = {}
    for acc, meta in metadata.items():
        if meta["genome_id"] in keep:
            genome_accs.setdefault(meta["genome_id"], []).append(acc)

    logger.info(f"Building mashtree of {len(genome_accs)} genomes...")
    try:
        tree = build_mashtree(genome_accs, genomes_fna, workdir / "tree", mashtree,
                              threads=threads)
    except RuntimeError as e:
        logger.error(str(e))
        return
    nwk = Path(f"{prefix}_tree.nwk")
    Phylo.write(tree, nwk, "newick")
    logger.info(f"Tree written to {nwk}")

    for pair_id, pair_df in df[df["genome_id"].isin(keep)].groupby("pair_id"):
        clades = poor_clades(tree, pair_df, min_clade, poor_coverage)
        name = safe_name(pair_id)
        report = pd.DataFrame([{k: v for k, v in c.items() if k != "_tips"}
                               for c in clades])
        if clades:
            click.echo(f"\n=== {pair_id}: clades with coverage < {poor_coverage:g}% "
                       f"(>= {min_clade} genomes, tree of {len(keep)}) ===")
            click.echo(report.drop(columns="examples").to_string(index=False))
        else:
            click.echo(f"\n=== {pair_id}: no clades with coverage < {poor_coverage:g}% ===")
        report.to_csv(f"{prefix}_{name}_poor_clades.tsv", sep="\t", index=False)
        path = Path(f"{prefix}_{name}_tree.png")
        plot_tree(tree, pair_id, pair_df, clades, path,
                  taxon_name=taxon_name, poor_coverage=poor_coverage)
        logger.info(f"Tree plot written to {path}")
