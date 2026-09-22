"""
Plots and lineage tree for primersweep results.
"""

import collections
import logging
import os
import random
import shutil
import subprocess
from pathlib import Path
from typing import Optional

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from Bio import Phylo, SeqIO  # noqa: E402
from matplotlib.collections import LineCollection  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, Normalize  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

import primersweep as ps  # noqa: E402

logger = logging.getLogger("primersweep")

# Chart chrome and ink
SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK_SECONDARY = "#52514e"
MUTED = "#898781"
GRID = "#e1e0d9"
BASELINE = "#c3c2b7"

# Risk is a state, so it takes the status palette (always legend-labelled).
RISK_COLORS = {
    "low": "#0ca30c",        # good
    "moderate": "#fab219",   # warning
    "high": "#ec835a",       # serious
    "no_match": "#d03b3b",   # critical: assay fails
    ps.NOT_ASSESSABLE: BASELINE,
}
RISK_LABELS = {
    "low": "Low risk (covered)",
    "moderate": "Moderate risk",
    "high": "High risk",
    "no_match": "No amplification",
    ps.NOT_ASSESSABLE: "Locus not sequenced",
}
# Categorical slots 1-3 (validated all-pairs): oligos, then subtypes.
SERIES = ["#2a78d6", "#eb6834", "#1baf7a"]
OTHER = "#b5b3ab"
YEAR_CMAP = LinearSegmentedColormap.from_list("year", ["#cde2fb", "#0d366b"])

# Years with fewer assessable genomes than this are drawn as open markers.
MIN_N = 10


def _style(ax) -> None:
    ax.set_facecolor(SURFACE)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(BASELINE)
        ax.spines[side].set_linewidth(1)
    ax.tick_params(colors=MUTED, labelcolor=INK_SECONDARY, labelsize=9)
    ax.grid(axis="y", color=GRID, linewidth=1, linestyle="-")
    ax.set_axisbelow(True)
    ax.title.set_color(INK)


def _title(ax, text: str) -> None:
    ax.set_title(text, loc="left", fontsize=11, color=INK, pad=10)


def _year_axis(ax, years) -> None:
    lo, hi = min(years), max(years)
    step = 1 if hi - lo <= 12 else (2 if hi - lo <= 24 else 5)
    ax.set_xticks(range(lo - lo % step, hi + 1, step))
    ax.set_xlim(lo - 0.7, hi + 0.7)


def _safe_name(pair_id: str) -> str:
    return "".join(c if c.isalnum() or c in "-_." else "_" for c in pair_id)


# --------------------------------------------------------------------------- #
# Temporal plots
# --------------------------------------------------------------------------- #

def plot_temporal(df: pd.DataFrame, prefix: Path) -> list[Path]:
    """
    One figure per primer set: coverage with 95% CI, assessable genomes, risk
    composition, and high-risk rate per oligo, by collection year.
    """
    paths = []
    dated = df.dropna(subset=["year"])
    for pair_id, sub in dated.groupby("pair_id"):
        table = ps.risk_table(sub, ["year"])
        table = table[table["assessable"] > 0]
        if table.empty:
            continue
        # Early surveillance years are sparse; start at the first year with
        # MIN_N assessable genomes so they don't stretch the axis.
        dense = table.index[table["assessable"] >= MIN_N]
        first = table.loc[dense[0], "year"] if len(dense) else table["year"].min()
        early = int(table.loc[table["year"] < first, "assessable"].sum())
        table = table[table["year"] >= first]
        sub = sub[sub["year"] >= first]
        years = table["year"].astype(int).tolist()

        fig, axes = plt.subplots(2, 2, figsize=(13, 8.5), sharex=True,
                                 gridspec_kw={"height_ratios": [3, 2]})
        fig.patch.set_facecolor(SURFACE)
        for ax in axes.flat:
            _style(ax)
            _year_axis(ax, years)

        # A: coverage with 95% Wilson interval
        ax = axes[0, 0]
        cov = table["coverage_pct"].to_numpy(float)
        ax.fill_between(years, table["ci_low_pct"], table["ci_high_pct"],
                        color=SERIES[0], alpha=0.10, linewidth=0)
        ax.plot(years, cov, color=SERIES[0], linewidth=2,
                solid_joinstyle="round", solid_capstyle="round", zorder=3)
        small = (table["assessable"] < MIN_N).to_numpy()
        ax.scatter(np.array(years)[~small], cov[~small], s=64, color=SERIES[0],
                   edgecolor=SURFACE, linewidth=2, zorder=4)
        ax.scatter(np.array(years)[small], cov[small], s=64, facecolor=SURFACE,
                   edgecolor=SERIES[0], linewidth=1.5, zorder=4)
        ax.annotate(f"{cov[-1]:.0f}%", (years[-1], cov[-1]), xytext=(8, 0),
                    textcoords="offset points", va="center", fontsize=9, color=INK)
        ax.set_ylim(0, 100)
        ax.set_ylabel("% of assessable genomes", color=INK_SECONDARY, fontsize=9)
        _title(ax, f"PCR coverage (low risk), 95% CI; open = n < {MIN_N}")

        # B: sample size
        ax = axes[1, 0]
        ax.bar(years, table["assessable"], width=0.6, color=SERIES[0],
               edgecolor=SURFACE, linewidth=1)
        ax.set_ylabel("Genomes", color=INK_SECONDARY, fontsize=9)
        _title(ax, "Assessable genomes (target locus sequenced)")

        # C: risk composition
        ax = axes[0, 1]
        bottom = np.zeros(len(years))
        for level in ps.RISK_LEVELS:
            share = (table[level] / table["assessable"] * 100).to_numpy(float)
            ax.bar(years, share, bottom=bottom, width=0.7, color=RISK_COLORS[level],
                   edgecolor=SURFACE, linewidth=1, label=RISK_LABELS[level])
            bottom += share
        ax.set_ylim(0, 100)
        ax.set_ylabel("% of assessable genomes", color=INK_SECONDARY, fontsize=9)
        _title(ax, "Risk composition")
        ax.legend(loc="upper left", bbox_to_anchor=(0, -0.02), ncol=4, fontsize=8,
                  frameon=False, labelcolor=INK_SECONDARY, handlelength=1)

        # D: high-risk rate per oligo, among genomes that amplify
        ax = axes[1, 1]
        amplified = sub[sub["amplicon_size"].notna()]
        roles = [r for r in ("fwd", "rev", "probe")
                 if (sub[f"{r}_risk"] != "n/a").any()]
        by_year = amplified.groupby("year")
        enough = by_year.size().reindex(years).fillna(0) >= MIN_N
        for color, role in zip(SERIES, roles):
            rate = by_year[f"{role}_risk"].apply(
                lambda s: (s.isin(["high", "no_match"])).mean() * 100)
            rate = rate.reindex(years).where(enough.to_numpy())
            ax.plot(years, rate, color=color, linewidth=2, label=role,
                    solid_joinstyle="round", solid_capstyle="round")
        ax.set_ylim(0, 100)
        ax.set_ylabel("% of amplifying genomes", color=INK_SECONDARY, fontsize=9)
        _title(ax, f"High-risk binding by oligo (years with n \u2265 {MIN_N})")
        ax.legend(loc="upper left", fontsize=8, frameon=False,
                  labelcolor=INK_SECONDARY, handlelength=1.5)

        for ax in axes[1]:
            ax.set_xlabel("Collection year", color=INK_SECONDARY, fontsize=9)
        n_assess = int(table["assessable"].sum())
        note = f"; {early:,} from before {first} not shown" if early else ""
        fig.suptitle(f"{pair_id}: PCR coverage by collection year "
                     f"({n_assess:,} dated assessable genomes{note})",
                     x=0.01, ha="left", fontsize=13, color=INK)
        fig.tight_layout(rect=(0, 0, 1, 0.97))

        path = Path(f"{prefix}_{_safe_name(pair_id)}_temporal.png")
        fig.savefig(path, dpi=150, facecolor=SURFACE)
        plt.close(fig)
        paths.append(path)
    return paths


# --------------------------------------------------------------------------- #
# Lineage tree
# --------------------------------------------------------------------------- #

def find_mashtree() -> Optional[str]:
    """mashtree lives in its own pixi environment; located via $MASHTREE."""
    env = os.environ.get("MASHTREE")
    if env and Path(env).exists():
        return env
    return shutil.which("mashtree")


def build_mashtree(genome_accs: dict[str, list[str]], genomes_fna: Path,
                   tree_dir: Path, mashtree: str) -> Phylo.BaseTree.Tree:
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
    cmd = [mashtree, "--numcpus", str(os.cpu_count() or 4), "--mindepth", "0",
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
    info = info[info["overall_risk"].isin(ps.RISK_LEVELS)]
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
            found.append(_describe_clade(clade, rows, low, n, len(found) + 1))
        else:
            stack.extend(reversed(clade.clades))
    return found


def _describe_clade(clade, rows: pd.DataFrame, low: int, n: int, idx: int) -> dict:
    ci_lo, ci_hi = ps.wilson_interval(low, n)
    failing = collections.Counter()
    for role in ("fwd", "rev", "probe"):
        failing[role] = int(rows[f"{role}_risk"].isin(["high", "moderate"]).sum())
    failing["no amplification"] = int((rows["overall_risk"] == "no_match").sum())
    # moderate overall risk can come from >=3 mismatches summed across oligos,
    # each of which is individually low risk
    all_low = (rows[[f"{r}_risk" for r in ("fwd", "rev", "probe")]]
               .isin(["low", "n/a"]).all(axis=1))
    failing["aggregate mismatches"] = int(((rows["overall_risk"] == "moderate") & all_low).sum())
    subtypes = collections.Counter(s for s in rows["subtype"] if s)
    years = rows["year"].dropna()
    recent = rows.sort_values("collection_date", ascending=False).index[:3]
    clade.name = f"C{idx}"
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


def plot_tree(tree, pair_id: str, pair_df: pd.DataFrame, clades: list[dict],
              path: Path) -> None:
    """Rectangular tree; tip strips for risk, collection year and subtype."""
    terminals = tree.get_terminals()
    y = {id(t): i for i, t in enumerate(terminals)}
    depths = tree.depths() or {}
    x = {id(c): d for c, d in depths.items()}
    segs = []

    def place(clade):
        if not clade.is_terminal():
            ys = [place(c) for c in clade.clades]
            y[id(clade)] = (min(ys) + max(ys)) / 2
            segs.append([(x[id(clade)], min(ys)), (x[id(clade)], max(ys))])
            for c in clade.clades:
                segs.append([(x[id(clade)], y[id(c)]), (x[id(c)], y[id(c)])])
        return y[id(clade)]

    place(tree.root)
    max_x = max(x.values()) or 1.0
    n = len(terminals)

    info = pair_df.set_index("genome_id")
    subtypes = collections.Counter(s for s in info["subtype"] if s)
    top_sub = [s for s, _ in subtypes.most_common(len(SERIES))]
    sub_colors = dict(zip(top_sub, SERIES))

    fig, ax = plt.subplots(figsize=(11, max(6.0, min(40.0, n * 0.022))))
    fig.patch.set_facecolor(SURFACE)
    ax.set_facecolor(SURFACE)
    ax.add_collection(LineCollection(segs, colors=INK_SECONDARY, linewidths=0.6))

    col_w = max_x * 0.035
    strips = [("Risk", lambda r: RISK_COLORS.get(r["overall_risk"], BASELINE)),
              ("Year", lambda r: YEAR_CMAP(norm(r["year"])) if pd.notna(r["year"]) else SURFACE)]
    if top_sub:
        strips.append(("Subtype", lambda r: sub_colors.get(r["subtype"], OTHER)
                       if r["subtype"] else SURFACE))
    years = info["year"].dropna().astype(float)
    # clip the colour range to the bulk of the data; a few historical isolates
    # would otherwise flatten every recent year to the same dark step
    norm = (Normalize(years.quantile(0.02), years.quantile(0.98), clip=True)
            if len(years) else Normalize(0, 1))

    x0 = max_x * 1.03
    for j, (label, color_of) in enumerate(strips):
        xs = x0 + j * col_w * 1.15
        colors = [color_of(info.loc[t.name]) if t.name in info.index else SURFACE
                  for t in terminals]
        ax.bar([xs + col_w / 2] * n, [1] * n, bottom=np.arange(n) - 0.5,
               width=col_w, color=colors, linewidth=0)
        ax.text(xs + col_w / 2, -1.5, label, ha="center", va="bottom",
                fontsize=8, color=INK_SECONDARY, rotation=90)

    # Poor-coverage clade brackets
    bx = x0 + len(strips) * col_w * 1.15 + col_w * 0.4
    for c in clades:
        idx = [y[id(t)] for t in terminals if t.name in c["_tips"]]
        if not idx:
            continue
        ax.plot([bx, bx], [min(idx) - 0.4, max(idx) + 0.4], color=INK,
                linewidth=2, solid_capstyle="round")
        ax.text(bx + col_w * 0.4, (min(idx) + max(idx)) / 2,
                f"{c['clade']}  {c['coverage_pct']:.0f}% (n={c['assessable']})\n"
                f"{c['subtypes'].split(' (')[0]}  {c['years']}",
                va="center", fontsize=8, color=INK)

    ax.set_xlim(-max_x * 0.01, bx + max_x * 0.35)
    ax.set_ylim(n, -3)
    ax.axis("off")

    present = set(info.loc[info.index.intersection([t.name for t in terminals]),
                           "overall_risk"])
    handles = [Patch(color=RISK_COLORS[k], label=RISK_LABELS[k])
               for k in (*ps.RISK_LEVELS, ps.NOT_ASSESSABLE) if k in present]
    handles += [Patch(color=sub_colors[s], label=s) for s in top_sub]
    if top_sub:
        handles.append(Patch(color=OTHER, label="Other subtype"))
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(0, 0), ncol=5,
              fontsize=8, frameon=False, labelcolor=INK_SECONDARY)
    if len(years):
        sm = plt.cm.ScalarMappable(norm=norm, cmap=YEAR_CMAP)
        cbar = fig.colorbar(sm, ax=ax, orientation="horizontal", fraction=0.015,
                            pad=0.06, aspect=40, shrink=0.35, anchor=(1.0, 0.0))
        cbar.set_label("Collection year (colour range clipped to 2nd\u201398th percentile)",
                       fontsize=8, color=INK_SECONDARY)
        cbar.ax.tick_params(labelsize=8, colors=MUTED, labelcolor=INK_SECONDARY)
        cbar.outline.set_visible(False)

    ax.set_title(f"{pair_id}: approximate lineage tree (mashtree, {n} genomes); "
                 f"brackets mark poorly covered clades", loc="left", fontsize=11,
                 color=INK)
    fig.tight_layout()
    fig.savefig(path, dpi=150, facecolor=SURFACE)
    plt.close(fig)


def lineage_tree(df: pd.DataFrame, metadata: dict[str, dict], genomes_fna: Path,
                 workdir: Path, prefix: Path, tree_size: int, seed: Optional[int],
                 min_clade: int, poor_coverage: float) -> None:
    """Build a mashtree of assessable genomes and report poorly covered clades."""
    mashtree = find_mashtree()
    if mashtree is None:
        logger.warning("mashtree not found (set $MASHTREE or run via `pixi run "
                       "primersweep`); skipping lineage tree.")
        return

    assessable = sorted(df.loc[df["overall_risk"] != ps.NOT_ASSESSABLE, "genome_id"].unique())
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
        tree = build_mashtree(genome_accs, genomes_fna, workdir / "tree", mashtree)
    except RuntimeError as e:
        logger.error(str(e))
        return
    nwk = Path(f"{prefix}_tree.nwk")
    Phylo.write(tree, nwk, "newick")
    logger.info(f"Tree written to {nwk}")

    for pair_id, pair_df in df[df["genome_id"].isin(keep)].groupby("pair_id"):
        clades = poor_clades(tree, pair_df, min_clade, poor_coverage)
        name = _safe_name(pair_id)
        report = pd.DataFrame([{k: v for k, v in c.items() if k != "_tips"}
                               for c in clades])
        if clades:
            print(f"\n=== {pair_id}: clades with coverage < {poor_coverage:g}% "
                  f"(>= {min_clade} genomes, tree of {len(keep)}) ===")
            print(report.drop(columns="examples").to_string(index=False))
        else:
            print(f"\n=== {pair_id}: no clades with coverage < {poor_coverage:g}% ===")
        report.to_csv(f"{prefix}_{name}_poor_clades.tsv", sep="\t", index=False)
        path = Path(f"{prefix}_{name}_tree.png")
        plot_tree(tree, pair_id, pair_df, clades, path)
        logger.info(f"Tree plot written to {path}")
