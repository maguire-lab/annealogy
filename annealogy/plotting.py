"""Temporal coverage plots and lineage tree figure."""

import collections
from pathlib import Path
from typing import Optional

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.collections import LineCollection  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, Normalize  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from matplotlib.ticker import MaxNLocator  # noqa: E402

from annealogy.scoring import NOT_ASSESSABLE, RISK_LEVELS  # noqa: E402
from annealogy.summary import risk_table  # noqa: E402
from annealogy.utils import safe_name  # noqa: E402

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
    NOT_ASSESSABLE: BASELINE,
}
RISK_LABELS = {
    "low": "Low risk (covered)",
    "moderate": "Moderate risk",
    "high": "High risk",
    "no_match": "No amplification",
    NOT_ASSESSABLE: "Locus not sequenced",
}
# Categorical slots 1-3 (validated all-pairs): oligos, then subtypes.
SERIES = ["#2a78d6", "#eb6834", "#1baf7a"]
OTHER = "#b5b3ab"
MIXED = MUTED  # branch with descendants of differing risk
YEAR_CMAP = LinearSegmentedColormap.from_list("year", ["#cde2fb", "#0d366b"])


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


# --------------------------------------------------------------------------- #
# Temporal plots
# --------------------------------------------------------------------------- #

def genome_set_label(subset_fraction: Optional[float], released_after: Optional[str],
                     list_date: str, collected_after: Optional[str] = None) -> str:
    """
    How the genomes were chosen, for plot titles: all available when the
    genome list was downloaded on `list_date` (or those released from
    `released_after` to then, and/or collected from `collected_after`), or a
    random `subset_fraction` of those.
    """
    period = (f"released {released_after} to {list_date}" if released_after
              else f"up to {list_date}")
    if collected_after:
        period = f"collected from {collected_after}, {period}"
    if subset_fraction:
        return f"from a random {subset_fraction * 100:g}% subset of all available {period}"
    return f"from all available {period}"


def temporal_title(pair_id: str, n: int, taxon_name: str, genome_set: str) -> str:
    """Title on one line, or split before `genome_set` if it's too long to fit
    across the figure (~130 characters)."""
    head = f"{pair_id}: PCR coverage over time ({n:,} assessable {taxon_name} genomes,"
    tail = f"{genome_set})"
    return head + (" " if len(head) + 1 + len(tail) <= 130 else "\n") + tail


def plot_temporal(df: pd.DataFrame, prefix: Path, *, min_n: int, taxon_name: str,
                  genome_set: str) -> list[Path]:
    """
    One figure per primer set: coverage, assessable genomes, risk
    composition, and high-risk rate per oligo, by collection year.
    `genome_set` says how the genomes were chosen (see `genome_set_label`).

    Years with fewer than `min_n` assessable genomes are drawn as open markers
    (and omitted from per-oligo rates); leading sparse years are trimmed.
    """
    paths = []
    dated = df.dropna(subset=["year"])
    for pair_id, sub in dated.groupby("pair_id"):
        table = risk_table(sub, ["year"])
        table = table[table["assessable"] > 0]
        if table.empty:
            continue
        # Early surveillance years are sparse; start at the first year with
        # min_n assessable genomes so they don't stretch the axis.
        dense = table.index[table["assessable"] >= min_n]
        first = table.loc[dense[0], "year"] if len(dense) else table["year"].min()
        table = table[table["year"] >= first]
        sub = sub[sub["year"] >= first]
        years = table["year"].astype(int).tolist()

        fig, axes = plt.subplots(2, 2, figsize=(13, 8.5), sharex=True,
                                 gridspec_kw={"height_ratios": [3, 2]})
        fig.patch.set_facecolor(SURFACE)
        for ax in axes.flat:
            _style(ax)
            _year_axis(ax, years)

        # A: coverage
        ax = axes[0, 0]
        cov = table["coverage_pct"].to_numpy(float)
        ax.plot(years, cov, color=SERIES[0], linewidth=2,
                solid_joinstyle="round", solid_capstyle="round", zorder=3)
        small = (table["assessable"] < min_n).to_numpy()
        ax.scatter(np.array(years)[~small], cov[~small], s=64, color=SERIES[0],
                   edgecolor=SURFACE, linewidth=2, zorder=4)
        ax.scatter(np.array(years)[small], cov[small], s=64, facecolor=SURFACE,
                   edgecolor=SERIES[0], linewidth=1.5, zorder=4)
        ax.annotate(f"{cov[-1]:.0f}%", (years[-1], cov[-1]), xytext=(8, 0),
                    textcoords="offset points", va="center", fontsize=9, color=INK)
        ax.set_ylim(0, 100)
        ax.set_ylabel("% of assessable genomes", color=INK_SECONDARY, fontsize=9)
        _title(ax, f"PCR coverage (low risk); open = n < {min_n}")

        # B: sample size
        ax = axes[1, 0]
        ax.bar(years, table["assessable"], width=0.6, color=SERIES[0],
               edgecolor=SURFACE, linewidth=1)
        ax.set_ylabel("Genomes", color=INK_SECONDARY, fontsize=9)
        _title(ax, "Assessable genomes (target locus sequenced)")

        # C: risk composition
        ax = axes[0, 1]
        bottom = np.zeros(len(years))
        for level in RISK_LEVELS:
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
        enough = by_year.size().reindex(years).fillna(0) >= min_n
        for color, role in zip(SERIES, roles):
            rate = by_year[f"{role}_risk"].apply(
                lambda s: (s.isin(["high", "no_match"])).mean() * 100)
            rate = rate.reindex(years).where(enough.to_numpy())
            # markers keep years isolated by sparse neighbours visible
            ax.plot(years, rate, color=color, linewidth=2, label=role,
                    marker="o", markersize=4,
                    solid_joinstyle="round", solid_capstyle="round")
        ax.set_ylim(0, 100)
        ax.set_ylabel("% of amplifying genomes", color=INK_SECONDARY, fontsize=9)
        _title(ax, f"High-risk binding by oligo (years with n >= {min_n})")
        ax.legend(loc="best", fontsize=8, frameon=False,
                  labelcolor=INK_SECONDARY, handlelength=1.5)

        for ax in axes[1]:
            ax.set_xlabel("Collection year", color=INK_SECONDARY, fontsize=9)
        n_assess = int(table["assessable"].sum())
        title = temporal_title(pair_id, n_assess, taxon_name, genome_set)
        fig.suptitle(title, x=0.01, ha="left", fontsize=13, color=INK)
        fig.tight_layout(rect=(0, 0, 1, 0.97 - 0.03 * title.count("\n")))

        path = Path(f"{prefix}_{safe_name(pair_id)}_temporal.png")
        fig.savefig(path, dpi=150, facecolor=SURFACE)
        plt.close(fig)
        paths.append(path)
    return paths


def branch_states(tree, risk_of: dict[str, str]) -> dict[int, str | None]:
    """
    Risk shared by every tip below each clade, keyed by id(clade); None where
    descendants differ or a tip has no call.
    """
    states: dict[int, str | None] = {}

    def visit(clade):
        if clade.is_terminal():
            state = risk_of.get(clade.name)
        else:
            child = {visit(c) for c in clade.clades}
            state = child.pop() if len(child) == 1 else None
        states[id(clade)] = state
        return state

    visit(tree.root)
    return states


def plot_tree(tree, pair_id: str, pair_df: pd.DataFrame, clades: list[dict],
              path: Path, *, taxon_name: str, poor_coverage: float) -> None:
    """
    Rectangular tree with branches coloured by the PCR risk their descendant
    tips share (grey where mixed); tip strips for collection year and subtype.
    """
    info = pair_df.set_index("genome_id")
    states = branch_states(tree, info["overall_risk"].to_dict())
    terminals = tree.get_terminals()
    y = {id(t): i for i, t in enumerate(terminals)}
    depths = tree.depths() or {}
    x = {id(c): d for c, d in depths.items()}
    segs, seg_colors = [], []

    def color(clade):
        return RISK_COLORS.get(states[id(clade)], MIXED)

    def place(clade):
        if not clade.is_terminal():
            ys = [place(c) for c in clade.clades]
            y[id(clade)] = (min(ys) + max(ys)) / 2
            segs.append([(x[id(clade)], min(ys)), (x[id(clade)], max(ys))])
            seg_colors.append(color(clade))
            for c in clade.clades:
                segs.append([(x[id(clade)], y[id(c)]), (x[id(c)], y[id(c)])])
                seg_colors.append(color(c))
        return y[id(clade)]

    place(tree.root)
    max_x = max(x.values()) or 1.0
    n = len(terminals)

    subtypes = collections.Counter(s for s in info["subtype"] if s)
    top_sub = [s for s, _ in subtypes.most_common(len(SERIES))]
    sub_colors = dict(zip(top_sub, SERIES))

    fig_h = max(6.0, min(40.0, n * 0.022))
    fig, ax = plt.subplots(figsize=(11, fig_h))
    fig.patch.set_facecolor("white")
    ax.set_facecolor("white")
    # mixed branches first so coloured lineages draw on top of them
    order = sorted(range(len(segs)), key=lambda i: seg_colors[i] != MIXED)
    ax.add_collection(LineCollection([segs[i] for i in order],
                                     colors=[seg_colors[i] for i in order],
                                     linewidths=1.0, capstyle="round"))
    # tip dots keep single failures visible where terminal branches are ~0 long
    ax.scatter([x[id(t)] for t in terminals], [y[id(t)] for t in terminals],
               s=6, c=[color(t) for t in terminals], linewidths=0, zorder=3)

    col_w = max_x * 0.035
    years = info["year"].dropna().astype(float)
    # clip the colour range to the bulk of the data; a few historical isolates
    # would otherwise flatten every recent year to the same dark step
    norm = (Normalize(years.quantile(0.02), years.quantile(0.98), clip=True)
            if len(years) else Normalize(0, 1))
    strips = [("Year", lambda r: YEAR_CMAP(norm(r["year"])) if pd.notna(r["year"]) else "white")]
    if top_sub:
        strips.append(("Subtype", lambda r: sub_colors.get(r["subtype"], OTHER)
                       if r["subtype"] else "white"))

    x0 = max_x * 1.03
    for j, (label, color_of) in enumerate(strips):
        xs = x0 + j * col_w * 1.15
        colors = [color_of(info.loc[t.name]) if t.name in info.index else "white"
                  for t in terminals]
        ax.bar([xs + col_w / 2] * n, [1] * n, bottom=np.arange(n) - 0.5,
               width=col_w, color=colors, linewidth=0)
        ax.text(xs + col_w / 2, -1.5, label, ha="center", va="bottom",
                fontsize=8, color=INK_SECONDARY, rotation=90)

    # Poor-coverage clade brackets
    bx = x0 + len(strips) * col_w * 1.15 + col_w * 0.4
    # inset each end by ~2pt (in tip rows, ~85% of the figure height) so
    # brackets of adjacent clades stay visibly separate at any tree size
    inset = 2 / (fig_h * 72 * 0.85 / (n + 3))
    for c in clades:
        idx = [y[id(t)] for t in terminals if t.name in c["_tips"]]
        if not idx:
            continue
        pad = min(inset, (max(idx) - min(idx) + 1) * 0.25)
        ax.plot([bx, bx], [min(idx) - 0.5 + pad, max(idx) + 0.5 - pad], color=INK,
                linewidth=2, solid_capstyle="butt")
        ax.text(bx + col_w * 0.4, (min(idx) + max(idx)) / 2,
                f"{c['clade']}  {c['coverage_pct']:.0f}% (n={c['assessable']})\n"
                f"{c['subtypes'].split(' (')[0]}  {c['years']}",
                va="center", fontsize=8, color=INK)

    ax.set_xlim(-max_x * 0.01, bx + max_x * 0.35)
    ax.set_ylim(n, -3)
    ax.axis("off")

    present = set(info.loc[info.index.intersection([t.name for t in terminals]),
                           "overall_risk"])
    handles = [Line2D([], [], color=RISK_COLORS[k], linewidth=2, label=RISK_LABELS[k])
               for k in (*RISK_LEVELS, NOT_ASSESSABLE) if k in present]
    handles.append(Line2D([], [], color=MIXED, linewidth=2, label="Mixed descendants"))
    handles += [Patch(color=sub_colors[s], label=s) for s in top_sub]
    if top_sub:
        handles.append(Patch(color=OTHER, label="Other subtype"))
    if clades:
        handles.append(Line2D([], [], color=INK, marker="|", linestyle="none",
                              markersize=10, markeredgewidth=2,
                              label=f"Clades with <{poor_coverage:g}% coverage "
                                    f"indicated by brackets"))
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(0, 0), ncol=5,
              fontsize=8, frameon=False, labelcolor=INK_SECONDARY)
    if len(years):
        sm = plt.cm.ScalarMappable(norm=norm, cmap=YEAR_CMAP)
        cbar = fig.colorbar(sm, ax=ax, orientation="horizontal", fraction=0.015,
                            pad=0.06, aspect=40, shrink=0.35, anchor=(1.0, 0.0))
        cbar.set_label("Collection year",
                       fontsize=8, color=INK_SECONDARY)
        cbar.ax.tick_params(labelsize=8, colors=MUTED, labelcolor=INK_SECONDARY)
        cbar.ax.xaxis.set_major_locator(MaxNLocator(integer=True))
        cbar.outline.set_visible(False)

    ax.set_title(f"{pair_id}: PCR coverage across observed diversity "
                 f"({n} subset mashtree for {taxon_name})",
                 loc="left", fontsize=11, color=INK, pad=28)
    fig.tight_layout()
    fig.savefig(path, dpi=150, facecolor="white")
    plt.close(fig)

