"""Tests for annealogy plots and lineage tree."""

import io
import random
import shutil

import pandas as pd
import pytest
from Bio import Phylo

from annealogy import lineage, plotting, scoring, summary


def _results(n_per_year=12):
    rng = random.Random(0)
    rows = []
    for year in range(2015, 2021):
        for i in range(n_per_year):
            risk = rng.choice(["low", "low", "moderate", "high", "no_match", scoring.NOT_ASSESSABLE])
            amplified = risk in ("low", "moderate", "high")
            rows.append({
                "pair_id": "FluA", "genome_id": f"g{year}_{i}",
                "collection_date": f"{year}-06", "subtype": rng.choice(["H1N1", "H3N2", ""]),
                "overall_risk": risk, "covered": risk == "low",
                "amplicon_size": 106 if amplified else None,
                "fwd_risk": "high" if risk == "high" else ("low" if amplified else "no_match"),
                "rev_risk": "low" if amplified else "no_match",
                "probe_risk": "low" if amplified else "no_match",
            })
    df = pd.DataFrame(rows)
    df["year"] = pd.array([summary.collection_year(d) for d in df["collection_date"]], dtype="Int64")
    return df


def test_plot_temporal_writes_png(tmp_path):
    paths = plotting.plot_temporal(_results(), tmp_path / "out", min_n=10,
                                   taxon_name="Influenza A virus",
                                   genome_set="from all available up to 2026-11-27")
    assert paths == [tmp_path / "out_FluA_temporal.png"]
    assert paths[0].stat().st_size > 10_000


def test_plot_temporal_no_dates(tmp_path):
    df = _results()
    df["year"] = pd.array([None] * len(df), dtype="Int64")
    assert plotting.plot_temporal(df, tmp_path / "out", min_n=10,
                                  taxon_name="Influenza A virus",
                                  genome_set="from all available up to 2026-11-27") == []


@pytest.mark.parametrize("fraction, released_after, label", [
    (None, None, "from all available up to 2026-11-27"),
    (None, "2020-01-01", "from all available released 2020-01-01 to 2026-11-27"),
    (0.1, None, "from a random 10% subset of all available up to 2026-11-27"),
    (0.125, "2020-01-01",
     "from a random 12.5% subset of all available released 2020-01-01 to 2026-11-27"),
])
def test_genome_set_label(fraction, released_after, label):
    assert plotting.genome_set_label(fraction, released_after, "2026-11-27") == label


def test_genome_set_label_collected_after():
    assert plotting.genome_set_label(None, None, "2026-11-27", "2009-01-01") == \
        "from all available collected from 2009-01-01, up to 2026-11-27"
    assert plotting.genome_set_label(0.1, "2020-01-01", "2026-11-27", "2009-01-01") == \
        ("from a random 10% subset of all available collected from 2009-01-01, "
         "released 2020-01-01 to 2026-11-27")


def test_temporal_title():
    assert plotting.temporal_title("FluA", 3278, "Influenza A virus", "from all available") == \
        "FluA: PCR coverage over time (3,278 assessable Influenza A virus genomes, from all available)"


def test_temporal_title_splits_long_titles():
    label = plotting.genome_set_label(0.1, "2020-01-01", "2026-11-27")
    title = plotting.temporal_title("PIV3_HN", 3278, "Human respirovirus 3", label)
    assert title.split("\n") == [
        "PIV3_HN: PCR coverage over time (3,278 assessable Human respirovirus 3 genomes,",
        "from a random 10% subset of all available released 2020-01-01 to 2026-11-27)",
    ]


def _toy_tree():
    # clade (a1..a4) fully covered; clade (b1..b4) mostly failing
    nwk = "((a1:1,a2:1,a3:1,a4:1):5,(b1:1,b2:1,b3:1,b4:1):5);"
    return Phylo.read(io.StringIO(nwk), "newick")


def _toy_df():
    risks = {"a1": "low", "a2": "low", "a3": "low", "a4": "low",
             "b1": "high", "b2": "no_match", "b3": "high", "b4": "low"}
    return pd.DataFrame([{
        "pair_id": "p", "genome_id": g, "overall_risk": r, "subtype": "H3N2",
        "collection_date": "2024-01", "year": 2024, "amplicon_too_large": False,
        "fwd_risk": "high" if r == "high" else "low", "rev_risk": "low", "probe_risk": "low",
    } for g, r in risks.items()])


def test_poor_clades_finds_failing_lineage():
    clades = lineage.poor_clades(_toy_tree(), _toy_df(), min_clade=3, poor_coverage=50)
    assert len(clades) == 1
    c = clades[0]
    assert c["_tips"] == {"b1", "b2", "b3", "b4"}
    assert c["assessable"] == 4
    assert c["coverage_pct"] == 25.0
    assert c["main_failure"].startswith("fwd (2)")
    assert c["subtypes"] == "H3N2 (4)"


def test_poor_clades_respects_min_size():
    assert lineage.poor_clades(_toy_tree(), _toy_df(), min_clade=5, poor_coverage=50) == []


def test_branch_states_shared_risk_or_none():
    tree = _toy_tree()
    risk_of = _toy_df().set_index("genome_id")["overall_risk"].to_dict()
    states = plotting.branch_states(tree, risk_of)
    a_clade, b_clade = tree.root.clades
    assert states[id(a_clade)] == "low"
    assert states[id(b_clade)] is None
    assert states[id(tree.root)] is None
    tips = {t.name: states[id(t)] for t in tree.get_terminals()}
    assert tips == risk_of
    # a tip without a call makes its ancestors mixed
    del risk_of["a1"]
    assert plotting.branch_states(tree, risk_of)[id(a_clade)] is None


def test_plot_tree_writes_png(tmp_path):
    tree = _toy_tree()
    clades = lineage.poor_clades(tree, _toy_df(), min_clade=3, poor_coverage=50)
    path = tmp_path / "tree.png"
    plotting.plot_tree(tree, "p", _toy_df(), clades, path,
                       taxon_name="Influenza A virus", poor_coverage=50)
    assert path.stat().st_size > 5_000


@pytest.mark.skipif(lineage.find_mashtree() is None, reason="mashtree not installed")
def test_build_mashtree_groups_related_genomes(tmp_path):
    rng = random.Random(0)
    rand = lambda n: "".join(rng.choice("ACGT") for _ in range(n))

    def mutate(seq, rate):
        return "".join(rng.choice("ACGT") if rng.random() < rate else b for b in seq)

    base_a, base_b = rand(5000), rand(5000)
    seqs = {f"a{i}.1": mutate(base_a, 0.01) for i in range(3)}
    seqs |= {f"b{i}.1": mutate(base_b, 0.01) for i in range(3)}
    fna = tmp_path / "g.fna"
    fna.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
    genome_accs = {k.split(".")[0]: [k] for k in seqs}

    tree = lineage.build_mashtree(genome_accs, fna, tmp_path / "tree", lineage.find_mashtree(),
                                   threads=1)
    assert {t.name for t in tree.get_terminals()} == set(genome_accs)
    # after midpoint rooting the two lineages are the root's two children
    groups = [{t.name[0] for t in c.get_terminals()} for c in tree.root.clades]
    assert sorted(map(sorted, groups)) == [["a"], ["b"]]


def test_poor_clades_splits_mixed_clade():
    # a poor clade that contains a well-covered subclade is split so only the
    # failing lineage is reported
    nwk = "(((a1:1,a2:1,a3:1):1,(b1:1,b2:1,b3:1,b4:1,b5:1,b6:1):1):5,(c1:1,c2:1,c3:1):5);"
    tree = Phylo.read(io.StringIO(nwk), "newick")
    risks = {"a1": "low", "a2": "low", "a3": "low",
             **{f"b{i}": "high" for i in range(1, 7)},
             "c1": "low", "c2": "low", "c3": "low"}
    df = pd.DataFrame([{
        "pair_id": "p", "genome_id": g, "overall_risk": r, "subtype": "",
        "collection_date": "2024", "year": 2024, "amplicon_too_large": False,
        "fwd_risk": "high" if r == "high" else "low", "rev_risk": "low", "probe_risk": "low",
    } for g, r in risks.items()])
    [clade] = lineage.poor_clades(tree, df, min_clade=3, poor_coverage=50)
    assert clade["_tips"] == {f"b{i}" for i in range(1, 7)}
    assert clade["coverage_pct"] == 0.0


def test_poor_clades_attributes_aggregate_mismatches():
    # moderate genomes whose oligos are each low risk: >=3 mismatches in total
    df = _toy_df()
    df.loc[df["genome_id"].str.startswith("b"), ["overall_risk", "fwd_risk"]] = ["moderate", "low"]
    [c] = lineage.poor_clades(_toy_tree(), df, min_clade=3, poor_coverage=50)
    assert c["main_failure"] == "aggregate mismatches (4)"


def test_poor_clades_attributes_probe_not_binding():
    # the probe never binds inside the amplicon: high risk, blamed on the probe
    df = _toy_df()
    b = df["genome_id"].str.startswith("b")
    df.loc[b, ["overall_risk", "fwd_risk", "probe_risk"]] = ["high", "low", "no_match"]
    [c] = lineage.poor_clades(_toy_tree(), df, min_clade=3, poor_coverage=50)
    assert c["main_failure"] == "probe (4)"


def test_poor_clades_attributes_large_amplicon():
    df = _toy_df()
    b = df["genome_id"].str.startswith("b")
    df.loc[b, ["overall_risk", "fwd_risk", "amplicon_too_large"]] = ["high", "low", True]
    [c] = lineage.poor_clades(_toy_tree(), df, min_clade=3, poor_coverage=50)
    assert c["main_failure"] == "amplicon too large (4)"
