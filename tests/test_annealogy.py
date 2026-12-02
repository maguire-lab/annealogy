"""Unit tests for annealogy."""

import datetime
import json
import os
import random
import shutil
import subprocess
import zipfile
from pathlib import Path

import pandas as pd
import pytest
from click.testing import CliRunner

from annealogy import align, cli, download, locus, scoring, summary, utils
from annealogy import primers as prm

DATA = Path(__file__).parent / "data"

SCORE_MIN = "L,-0.6,-1.5"
DOWNLOAD_OPTS = dict(host="human", seed=None, subsample_threshold=1000,
                     subsample_fraction=0.1, batch_size=5000)
SUBSAMPLE_OPTS = dict(threshold=1000, fraction=0.1)


# --------------------------------------------------------------------------- #
# run_cmd
# --------------------------------------------------------------------------- #

def test_run_cmd_success():
    result = utils.run_cmd(["printf", "hello"])
    assert result.returncode == 0
    assert result.stdout == "hello"


def test_run_cmd_failure_exits():
    with pytest.raises(SystemExit):
        utils.run_cmd(["false"])


def test_run_cmd_no_check_returns_nonzero():
    result = utils.run_cmd(["false"], check=False)
    assert result.returncode != 0


def test_run_cmd_does_not_use_shell():
    # arguments are passed verbatim, not interpreted by a shell
    result = utils.run_cmd(["printf", "%s", "$(echo pwned); x"])
    assert result.stdout == "$(echo pwned); x"


# --------------------------------------------------------------------------- #
# parse_primers
# --------------------------------------------------------------------------- #

def _write_fasta(path: Path, records: dict[str, str]) -> Path:
    path.write_text("".join(f">{rid}\n{seq}\n" for rid, seq in records.items()))
    return path


def test_parse_primers_canonical_suffixes(tmp_path):
    fasta = _write_fasta(tmp_path / "p.fasta", {
        "amp_fwd": "acgt",
        "amp_rev": "ttgg",
        "amp_probe": "ccaa",
    })
    primers = prm.parse_primers(fasta)
    assert primers == {"amp": {"fwd": "ACGT", "rev": "TTGG", "probe": "CCAA"}}


def test_parse_primers_short_suffixes(tmp_path):
    fasta = _write_fasta(tmp_path / "p.fasta", {
        "amp_F": "acgt", "amp_R": "ttgg", "amp_P": "ccaa",
    })
    primers = prm.parse_primers(fasta)
    assert primers == {"amp": {"fwd": "ACGT", "rev": "TTGG", "probe": "CCAA"}}


def test_parse_primers_role_in_description(tmp_path):
    fasta = _write_fasta(tmp_path / "p.fasta", {
        "FluA 15plex FWD Matrix(M) WHO/CDC": "gaccratcctgtcacctctgac",
        "FluA 15plex REV Matrix(M) WHO/CDC": "agggcattytggacaaakcgtcta",
        "FluA 15plex Probe Matrix(M) WHO/CDC": "tgcagtcctcgctcactgggcacg",
    })
    assert prm.parse_primers(fasta) == {"FluA_15plex": {
        "fwd": "GACCRATCCTGTCACCTCTGAC",
        "rev": "AGGGCATTYTGGACAAAKCGTCTA",
        "probe": "TGCAGTCCTCGCTCACTGGGCACG",
    }}


def test_parse_primers_repo_test_file():
    primers = prm.parse_primers(DATA / "flua_15plex.fasta")
    assert set(primers) == {"FluA_15plex"}
    assert set(primers["FluA_15plex"]) == {"fwd", "rev", "probe"}


def test_parse_primers_ignores_single_letters_in_description(tmp_path):
    # "P" in "ribonuclease P" must not be read as the probe role
    fasta = _write_fasta(tmp_path / "p.fasta", {
        "RP 15plex FWD Human ribonuclease P CDC": "acgt",
        "RP 15plex REV Human ribonuclease P CDC": "ttgg",
    })
    assert prm.parse_primers(fasta) == {"RP_15plex": {"fwd": "ACGT", "rev": "TTGG"}}


def test_parse_primers_assays_sharing_first_word(tmp_path):
    # the full assay name (words before the role) keeps these apart
    fasta = _write_fasta(tmp_path / "p.fasta", {
        "COVID19 UTR FWD 5'UTR": "acgt", "COVID19 UTR REV 5'UTR": "ttgg",
        "COVID19 E FWD Envelope": "aacc", "COVID19 E REV Envelope": "ggtt",
    })
    assert set(prm.parse_primers(fasta)) == {"COVID19_UTR", "COVID19_E"}


@pytest.mark.parametrize("header, name", [
    ("RHINO/ENTERO Rh1 FWD 5'UTR", "RHINO_ENTERO_Rh1"),
    ("A(H3) HA FWD", "A_H3_HA"),
    ("A(H3)_fwd", "A_H3"),
    ("FluA_H1pdm-169.v2_fwd", "FluA_H1pdm-169.v2"),
])
def test_primer_role_safe_assay_names(header, name):
    assert prm.primer_role(header.split()[0], header) == (name, "fwd")


def test_parse_primers_uppercases(tmp_path):
    fasta = _write_fasta(tmp_path / "p.fasta", {"amp_fwd": "acGtRy", "amp_rev": "acgt"})
    assert prm.parse_primers(fasta)["amp"]["fwd"] == "ACGTRY"


@pytest.mark.parametrize("records, match", [
    ({"solo": "acgt"}, "Cannot determine role"),
    ({"amp 15plex FED x": "acgt"}, "Cannot determine role"),
    ({"amp_fwd": "acgt", "amp_F": "acgg", "amp_rev": "tt"}, "Duplicate fwd"),
    ({"amp_fwd": "acgt"}, "missing rev"),
    ({"amp_fwd": "ac-gt", "amp_rev": "tt"}, "invalid bases"),
    ({}, "No primers"),
])
def test_parse_primers_errors(tmp_path, records, match):
    fasta = _write_fasta(tmp_path / "p.fasta", records)
    with pytest.raises(prm.PrimerError, match=match):
        prm.parse_primers(fasta)


# --------------------------------------------------------------------------- #
# expand_iupac
# --------------------------------------------------------------------------- #

def test_expand_iupac_no_degenerate():
    assert prm.expand_iupac("ACGT") == ["ACGT"]


def test_expand_iupac_lowercases_input():
    assert prm.expand_iupac("acgt") == ["ACGT"]


def test_expand_iupac_single_degenerate_sorted():
    assert prm.expand_iupac("R") == ["A", "G"]
    assert prm.expand_iupac("Y") == ["C", "T"]


def test_expand_iupac_combinatorial():
    # Y = C/T, R = A/G -> 2 x 2 = 4 variants, deterministic order
    assert prm.expand_iupac("YR") == ["CA", "CG", "TA", "TG"]


def test_expand_iupac_n_expands_to_four():
    assert prm.expand_iupac("N") == ["A", "C", "G", "T"]


def test_expand_iupac_preserves_length():
    for variant in prm.expand_iupac("ACRYN"):
        assert len(variant) == 5


# --------------------------------------------------------------------------- #
# classify_mismatches
# --------------------------------------------------------------------------- #

def test_classify_no_mismatch_is_low():
    assert scoring.classify_mismatches([], 20) == "low"


def test_classify_primer_3prime_is_high():
    # primer_len 20 -> last 5 nt are positions >= 15
    assert scoring.classify_mismatches([16], 20, "primer") == "high"


def test_classify_probe_central_is_high():
    # probe central region is 5..(len-6) inclusive -> 5..14 for len 20
    assert scoring.classify_mismatches([10], 20, "probe") == "high"


def test_classify_probe_edge_is_not_high():
    assert scoring.classify_mismatches([4], 20, "probe") == "low"


def test_classify_aggregate_is_moderate():
    assert scoring.classify_mismatches([1, 2, 3], 20, "primer") == "moderate"


def test_classify_few_is_low():
    assert scoring.classify_mismatches([1, 2], 20, "primer") == "low"


# --------------------------------------------------------------------------- #
# build_bowtie2_index / run_bowtie2
# --------------------------------------------------------------------------- #

def test_build_bowtie2_index_issues_command(monkeypatch):
    calls = []
    monkeypatch.setattr(align, "run_cmd", lambda cmd, check=True: calls.append(cmd))
    align.build_bowtie2_index(Path("/work/genomes.fna"), Path("/work/idx"), threads=1)
    assert len(calls) == 1
    assert calls[0][0] == "bowtie2-build"
    assert calls[0][-2:] == ["/work/genomes.fna", "/work/idx"]


def test_run_bowtie2_builds_command(monkeypatch):
    captured = {}
    monkeypatch.setattr(align, "run_cmd", lambda cmd, check=True: captured.setdefault("cmd", cmd))
    align.run_bowtie2(Path("/q.fasta"), Path("/idx"), Path("/out.sam"), score_min=SCORE_MIN, threads=1)
    cmd = " ".join(captured["cmd"])
    assert "bowtie2 -x /idx" in cmd
    assert "-f -U /q.fasta" in cmd
    assert "-S /out.sam" in cmd
    assert "--end-to-end" in cmd
    assert "-a " in cmd
    assert f"--score-min {SCORE_MIN}" in cmd


def test_run_bowtie2_passes_custom_score_min(monkeypatch):
    captured = {}
    monkeypatch.setattr(align, "run_cmd", lambda cmd, check=True: captured.setdefault("cmd", cmd))
    align.run_bowtie2(Path("/q.fasta"), Path("/idx"), Path("/out.sam"), score_min="L,-1,-2", threads=1)
    assert "L,-1,-2" in captured["cmd"]


# --------------------------------------------------------------------------- #
# write_primer_queries (with IUPAC expansion)
# --------------------------------------------------------------------------- #

def test_write_primer_queries_plain(tmp_path):
    primers = {"amp": {"fwd": "ACGT", "rev": "TTGG"}}
    out = tmp_path / "q.fasta"
    id_map = align.write_primer_queries(primers, out, max_variants_warn=1024)

    assert id_map == {"amp__fwd__0": ("amp", "fwd"), "amp__rev__0": ("amp", "rev")}
    content = out.read_text()
    assert ">amp__fwd__0\nACGT\n" in content
    assert ">amp__rev__0\nTTGG\n" in content


def test_write_primer_queries_expands_degenerate(tmp_path):
    primers = {"amp": {"fwd": "ACR"}}  # R -> A/G : two variants
    out = tmp_path / "q.fasta"
    id_map = align.write_primer_queries(primers, out, max_variants_warn=1024)

    assert id_map == {"amp__fwd__0": ("amp", "fwd"), "amp__fwd__1": ("amp", "fwd")}
    content = out.read_text()
    assert ">amp__fwd__0\nACA\n" in content
    assert ">amp__fwd__1\nACG\n" in content


# --------------------------------------------------------------------------- #
# analyse_alignment (CIGAR + MD)
# --------------------------------------------------------------------------- #

def test_analyse_alignment_perfect():
    assert align.analyse_alignment("10M", "10") == ([], 0, 10, [])


def test_analyse_alignment_leading_mismatch():
    assert align.analyse_alignment("10M", "0A9") == ([0], 0, 10, [])


def test_analyse_alignment_trailing_mismatch():
    assert align.analyse_alignment("10M", "9A0") == ([9], 0, 10, [])


def test_analyse_alignment_multiple_mismatches():
    assert align.analyse_alignment("10M", "2A2A4") == ([2, 5], 0, 10, [])


def test_analyse_alignment_insertion():
    # 5M2I3M: read positions 5,6 inserted (no ref); ref span 8; indel size 2
    assert align.analyse_alignment("5M2I3M", "8") == ([], 2, 8, [])


def test_analyse_alignment_deletion():
    # 5M2D5M: 2 ref bases deleted; ref span 12; no mismatches
    assert align.analyse_alignment("5M2D5M", "5^AC5") == ([], 2, 12, [])


def test_analyse_alignment_mismatch_after_insertion():
    # read pos 2 mismatch; insertion of 2 read bases must not shift the MD walk
    assert align.analyse_alignment("4M2I4M", "2A5") == ([2], 2, 8, [])


def test_analyse_alignment_mismatch_after_deletion():
    # mismatch sits after a 2bp deletion; the deleted ref columns consume no
    # read base, so 4 matches + 1 match before the mismatch => read position 5
    assert align.analyse_alignment("4M2D6M", "4^AC1G4") == ([5], 2, 12, [])


def test_analyse_alignment_reference_n_kept_apart():
    # an N in the reference is reported separately from true mismatches
    assert align.analyse_alignment("10M", "2A3N3") == ([2], 0, 10, [6])


# --------------------------------------------------------------------------- #
# parse_sam_hits + score_genomes
# --------------------------------------------------------------------------- #

PRIMERS = {"amp": {"fwd": "ACGTACGTAC", "rev": "TTTTGGGGAA", "probe": "CCCCAAAAGG"}}
ID_MAP = {
    "amp__fwd__0": ("amp", "fwd"),
    "amp__rev__0": ("amp", "rev"),
    "amp__probe__0": ("amp", "probe"),
}
META = {"g1.1": {"genome_id": "g1.1", "date": "2021-01-01", "segment": ""}}

FLAG_FWD = 0
FLAG_REV = 16


def _sam(qname, flag, rname, pos, md, cigar="10M", seq="ACGTACGTAC"):
    return "\t".join(str(x) for x in [
        qname, flag, rname, pos, 255, cigar, "*", 0, 0,
        seq, "I" * len(seq), f"MD:Z:{md}",
    ])


def _score(tmp_path, sam_rows, primers=PRIMERS, id_map=ID_MAP, meta=META, skip_ref_n=False):
    sam = tmp_path / "b.sam"
    sam.write_text("@HD\tVN:1.0\n" + "".join(r + "\n" for r in sam_rows))
    hits = align.parse_sam_hits(sam, id_map, skip_ref_n=skip_ref_n)
    amplicons = scoring.best_amplicons(hits, primers, meta, max_amplicon=1000)
    return scoring.score_genomes(amplicons, primers, meta)


# Perfect assay on the + strand: fwd 100-109, probe 150-159, rev 200-209
FWD_OK = _sam("amp__fwd__0", FLAG_FWD, "g1.1", 100, "10")
PROBE_OK = _sam("amp__probe__0", FLAG_FWD, "g1.1", 150, "10")
REV_OK = _sam("amp__rev__0", FLAG_REV, "g1.1", 200, "10")


def test_score_no_hits_is_no_match(tmp_path):
    [r] = _score(tmp_path, [])
    assert r["overall_risk"] == "no_match"
    assert r["covered"] is False
    assert r["fwd_risk"] == "no_match"


def test_score_skips_unmapped(tmp_path):
    [r] = _score(tmp_path, [_sam("amp__fwd__0", 4, "*", 0, "0", cigar="*"), REV_OK])
    assert r["overall_risk"] == "no_match"


def test_score_perfect_match_covered(tmp_path):
    [r] = _score(tmp_path, [FWD_OK, PROBE_OK, REV_OK])
    assert r["overall_risk"] == "low"
    assert r["covered"] is True
    assert r["amplicon_size"] == 110          # fwd_start 100 .. rev_end 209
    assert r["fwd_mismatches"] == 0
    assert r["accession"] == "g1.1"
    assert r["date"] == "2021-01-01"


def test_score_target_on_minus_strand(tmp_path):
    # rev primer on + strand upstream, fwd primer on - strand downstream
    [r] = _score(tmp_path, [
        _sam("amp__rev__0", FLAG_FWD, "g1.1", 100, "10"),
        _sam("amp__probe__0", FLAG_REV, "g1.1", 150, "10"),
        _sam("amp__fwd__0", FLAG_REV, "g1.1", 300, "10"),
    ])
    assert r["overall_risk"] == "low"
    assert r["amplicon_size"] == 210


def test_score_single_primer_is_not_covered(tmp_path):
    # a clean fwd hit without a rev partner cannot amplify
    [r] = _score(tmp_path, [FWD_OK, PROBE_OK])
    assert r["overall_risk"] == "no_match"
    assert r["covered"] is False


def test_score_primers_on_same_strand_do_not_pair(tmp_path):
    [r] = _score(tmp_path, [FWD_OK, _sam("amp__rev__0", FLAG_FWD, "g1.1", 200, "10")])
    assert r["overall_risk"] == "no_match"


def test_score_primers_facing_away_do_not_pair(tmp_path):
    [r] = _score(tmp_path, [
        _sam("amp__fwd__0", FLAG_FWD, "g1.1", 300, "10"),
        _sam("amp__rev__0", FLAG_REV, "g1.1", 100, "10"),
    ])
    assert r["overall_risk"] == "no_match"


def test_score_large_amplicon_is_high(tmp_path):
    [r] = _score(tmp_path, [
        _sam("amp__fwd__0", FLAG_FWD, "g1.1", 1, "10"),
        _sam("amp__probe__0", FLAG_FWD, "g1.1", 500, "10"),
        _sam("amp__rev__0", FLAG_REV, "g1.1", 1091, "10"),
    ])
    assert r["amplicon_size"] == 1100
    assert r["amplicon_too_large"] is True
    assert r["overall_risk"] == "high"
    assert r["covered"] is False


def test_score_3prime_mismatch_high(tmp_path):
    [r] = _score(tmp_path, [_sam("amp__fwd__0", FLAG_FWD, "g1.1", 100, "9A0"),
                            PROBE_OK, REV_OK])
    assert r["fwd_mismatches"] == 1
    assert r["fwd_risk"] == "high"
    assert r["overall_risk"] == "high"


def test_score_insertion_is_high(tmp_path):
    [r] = _score(tmp_path, [_sam("amp__fwd__0", FLAG_FWD, "g1.1", 100, "9", cigar="5M1I4M"),
                            PROBE_OK, REV_OK])
    assert r["fwd_risk"] == "high"
    assert r["fwd_mismatches"] == 1   # 0 substitutions + 1 indel base
    assert r["overall_risk"] == "high"


def test_score_deletion_is_high(tmp_path):
    [r] = _score(tmp_path, [_sam("amp__fwd__0", FLAG_FWD, "g1.1", 100, "5^GG5", cigar="5M2D5M"),
                            PROBE_OK, REV_OK])
    assert r["fwd_risk"] == "high"
    assert r["fwd_mismatches"] == 2   # 2 deleted bases


def test_score_reverse_strand_3prime_flip(tmp_path):
    # rev primer on minus strand: a mismatch at SEQ offset 0 is the primer's
    # 3' end (position len-1) -> high risk after coordinate flip
    [r] = _score(tmp_path, [FWD_OK, PROBE_OK, _sam("amp__rev__0", FLAG_REV, "g1.1", 200, "0G9")])
    assert r["rev_risk"] == "high"


def test_score_reverse_strand_5prime_flip(tmp_path):
    # mismatch at SEQ offset 9 maps to primer position 0 (5' end) -> low risk
    [r] = _score(tmp_path, [FWD_OK, PROBE_OK, _sam("amp__rev__0", FLAG_REV, "g1.1", 200, "9G0")])
    assert r["rev_risk"] == "low"
    assert r["rev_mismatches"] == 1


@pytest.mark.parametrize("skip_ref_n, risk, mismatches", [(False, "high", 1), (True, "low", 0)])
def test_score_reference_n(tmp_path, skip_ref_n, risk, mismatches):
    # N in the reference at the fwd primer's 3' end
    fwd_n = _sam("amp__fwd__0", FLAG_FWD, "g1.1", 100, "9N0")
    [r] = _score(tmp_path, [fwd_n, PROBE_OK, REV_OK], skip_ref_n=skip_ref_n)
    assert (r["fwd_risk"], r["fwd_mismatches"]) == (risk, mismatches)
    assert "ref_n" not in r


def test_report_ref_n(caplog):
    caplog.set_level("INFO", logger="annealogy")
    amplicons = {("g1", "amp"): {"ref_n": 2}, ("g2", "amp"): {"ref_n": 0},
                 ("g3", "amp"): {"ref_n": 1}}
    cli.report_ref_n(amplicons, skip_ref_n=False)
    assert "amp: in 2 genome(s) the oligos bind over N bases" in caplog.text
    assert "WARNING" in caplog.text
    caplog.clear()
    cli.report_ref_n(amplicons, skip_ref_n=True)
    assert "amp: ignored N bases in the reference under the oligos in 2 genome(s)" in caplog.text


def test_score_aggregate_mismatches_moderate(tmp_path):
    # one low-risk 5' mismatch in each oligo: 3 in aggregate -> moderate
    [r] = _score(tmp_path, [
        _sam("amp__fwd__0", FLAG_FWD, "g1.1", 100, "0T9"),
        _sam("amp__probe__0", FLAG_FWD, "g1.1", 150, "0A9"),
        _sam("amp__rev__0", FLAG_REV, "g1.1", 200, "9G0"),
    ])
    assert (r["fwd_risk"], r["rev_risk"], r["probe_risk"]) == ("low", "low", "low")
    assert r["overall_risk"] == "moderate"
    assert r["covered"] is False


def test_score_probe_outside_amplicon_is_high(tmp_path):
    [r] = _score(tmp_path, [FWD_OK, REV_OK, _sam("amp__probe__0", FLAG_FWD, "g1.1", 500, "10")])
    assert r["probe_risk"] == "no_match"
    assert r["overall_risk"] == "high"


def test_score_pair_without_probe(tmp_path):
    primers = {"amp": {"fwd": "ACGTACGTAC", "rev": "TTTTGGGGAA"}}
    [r] = _score(tmp_path, [FWD_OK, REV_OK], primers=primers)
    assert r["probe_risk"] == "n/a"
    assert r["overall_risk"] == "low"


def test_score_keeps_best_site(tmp_path):
    # two fwd sites; the one forming the cleaner amplicon wins
    [r] = _score(tmp_path, [
        _sam("amp__fwd__0", FLAG_FWD, "g1.1", 90, "2A2A4"),
        FWD_OK, PROBE_OK, REV_OK,
    ])
    assert r["fwd_mismatches"] == 0


def test_score_best_across_expanded_variants(tmp_path):
    id_map = {**ID_MAP, "amp__fwd__1": ("amp", "fwd")}
    [r] = _score(tmp_path, [
        _sam("amp__fwd__0", FLAG_FWD, "g1.1", 100, "5A4"),
        _sam("amp__fwd__1", FLAG_FWD, "g1.1", 100, "10"),
        PROBE_OK, REV_OK,
    ], id_map=id_map)
    assert r["fwd_mismatches"] == 0


def test_score_segmented_genome_one_row(tmp_path):
    # two segments of one isolate: only seg7 carries the target
    meta = {
        "seg4.1": {"genome_id": "A/x/1", "date": "2020-03-01", "segment": "4"},
        "seg7.1": {"genome_id": "A/x/1", "date": "2020-01-01", "segment": "7"},
    }
    rows = _score(tmp_path, [
        _sam("amp__fwd__0", FLAG_FWD, "seg4.1", 100, "10"),   # stray hit
        _sam("amp__fwd__0", FLAG_FWD, "seg7.1", 100, "10"),
        _sam("amp__probe__0", FLAG_FWD, "seg7.1", 150, "10"),
        _sam("amp__rev__0", FLAG_REV, "seg7.1", 200, "10"),
    ], meta=meta)
    assert len(rows) == 1
    assert rows[0]["genome_id"] == "A/x/1"
    assert rows[0]["accession"] == "seg7.1"
    assert rows[0]["covered"] is True
    assert rows[0]["date"] == "2020-01-01"   # earliest segment release


# --------------------------------------------------------------------------- #
# summarise_results
# --------------------------------------------------------------------------- #

def _make_rows():
    return [
        {"pair_id": "amp", "genome_id": "g1", "collection_date": "2021-01",
         "overall_risk": "low", "covered": True},
        {"pair_id": "amp", "genome_id": "g2", "collection_date": "2022",
         "overall_risk": "high", "covered": False},
        {"pair_id": "amp", "genome_id": "g3", "collection_date": "2022-05-01",
         "overall_risk": scoring.NOT_ASSESSABLE, "covered": False},
    ]


def test_summarise_results_returns_dataframe():
    df = summary.summarise_results(_make_rows())
    assert isinstance(df, pd.DataFrame)
    assert len(df) == 3
    assert df["covered"].sum() == 1


def test_summarise_results_adds_year_column():
    df = summary.summarise_results(_make_rows())
    assert set(df["year"]) == {2021, 2022}


def test_summarise_results_reports_coverage(capsys):
    summary.summarise_results(_make_rows())
    out = capsys.readouterr().out
    assert "coverage_pct" in out
    assert "50.0" in out
    assert "Temporal Trends" in out


def test_summarise_results_no_dates(capsys):
    rows = [dict(r, collection_date="") for r in _make_rows()]
    summary.summarise_results(rows)
    assert "Temporal Trends" not in capsys.readouterr().out


# --------------------------------------------------------------------------- #
# download_genomes
# --------------------------------------------------------------------------- #

SUMMARY = [
    {"accession": "CY1.1", "release_date": "2019-05-06T00:00:00Z",
     "segment": "4", "isolate": {"name": "A/x/1", "collection_date": "2018-12"},
     "virus": {"tax_id": 2955291, "organism_name": "Influenza A virus (A/x/1(H3N2))",
               "lineage": [{"name": "Viruses", "tax_id": 10239},
                           {"name": "Influenza A virus", "tax_id": 11320}]}},
    {"accession": "CY2.1", "release_date": "2019-05-07T00:00:00Z",
     "segment": "7", "isolate": {"name": "A/x/1", "collection_date": "2018-12"}},
    {"accession": "MN3.1", "release_date": "2021-01-01T00:00:00Z",
     "isolate": {"name": "unsegmented"}},
    {"accession": "GONE.1", "release_date": "2021-01-01T00:00:00Z"},
]


def _fake_datasets(calls, summary=SUMMARY, unavailable=("GONE.1",), headers=None):
    """Fake `datasets`; `headers` gives FASTA descriptions by accession."""
    headers = headers or {}

    def fake_run_cmd(cmd, check=True):
        calls.append(cmd)
        if cmd[:4] == ["datasets", "summary", "virus", "genome"]:
            stdout = "\n".join(json.dumps(r) for r in summary)
            return subprocess.CompletedProcess(cmd, 0, stdout, "")
        if cmd[:4] == ["datasets", "download", "virus", "genome"]:
            accs = Path(cmd[cmd.index("--inputfile") + 1]).read_text().split()
            zip_path = Path(cmd[cmd.index("--filename") + 1])
            with zipfile.ZipFile(zip_path, "w") as zf:
                zf.writestr("ncbi_dataset/data/genomic.fna", "".join(
                    f">{a} {headers.get(a, 'Influenza A virus (A/x/1(H3N2)) segment')}"
                    f"\nACGTACGT\n"
                    for a in accs if a not in unavailable))
            return subprocess.CompletedProcess(cmd, 0, "", "")
        raise AssertionError(f"unexpected command: {cmd}")
    return fake_run_cmd


def test_download_genomes(monkeypatch, tmp_path):
    calls = []
    monkeypatch.setattr(download, "run_cmd", _fake_datasets(calls))
    genomes = download.download_genomes("11320", "2019-01-01", False, tmp_path,
                                        **DOWNLOAD_OPTS)
    meta, fna = genomes.metadata, genomes.fasta
    assert genomes.subsampled is False                # 3 genomes, threshold 1000
    assert genomes.taxon_name == "Influenza A virus"  # from the records' lineage
    assert genomes.list_date == datetime.date.today().isoformat()

    summary_cmd = calls[0]
    assert summary_cmd[summary_cmd.index("--host") + 1] == "human"
    assert summary_cmd[summary_cmd.index("--released-after") + 1] == "2019-01-01"

    assert set(meta) == {"CY1.1", "CY2.1", "MN3.1"}   # GONE.1 not downloaded
    assert meta["CY1.1"]["genome_id"] == meta["CY2.1"]["genome_id"] == "A/x/1"
    assert meta["MN3.1"]["genome_id"] == "MN3.1"      # unsegmented: own genome
    assert meta["CY1.1"]["date"] == "2019-05-06"
    assert meta["CY1.1"]["collection_date"] == "2018-12"
    assert meta["CY1.1"]["subtype"] == "H3N2"
    assert set(download.fasta_headers(fna)) == {"CY1.1", "CY2.1", "MN3.1"}
    assert not (tmp_path / "batch.zip").exists()      # cleaned up


def test_download_genomes_reports_subsampling(monkeypatch, tmp_path):
    # 3 genomes over a threshold of 1: half are kept, rounded up to 2
    monkeypatch.setattr(download, "run_cmd", _fake_datasets([]))
    opts = dict(DOWNLOAD_OPTS, subsample_threshold=1, subsample_fraction=0.5)
    genomes = download.download_genomes("11320", None, False, tmp_path, **opts)
    meta = genomes.metadata
    assert genomes.subsampled is True
    assert len({m["genome_id"] for m in meta.values()}) <= 2


def test_download_genomes_reuses_cache(monkeypatch, tmp_path):
    calls = []
    monkeypatch.setattr(download, "run_cmd", _fake_datasets(calls))
    first = download.download_genomes("11320", None, False, tmp_path, **DOWNLOAD_OPTS)
    n_calls = len(calls)
    second = download.download_genomes("11320", None, False, tmp_path, **DOWNLOAD_OPTS)
    assert len(calls) == n_calls                      # no new datasets calls
    assert first == second


@pytest.mark.parametrize("taxon, name", [
    ("2955291", "Influenza A virus (A/x/1(H3N2))"),   # the record's own virus
    ("11320", "Influenza A virus"),                   # an ancestor
    ("12345", "taxon 12345"),                         # not found
    ("sars-cov-2", "sars-cov-2"),                     # already a name
])
def test_fetch_virus_metadata_taxon_name(monkeypatch, taxon, name):
    monkeypatch.setattr(download, "run_cmd", _fake_datasets([]))
    assert download.fetch_virus_metadata(taxon, "human", None)[1] == name


def test_cached_genome_list_keeps_its_download_date(monkeypatch, tmp_path):
    monkeypatch.setattr(download, "run_cmd", _fake_datasets([]))
    download.fetch_virus_metadata("11320", "human", None, tmp_path)
    [cache] = tmp_path.glob("summary_*.jsonl")
    cache.with_suffix(".date").write_text("2026-09-23\n")
    assert download.fetch_virus_metadata("11320", "human", None, tmp_path)[2] == "2026-09-23"
    # caches without a .date file fall back to when the list was written
    cache.with_suffix(".date").unlink()
    written = datetime.datetime(2026, 8, 1, 12).timestamp()
    os.utime(cache, (written, written))
    assert download.fetch_virus_metadata("11320", "human", None, tmp_path)[2] == "2026-08-01"


def test_subtype_hint():
    assert download.subtype_hint("PZ1.1 Influenza A virus (A/MN/1/2026(H3N2)) segment 7") == "H3N2"
    assert download.subtype_hint("MN3.1 Severe acute respiratory syndrome coronavirus 2") == ""


def test_download_genomes_no_genomes_exits(monkeypatch, tmp_path):
    monkeypatch.setattr(download, "run_cmd", _fake_datasets([], summary=[]))
    with pytest.raises(SystemExit):
        download.download_genomes("12345", None, False, tmp_path, **DOWNLOAD_OPTS)


# --------------------------------------------------------------------------- #
# Influenza subtype and segment selection
# --------------------------------------------------------------------------- #

def test_influenza_query():
    assert download.influenza_query("11320", "H1N1", ["4", "6"], "2025-01-31") == (
        'txid11320[Organism:exp] AND txid11308[Organism:exp] AND '
        '("serotype H1N1"[Text Word] OR "H1N1 subtype"[Organism:exp]) AND '
        '("segment 4"[Text Word] OR "segment 6"[Text Word]) AND '
        '2025/01/31:3000[PDAT]')
    assert download.influenza_query("Influenza B virus", None, ["7"]) == (
        '"Influenza B virus"[Organism:exp] AND txid11308[Organism:exp] AND '
        '("segment 7"[Text Word])')


class _Response:
    def __init__(self, text):
        self.text = text

    def __enter__(self):
        return self

    def __exit__(self, *_):
        return False

    def read(self):
        return self.text.encode()


def _fake_eutils(monkeypatch, responses):
    """Serve `responses` (text, or an exception to raise) to E-utilities
    requests in turn; returns the decoded request parameters."""
    import urllib.parse
    requests = []

    def urlopen(url, data, timeout):
        requests.append((url.rsplit("/", 1)[1],
                         dict(urllib.parse.parse_qsl(data.decode()))))
        response = responses.pop(0)
        if isinstance(response, Exception):
            raise response
        return _Response(response)

    monkeypatch.setattr(download.urllib.request, "urlopen", urlopen)
    monkeypatch.setattr(download.time, "sleep", lambda s: None)
    return requests


ESEARCH = json.dumps({"esearchresult": {"count": "3", "querykey": "1", "webenv": "W"}})


def test_entrez_accessions_pages_and_retries(monkeypatch):
    monkeypatch.setattr(download, "EFETCH_PAGE", 2)
    monkeypatch.delenv("NCBI_API_KEY", raising=False)
    requests = _fake_eutils(monkeypatch, [
        ESEARCH,
        "PV1.1\nPV2.1\n",
        '{"error": "API rate limit exceeded"}',     # error page: retried
        OSError("connection reset"),               # network failure: retried
        "PV3.1\nPV2.1\n",                          # overlapping page: deduplicated
    ])
    assert download.entrez_accessions("q") == ["PV1.1", "PV2.1", "PV3.1"]
    endpoints = [e for e, _ in requests]
    assert endpoints == ["esearch.fcgi"] + ["efetch.fcgi"] * 4
    assert requests[0][1]["term"] == "q"
    assert requests[0][1]["tool"] == "annealogy"
    assert "api_key" not in requests[0][1]
    assert [p["retstart"] for _, p in requests[1:]] == ["0", "2", "2", "2"]
    assert all(p["WebEnv"] == "W" for _, p in requests[1:])


def test_entrez_accessions_gives_up(monkeypatch):
    _fake_eutils(monkeypatch, ["not json"] * (download.EUTILS_RETRIES + 1))
    with pytest.raises(SystemExit):
        download.entrez_accessions("q")


def test_entrez_accessions_uses_api_key(monkeypatch):
    monkeypatch.setenv("NCBI_API_KEY", "secret")
    requests = _fake_eutils(monkeypatch, [json.dumps({"esearchresult": {
        "count": "0", "querykey": "1", "webenv": "W"}})])
    assert download.entrez_accessions("q") == []
    assert requests[0][1]["api_key"] == "secret"


FLU_LINEAGE = {"tax_id": 11320, "organism_name": "Influenza A virus",
               "lineage": [{"name": "Influenza A virus", "tax_id": 11320}]}
FLU_SUMMARY = [
    {"accession": "H1a.1", "release_date": "2026-01-02T00:00:00Z", "segment": "4",
     "isolate": {"name": "A/a/2025", "collection_date": "2025-12"}, "virus": FLU_LINEAGE,
     "host": {"organism_name": "Homo sapiens", "tax_id": 9606,
              "lineage": [{"name": "Homo sapiens", "tax_id": 9606}]}},
    {"accession": "H1b.1", "release_date": "2026-01-02T00:00:00Z", "segment": "4",
     "isolate": {"name": "A/b/2025"}, "virus": FLU_LINEAGE},
    # another segment of A/b/2025 that the text search matched
    {"accession": "H1c.1", "release_date": "2026-01-02T00:00:00Z", "segment": "7",
     "isolate": {"name": "A/b/2025"}, "virus": FLU_LINEAGE},
    # named as H3N2 in its FASTA header
    {"accession": "H3.1", "release_date": "2026-01-02T00:00:00Z", "segment": "4",
     "isolate": {"name": "A/c/2025"}, "virus": FLU_LINEAGE},
]
FLU_HEADERS = {
    "H1a.1": "Influenza A virus (A/a/2025(H1N1)) segment 4",
    "H1b.1": "Influenza A virus (A/b/2025) segment 4",      # no subtype named
    "H3.1": "Influenza A virus (A/c/2025(H3N2)) segment 4",
}


def test_download_genomes_influenza(monkeypatch, tmp_path):
    calls, queries = [], []
    monkeypatch.setattr(download, "run_cmd",
                        _fake_datasets(calls, FLU_SUMMARY, headers=FLU_HEADERS))
    monkeypatch.setattr(download, "entrez_accessions",
                        lambda q: queries.append(q) or [r["accession"] for r in FLU_SUMMARY])
    genomes = download.download_genomes("11320", "2026-01-01", False, tmp_path,
                                        subtype="H1N1", segments=("4",), **DOWNLOAD_OPTS)

    assert queries == [download.influenza_query("11320", "H1N1", ["4"], "2026-01-01")]
    summary_cmd = calls[0]
    assert summary_cmd[:5] == ["datasets", "summary", "virus", "genome", "accession"]
    assert summary_cmd[summary_cmd.index("--host") + 1] == "human"
    assert summary_cmd[summary_cmd.index("--released-after") + 1] == "2026-01-01"

    # H1c.1 is segment 7; H3.1 is named H3N2
    assert set(genomes.metadata) == {"H1a.1", "H1b.1"}
    assert {m["subtype"] for m in genomes.metadata.values()} == {"H1N1"}
    assert genomes.metadata["H1a.1"]["genome_id"] == "A/a/2025"
    assert genomes.taxon_name == "Influenza A virus H1N1 (segment 4)"

    # the cached list is kept apart from the plain taxon's, without host lineages
    [cache] = tmp_path.glob("summary_*.jsonl")
    assert cache.name != f"summary_{utils.cache_key('11320', 'human', '2026-01-01')}.jsonl"
    assert "lineage" not in json.loads(cache.read_text().splitlines()[0])["host"]


def test_download_genomes_influenza_none_found(monkeypatch, tmp_path, caplog):
    calls = []
    monkeypatch.setattr(download, "run_cmd", _fake_datasets(calls))
    monkeypatch.setattr(download, "entrez_accessions", lambda q: [])
    with pytest.raises(SystemExit):
        download.download_genomes("11216", None, False, tmp_path,
                                  segments=("4",), **DOWNLOAD_OPTS)
    assert calls == []                         # nothing to summarise
    assert "only apply to influenza" in caplog.text


def test_download_genomes_warns_on_subtype_taxon(monkeypatch, tmp_path, caplog):
    lineage = {"tax_id": 641809, "organism_name": "Influenza A virus (A/x/2009(H1N1))",
               "lineage": [{"name": "Influenza A virus", "tax_id": 11320},
                           {"name": "H1N1 subtype", "tax_id": 114727}]}
    summary = [dict(FLU_SUMMARY[0], virus=lineage)]
    monkeypatch.setattr(download, "run_cmd",
                        _fake_datasets([], summary, headers=FLU_HEADERS))
    monkeypatch.setattr(download, "entrez_accessions", lambda q: ["H1a.1"])
    genomes = download.download_genomes("114727", None, False, tmp_path,
                                        subtype="H1N1", **DOWNLOAD_OPTS)
    assert "is a subtype taxon" in caplog.text
    assert genomes.taxon_name == "H1N1 subtype"


@pytest.mark.parametrize("date, cutoff, kept", [
    ("2009-04-15", "2009-01-01", True),
    ("2008-12-31", "2009-01-01", False),
    ("2009", "2009-01-01", True),               # all of 2009 is after the cutoff
    ("2009", "2009-06-01", False),              # may be before it
    ("2009-06", "2009-06-01", True),
    ("2009-05", "2009-06-01", False),
    ("", "2009-01-01", False),                  # no collection date
])
def test_collected_on_or_after(date, cutoff, kept):
    assert download.collected_on_or_after(date, cutoff) is kept


def test_download_genomes_collected_after(monkeypatch, tmp_path, caplog):
    # CY1.1/CY2.1 (A/x/1) were collected 2018-12; MN3.1 and GONE.1 have no collection date
    caplog.set_level("INFO", logger="annealogy")
    monkeypatch.setattr(download, "run_cmd", _fake_datasets([]))
    genomes = download.download_genomes("11320", None, False, tmp_path,
                                        collected_after="2018-12-01", **DOWNLOAD_OPTS)
    assert set(genomes.metadata) == {"CY1.1", "CY2.1"}
    assert "1 of 3 genomes were collected on or after 2018-12-01" in caplog.text
    with pytest.raises(SystemExit):
        download.download_genomes("11320", None, False, tmp_path,
                                  collected_after="2019-01-01", **DOWNLOAD_OPTS)


def test_influenza_label():
    assert download.influenza_label("Influenza A virus", None, ()) == "Influenza A virus"
    assert download.influenza_label("Influenza A virus", "H3N2", ("4", "6")) == \
        "Influenza A virus H3N2 (segments 4, 6)"


def _meta(n, segments=1):
    return {f"acc{g}_{s}": {"genome_id": f"g{g}", "date": "", "segment": str(s) if segments > 1 else ""}
            for g in range(n) for s in range(segments)}


def test_subsample_below_threshold_keeps_all():
    meta = _meta(1000)
    assert download.subsample_genomes(meta, False, 1, **SUBSAMPLE_OPTS) == meta


def test_subsample_ten_percent_of_genomes():
    meta = _meta(2000, segments=2)
    sub = download.subsample_genomes(meta, False, 1, **SUBSAMPLE_OPTS)
    genomes = {m["genome_id"] for m in sub.values()}
    assert len(genomes) == 200
    assert len(sub) == 400                     # segments kept together


def test_subsample_seed_is_reproducible():
    meta = _meta(2000)
    assert download.subsample_genomes(meta, False, 7, **SUBSAMPLE_OPTS) == \
        download.subsample_genomes(meta, False, 7, **SUBSAMPLE_OPTS)


def test_subsample_all_genomes():
    meta = _meta(2000)
    assert download.subsample_genomes(meta, True, 1, **SUBSAMPLE_OPTS) == meta


# --------------------------------------------------------------------------- #
# Integration: real bowtie2 against synthetic genomes
# --------------------------------------------------------------------------- #

@pytest.mark.skipif(shutil.which("bowtie2") is None, reason="bowtie2 not installed")
def test_bowtie2_integration(tmp_path):
    rng = random.Random(0)
    rand = lambda n: "".join(rng.choice("ACGT") for _ in range(n))
    fwd, probe, rev = rand(22), rand(24), rand(22)
    primers = {"amp": {"fwd": fwd, "rev": rev, "probe": probe}}

    def genome(f):
        return rand(100) + f + rand(80) + probe + rand(80) + utils.revcomp(rev) + rand(100)

    # g2 carries a 3'-terminal mismatch in the fwd site; g3 has the target
    # reverse-complemented; g4 lacks the target entirely
    fwd_3p = fwd[:-1] + {"A": "C", "C": "G", "G": "T", "T": "A"}[fwd[-1]]
    seqs = {"g1.1": genome(fwd), "g2.1": genome(fwd_3p),
            "g3.1": utils.revcomp(genome(fwd)), "g4.1": rand(400)}
    fna = tmp_path / "genomes.fna"
    fna.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
    meta = {k: {"genome_id": k, "date": "", "segment": ""} for k in seqs}

    align.build_bowtie2_index(fna, tmp_path / "idx", threads=1)
    id_map = align.write_primer_queries(primers, tmp_path / "q.fasta", max_variants_warn=1024)
    align.run_bowtie2(tmp_path / "q.fasta", tmp_path / "idx", tmp_path / "out.sam",
                      score_min=SCORE_MIN, threads=1)
    hits = align.parse_sam_hits(tmp_path / "out.sam", id_map)
    amplicons = scoring.best_amplicons(hits, primers, meta, max_amplicon=1000)
    rows = {r["genome_id"]: r for r in scoring.score_genomes(amplicons, primers, meta)}

    amplicon = 22 + 80 + 24 + 80 + 22
    assert rows["g1.1"]["overall_risk"] == "low"
    assert rows["g1.1"]["amplicon_size"] == amplicon
    assert rows["g2.1"]["fwd_risk"] == "high"
    assert rows["g2.1"]["fwd_mismatches"] == 1
    assert rows["g3.1"]["overall_risk"] == "low"
    assert rows["g3.1"]["amplicon_size"] == amplicon
    assert rows["g4.1"]["overall_risk"] == "no_match"


# --------------------------------------------------------------------------- #
# Locus coverage (not_assessable vs no_match)
# --------------------------------------------------------------------------- #

def test_score_not_assessable_without_locus(tmp_path):
    sam = tmp_path / "b.sam"
    sam.write_text("")
    hits = align.parse_sam_hits(sam, ID_MAP)
    amplicons = scoring.best_amplicons(hits, PRIMERS, META, max_amplicon=1000)
    [r] = scoring.score_genomes(amplicons, PRIMERS, META,
                                locus_covered=set())
    assert r["overall_risk"] == scoring.NOT_ASSESSABLE
    assert r["covered"] is False


def test_score_no_match_when_locus_sequenced(tmp_path):
    # the genome's segment 7 spans the locus but no amplicon forms
    meta = {
        "seg4.1": {"genome_id": "A/x/1", "date": "", "segment": "4"},
        "seg7.1": {"genome_id": "A/x/1", "date": "", "segment": "7"},
    }
    [r] = scoring.score_genomes({}, PRIMERS, meta, locus_covered={("seg7.1", "amp")})
    assert r["overall_risk"] == "no_match"


def _locus_sam(qid, flag, rname, cigar):
    return "\t".join(map(str, [qid, flag, rname, 1, 255, cigar, "*", 0, 0, "*", "*"]))


@pytest.mark.parametrize("flag, cigar, covered", [
    (0, "200M", True),              # whole query aligned
    (0, "60S140M", False),          # clipped into the amplicon's start
    (0, "40S160M", True),           # only flank clipped
    (0, "150M50S", True),           # amplicon ends at 149: only flank clipped
    (0, "140M60S", False),          # clipped into the amplicon's end
    (16, "50S150M", True),          # reverse: SEQ-leading clip is query's 3' flank
    (16, "60S140M", False),         # reverse: clip reaches amplicon end
    (0, "50M2D100M50S", True),      # deletions don't consume query
])
def test_parse_locus_hits(tmp_path, flag, cigar, covered):
    # 200 bp query: 50 bp flank, amplicon at 50..149, 50 bp flank
    sam = tmp_path / "l.sam"
    sam.write_text(_locus_sam("amp__locus__0", flag, "seg7.1", cigar) + "\n")
    result = locus.parse_locus_hits(sam, {"amp__locus__0": ("amp", 50, 149)})
    assert (("seg7.1", "amp") in result) is covered


@pytest.mark.skipif(shutil.which("bowtie2") is None, reason="bowtie2 not installed")
def test_locus_check_integration(tmp_path):
    rng = random.Random(1)
    rand = lambda n: "".join(rng.choice("ACGT") for _ in range(n))
    fwd, probe, rev = rand(22), rand(24), rand(22)
    primers = {"amp": {"fwd": fwd, "rev": rev, "probe": probe}}
    left, mid1, mid2, right = rand(300), rand(80), rand(80), rand(300)
    target = left + fwd + mid1 + probe + mid2 + utils.revcomp(rev) + right

    def mutate(seq, every=3):
        return "".join({"A": "C", "C": "G", "G": "T", "T": "A"}[b] if i % every == 0 else b
                       for i, b in enumerate(seq))

    seqs = {
        # isolate 1: segment 7 carries a clean target, plus an unrelated segment
        "i1s7.1": target, "i1s4.1": rand(600),
        # isolate 2: locus sequenced but both primer sites destroyed
        "i2s7.1": left + mutate(fwd) + mid1 + probe + mid2 + mutate(utils.revcomp(rev)) + right,
        # isolate 3: only segment 4 sequenced
        "i3s4.1": rand(600),
        # isolate 4: partial segment 7 that stops inside the amplicon
        "i4s7.1": left + fwd + mid1[:40],
    }
    fna = tmp_path / "genomes.fna"
    fna.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
    meta = {k: {"genome_id": k[:2], "date": "", "segment": k[3]} for k in seqs}

    align.build_bowtie2_index(fna, tmp_path / "idx", threads=1)
    id_map = align.write_primer_queries(primers, tmp_path / "q.fasta", max_variants_warn=1024)
    align.run_bowtie2(tmp_path / "q.fasta", tmp_path / "idx", tmp_path / "out.sam",
                      score_min=SCORE_MIN, threads=1)
    hits = align.parse_sam_hits(tmp_path / "out.sam", id_map)
    amplicons = scoring.best_amplicons(hits, primers, meta, max_amplicon=1000)
    query_map = locus.write_locus_queries(amplicons, fna, tmp_path / "loci.fasta",
                                          flank=50, max_reps=50)
    locus.run_bowtie2_local(tmp_path / "loci.fasta", tmp_path / "idx", tmp_path / "loci.sam",
                            threads=1)
    covered = locus.parse_locus_hits(tmp_path / "loci.sam", query_map)
    rows = {r["genome_id"]: r for r in scoring.score_genomes(amplicons, primers, meta, covered)}

    assert rows["i1"]["overall_risk"] == "low"
    assert rows["i1"]["accession"] == "i1s7.1"
    assert rows["i2"]["overall_risk"] == "no_match"
    assert rows["i3"]["overall_risk"] == scoring.NOT_ASSESSABLE
    assert rows["i4"]["overall_risk"] == scoring.NOT_ASSESSABLE


# --------------------------------------------------------------------------- #
# Summary statistics
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("date, year", [
    ("2021-03-04", 2021), ("2021-03", 2021), ("2021", 2021), ("", None), ("unknown", None),
])
def test_collection_year(date, year):
    assert summary.collection_year(date) == year


def test_wilson_interval():
    lo, hi = summary.wilson_interval(50, 100)
    assert lo == pytest.approx(0.4038, abs=1e-3)
    assert hi == pytest.approx(0.5962, abs=1e-3)
    assert summary.wilson_interval(0, 10)[0] == 0.0


def test_risk_table_excludes_not_assessable():
    df = pd.DataFrame(_make_rows())
    [row] = summary.risk_table(df, ["pair_id"]).to_dict("records")
    assert row["assessable"] == 2
    assert row[scoring.NOT_ASSESSABLE] == 1
    assert row["coverage_pct"] == 50.0


# --------------------------------------------------------------------------- #
# main (CLI wiring)
# --------------------------------------------------------------------------- #

def _patch_pipeline(monkeypatch, tmp_path):
    seen = {}

    def fake_download(taxon_id, released_after, all_genomes, workdir, host, seed, **kw):
        seen.update(workdir=workdir, released_after=released_after, host=host, seed=seed,
                    subtype=kw.get("subtype"), segments=kw.get("segments"),
                    collected_after=kw.get("collected_after"))
        meta = {"g1.1": {"genome_id": "g1.1", "date": "2021-01-01", "segment": ""}}
        return download.GenomeSet(meta, workdir / "g.fna", "Test virus", False, "2026-09-23")

    monkeypatch.setattr(cli, "download_genomes", fake_download)
    monkeypatch.setattr(cli, "build_bowtie2_index", lambda *a, **k: None)
    monkeypatch.setattr(cli, "run_bowtie2", lambda *a, **k: None)
    monkeypatch.setattr(cli, "parse_sam_hits", lambda *a, **k: {})
    return seen


def test_main_end_to_end(monkeypatch, tmp_path):
    fasta = _write_fasta(tmp_path / "primers.fasta", {
        "amp_fwd": "ACGTACGTAC", "amp_rev": "TTTTGGGGAA",
    })
    output = tmp_path / "results.tsv"
    seen = _patch_pipeline(monkeypatch, tmp_path)

    result = CliRunner().invoke(cli.main, [
        str(fasta), "12345", "-o", str(output),
        "--released-after", "2020-01-01", "--seed", "3",
    ])

    assert result.exit_code == 0, result.output
    assert seen["released_after"] == "2020-01-01"
    assert seen["host"] == "human"
    assert seen["seed"] == 3
    assert not seen["workdir"].exists()        # temp dir removed
    df = pd.read_csv(output, sep="\t")
    assert df.iloc[0]["pair_id"] == "amp"
    # no amplicon and no evidence the locus was sequenced
    assert df.iloc[0]["overall_risk"] == scoring.NOT_ASSESSABLE


def test_main_keeps_workdir(monkeypatch, tmp_path):
    fasta = _write_fasta(tmp_path / "primers.fasta", {
        "amp_fwd": "ACGTACGTAC", "amp_rev": "TTTTGGGGAA",
    })
    seen = _patch_pipeline(monkeypatch, tmp_path)
    workdir = tmp_path / "db"
    result = CliRunner().invoke(cli.main, [
        str(fasta), "12345", "-o", str(tmp_path / "r.tsv"), "--workdir", str(workdir),
    ])
    assert result.exit_code == 0, result.output
    assert seen["workdir"] == workdir
    assert seen["seed"] == 0                   # fixed default seed
    assert workdir.exists()


def test_main_influenza_options(monkeypatch, tmp_path):
    fasta = _write_fasta(tmp_path / "primers.fasta", {
        "amp_fwd": "ACGTACGTAC", "amp_rev": "TTTTGGGGAA",
    })
    seen = _patch_pipeline(monkeypatch, tmp_path)
    result = CliRunner().invoke(cli.main, [
        str(fasta), "11320", "-o", str(tmp_path / "r.tsv"),
        "--subtype", "h1n1", "--segment", "4", "-g", "6", "--collected-after", "2009-01-01",
    ])
    assert result.exit_code == 0, result.output
    assert seen["subtype"] == "H1N1"
    assert seen["segments"] == ("4", "6")
    assert seen["collected_after"] == "2009-01-01"


@pytest.mark.parametrize("args", [["--subtype", "H1"], ["--subtype", "B/Victoria"],
                                  ["--segment", "9"]])
def test_main_rejects_bad_influenza_options(tmp_path, args):
    fasta = _write_fasta(tmp_path / "p.fasta", {"amp_fwd": "ACGT", "amp_rev": "ACGT"})
    result = CliRunner().invoke(cli.main, [str(fasta), "11320", *args])
    assert result.exit_code != 0


def test_main_rejects_bad_date(tmp_path):
    fasta = _write_fasta(tmp_path / "p.fasta", {"amp_fwd": "ACGT", "amp_rev": "ACGT"})
    result = CliRunner().invoke(cli.main, [str(fasta), "1", "--released-after", "last week"])
    assert result.exit_code != 0


def test_main_no_primers_exits(tmp_path):
    empty = tmp_path / "empty.fasta"
    empty.write_text("")
    result = CliRunner().invoke(cli.main, [str(empty), "12345"])
    assert result.exit_code != 0
    assert "No primers" in result.output


def test_main_warns_when_pair_never_amplifies(monkeypatch, tmp_path, caplog):
    fasta = _write_fasta(tmp_path / "primers.fasta", {
        "amp_fwd": "ACGTACGTAC", "amp_rev": "TTTTGGGGAA",
    })
    _patch_pipeline(monkeypatch, tmp_path)
    result = CliRunner().invoke(cli.main, [str(fasta), "12345", "-o", str(tmp_path / "r.tsv")])
    assert result.exit_code == 0, result.output
    assert "amp: no genome forms an amplicon" in caplog.text
