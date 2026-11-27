"""
Locus coverage check.

A genome with no amplicon is only evidence of assay failure if its sequences
actually span the target locus. Many NCBI virus records are partial (single
genes, or a subset of an isolate's segments), and every influenza segment is
flagged PARTIAL regardless, so completeness metadata cannot be used. Instead,
amplicons found in other genomes (with flanks) are aligned locally against all
sequences: a sequence spans the locus if some representative aligns across
the whole amplicon. Divergent primer sites sit inside the flanked query, so
they do not stop the local alignment extending across them.
"""

import collections
from pathlib import Path

from Bio import SeqIO

from primersweep.align import CIGAR_RE, SAM_FLAG_REVERSE, SAM_FLAG_UNMAPPED
from primersweep.utils import revcomp, run_cmd


def write_locus_queries(
    amplicons: dict[tuple[str, str], dict],
    genomes_fna: Path,
    query_fasta: Path,
    *,
    flank: int,
    max_reps: int,
) -> dict[str, tuple[str, int, int]]:
    """
    Write up to `max_reps` distinct amplicons per primer pair (most common
    first), each with `flank` bases either side, as local-alignment queries.

    Returns query_id -> (pair_id, core_start, core_end): 0-based inclusive
    amplicon coordinates within the query.
    """
    counts: dict[str, collections.Counter] = {}
    examples: dict[tuple[str, str], dict] = {}
    seqs = SeqIO.index(str(genomes_fna), "fasta")
    try:
        for (_, pair_id), amp in amplicons.items():
            seq = str(seqs[amp["accession"]].seq)
            core = seq[amp["amplicon_start"] - 1:amp["amplicon_end"]].upper()
            if amp["amplicon_strand"] == "-":
                core = revcomp(core)
            counts.setdefault(pair_id, collections.Counter())[core] += 1
            examples.setdefault((pair_id, core), amp)

        query_map: dict[str, tuple[str, int, int]] = {}
        with open(query_fasta, "w") as f:
            for pair_id, counter in counts.items():
                for i, (core, _) in enumerate(counter.most_common(max_reps)):
                    amp = examples[(pair_id, core)]
                    seq = str(seqs[amp["accession"]].seq)
                    lo = max(0, amp["amplicon_start"] - 1 - flank)
                    hi = min(len(seq), amp["amplicon_end"] + flank)
                    qid = f"{pair_id}__locus__{i}"
                    f.write(f">{qid}\n{seq[lo:hi]}\n")
                    core_start = amp["amplicon_start"] - 1 - lo
                    query_map[qid] = (pair_id, core_start,
                                      core_start + amp["amplicon_size"] - 1)
    finally:
        seqs.close()
    return query_map


def run_bowtie2_local(query_fasta: Path, index_prefix: Path, out_file: Path, *,
                      threads: int) -> None:
    """Local alignment of locus representatives; -a keeps every target sequence."""
    run_cmd([
        "bowtie2", "-x", str(index_prefix), "-f", "-U", str(query_fasta),
        "-S", str(out_file), "--local", "-a", "--no-unal", "--no-hd",
        "-p", str(threads),
    ])


def parse_locus_hits(sam_out: Path,
                     query_map: dict[str, tuple[str, int, int]]) -> set[tuple[str, str]]:
    """(accession, pair_id) pairs whose sequence spans the whole amplicon locus."""
    covered: set[tuple[str, str]] = set()
    with open(sam_out) as f:
        for line in f:
            if line.startswith("@"):
                continue
            parts = line.split("\t", 10)
            if len(parts) < 10 or parts[0] not in query_map:
                continue
            flag = int(parts[1])
            if flag & SAM_FLAG_UNMAPPED:
                continue
            pair_id, core_start, core_end = query_map[parts[0]]
            ops = CIGAR_RE.findall(parts[5])
            qlen = sum(int(n) for n, op in ops if op in "MIS=X")
            lead = int(ops[0][0]) if ops and ops[0][1] == "S" else 0
            trail = int(ops[-1][0]) if ops and ops[-1][1] == "S" else 0
            if flag & SAM_FLAG_REVERSE:
                # SEQ is the reverse complement of the query
                lead, trail = trail, lead
            if lead <= core_start and qlen - 1 - trail >= core_end:
                covered.add((parts[2], pair_id))
    return covered
