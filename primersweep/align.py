"""bowtie2 alignment of primers against genomes and SAM parsing."""

import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

from primersweep.primers import expand_iupac
from primersweep.utils import logger, run_cmd

SAM_FLAG_UNMAPPED = 4
SAM_FLAG_REVERSE = 16

CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
_MD_RE = re.compile(r"(\d+)|(\^[A-Za-z]+)|([A-Za-z])")


def build_bowtie2_index(genomes_fna: Path, index_prefix: Path, *, threads: int) -> None:
    run_cmd(["bowtie2-build", "--quiet", "--threads", str(threads),
             str(genomes_fna), str(index_prefix)])


def write_primer_queries(
    primers: dict[str, dict[str, str]], query_fasta: Path, *, max_variants_warn: int,
) -> dict[str, tuple[str, str]]:
    """
    Write every primer (IUPAC-expanded) to a FASTA for bowtie2.

    Returns read_id -> (pair_id, role). Each degenerate primer contributes one
    read per concrete variant; all variants of a primer map back to the same
    (pair_id, role) so the best hit per location can be selected later.
    Primers expanding to more than `max_variants_warn` variants are still
    aligned but logged so the cost is visible.
    """
    id_map: dict[str, tuple[str, str]] = {}
    with open(query_fasta, "w") as f:
        for pair_id, pair in primers.items():
            for role, seq in pair.items():
                variants = expand_iupac(seq)
                if len(variants) > max_variants_warn:
                    logger.warning(
                        f"Primer {pair_id}/{role} is highly degenerate: {len(variants)} variants",
                    )
                for i, variant in enumerate(variants):
                    qid = f"{pair_id}__{role}__{i}"
                    f.write(f">{qid}\n{variant}\n")
                    id_map[qid] = (pair_id, role)
    return id_map


def run_bowtie2(
    query_fasta: Path,
    index_prefix: Path,
    out_file: Path,
    *,
    score_min: str,
    threads: int,
) -> None:
    """
    Align short primers against the genome index with bowtie2 in end-to-end mode.

    * ``--end-to-end`` aligns the whole primer (no soft-clipping), so terminal
      3' mismatches are scored rather than trimmed away.
    * bowtie2 is gapped, so insertions/deletions under a primer are reported as
      indels (always high-risk per spec) instead of being lost.
    * ``--score-min`` is typically relaxed (see the CLI's --score-min) so
      divergent primers with several mismatches still align and surface as
      high/moderate risk rather than no_match. Spurious hits this admits are
      discarded unless they form a valid amplicon (see evaluate_pair).
    * ``-N 1 -L 10`` increases seeding sensitivity for short, mismatch-bearing
      primers; ``-a`` reports every alignment so every candidate binding site
      is available for amplicon pairing.
    """
    run_cmd([
        "bowtie2", "-x", str(index_prefix), "-f", "-U", str(query_fasta),
        "-S", str(out_file), "--end-to-end", "-a", "-N", "1", "-L", "10",
        "--score-min", score_min, "--no-unal", "--no-hd", "-p", str(threads),
    ])


def analyse_alignment(cigar: str, md: str) -> tuple[list[int], int, int, list[int]]:
    """
    Combine a SAM CIGAR and MD tag into:

    * mismatch positions (0-based) along the aligned read in forward-reference
      orientation,
    * the number of inserted/deleted bases (indel size),
    * the reference span (bases of reference consumed by the alignment), and
    * read positions opposite an N in the reference (bowtie2 stores every
      ambiguous reference base as N), kept apart from the mismatches.

    Insertions consume read but not reference (skipped by MD); deletions consume
    reference but not read (appear as ``^bases`` in MD). The MD walk therefore
    steps over reference-aligned columns while read positions are tracked from
    the CIGAR.
    """
    aligned_read_pos: list[Optional[int]] = []  # read pos per ref-aligned column
    read_pos = 0
    indel_bases = 0
    ref_len = 0

    for length_s, op in CIGAR_RE.findall(cigar):
        length = int(length_s)
        if op in ("M", "=", "X"):
            aligned_read_pos.extend(range(read_pos, read_pos + length))
            read_pos += length
            ref_len += length
        elif op == "I":
            read_pos += length
            indel_bases += length
        elif op in ("D", "N"):
            aligned_read_pos.extend([None] * length)
            ref_len += length
            if op == "D":
                indel_bases += length
        elif op == "S":  # soft clip (not expected in end-to-end) consumes read
            read_pos += length

    positions: list[int] = []
    ref_n: list[int] = []
    col = 0
    for num, deletion, mismatch in _MD_RE.findall(md):
        if num:
            col += int(num)
        elif deletion:
            col += len(deletion) - 1  # number of deleted reference bases
        elif mismatch:  # the reference base
            if 0 <= col < len(aligned_read_pos):
                rp = aligned_read_pos[col]
                if rp is not None:
                    (ref_n if mismatch in "Nn" else positions).append(rp)
            col += 1

    return sorted(positions), indel_bases, ref_len, sorted(ref_n)


@dataclass
class Hit:
    """One oligo binding site on one sequence (1-based inclusive coordinates)."""
    strand: str
    start: int
    end: int
    mm_positions: list[int] = field(default_factory=list)  # primer 5'->3'
    indel_bases: int = 0
    ref_n: int = 0  # oligo bases opposite an N in the reference

    @property
    def edits(self) -> int:
        return len(self.mm_positions) + self.indel_bases


def parse_sam_hits(
    sam_out: Path,
    id_map: dict[str, tuple[str, str]],
    *,
    skip_ref_n: bool = False,
) -> dict[tuple[str, str], dict[str, list[Hit]]]:
    """
    Parse bowtie2 SAM into (accession, pair_id) -> role -> binding sites.

    Oligo bases opposite an N in the reference count as mismatches unless
    `skip_ref_n`; either way they are tallied in `Hit.ref_n`. Degenerate
    variants of one primer hitting the same site are collapsed to the variant
    with the fewest edits.
    """
    sites: dict[tuple[str, str, str, str, int], Hit] = {}

    with open(sam_out) as f:
        for line in f:
            if line.startswith("@"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 11:
                continue

            qid = parts[0]
            flag = int(parts[1])
            if flag & SAM_FLAG_UNMAPPED or qid not in id_map:
                continue

            pair_id, role = id_map[qid]
            acc = parts[2]
            pos = int(parts[3])  # 1-based leftmost reference position
            primer_len = len(parts[9])  # SEQ: the whole primer (end-to-end)
            reverse = bool(flag & SAM_FLAG_REVERSE)

            md = next(
                (tag[5:] for tag in parts[11:] if tag.startswith("MD:Z:")), ""
            )
            positions, indel_bases, ref_len, ref_n = analyse_alignment(parts[5], md)
            if not skip_ref_n:
                positions = sorted(positions + ref_n)

            # MD/CIGAR run along the forward-strand alignment; map back to primer
            # 5'->3' coordinates (reverse-strand hits are flipped).
            if reverse:
                positions = sorted(primer_len - 1 - p for p in positions)

            hit = Hit("-" if reverse else "+", pos, pos + ref_len - 1,
                      positions, indel_bases, len(ref_n))
            key = (acc, pair_id, role, hit.strand, hit.start)
            if key not in sites or hit.edits < sites[key].edits:
                sites[key] = hit

    hits: dict[tuple[str, str], dict[str, list[Hit]]] = {}
    for (acc, pair_id, role, _, _), hit in sites.items():
        hits.setdefault((acc, pair_id), {}).setdefault(role, []).append(hit)
    return hits
