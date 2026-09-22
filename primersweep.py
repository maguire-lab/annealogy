#!/usr/bin/env python
"""
Evaluate primer scoring and coverage across viral genomes of a given taxon.
"""

import collections
import hashlib
import itertools
import json
import logging
import math
import os
import random
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
import zipfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

import click
import pandas as pd
from Bio import SeqIO

logger = logging.getLogger("primersweep")

# If a taxon has more genomes than this, subsample SUBSAMPLE_FRACTION of them
# unless --all-genomes is given.
SUBSAMPLE_THRESHOLD = 1000
SUBSAMPLE_FRACTION = 0.1

# Accessions per `datasets download` request.
DOWNLOAD_BATCH_SIZE = 5000

# Amplicons longer than this are high risk.
MAX_AMPLICON = 1000

# Risk levels for genomes whose sequences span the target locus. no_match means
# the assay does not amplify/detect it.
RISK_LEVELS = ("low", "moderate", "high", "no_match")
RISK_RANK = {level: rank for rank, level in enumerate(RISK_LEVELS)}
# The genome's sequences do not span the target locus (e.g. the target segment
# or gene was not sequenced); excluded from coverage denominators.
NOT_ASSESSABLE = "not_assessable"


class PrimerError(ValueError):
    """Raised for malformed or ambiguous primer input."""


def run_cmd(cmd: list[str], check: bool = True) -> subprocess.CompletedProcess:
    logger.debug(f"Running command: {shlex.join(cmd)}")
    result = subprocess.run(cmd, capture_output=True, text=True)
    if check and result.returncode != 0:
        logger.error(f"Error running: {shlex.join(cmd)}")
        logger.error(result.stderr)
        sys.exit(1)
    return result


# --------------------------------------------------------------------------- #
# Genome download
# --------------------------------------------------------------------------- #

def _cache_key(*parts) -> str:
    return hashlib.sha1("\x1f".join(map(str, parts)).encode()).hexdigest()[:12]


def fetch_virus_metadata(taxon_id: str,
                         host: str,
                         updated_since: Optional[str],
                         cache_dir: Optional[Path] = None) -> dict[str, dict]:
    """
    Fetch per-sequence metadata for all virus genomes of `taxon_id` from a given
    host via `datasets summary virus genome`.

    Returns accession -> {genome_id, date, collection_date, segment}. Segments
    of a segmented virus (e.g. influenza) share a genome_id (the isolate name)
    so coverage is evaluated per genome rather than per segment; unsegmented
    sequences are their own genome.

    The raw summary is cached in `cache_dir` (large taxa take many minutes).
    """
    cache = None
    if cache_dir is not None:
        cache = cache_dir / f"summary_{_cache_key(taxon_id, host, updated_since)}.jsonl"

    if cache is not None and cache.exists():
        logger.info(f"Using cached genome list {cache}")
        lines = cache.read_text().splitlines()
    else:
        cmd = ["datasets", "summary", "virus", "genome", "taxon", str(taxon_id),
               "--host", host, "--as-json-lines"]
        if updated_since:
            cmd += ["--released-after", updated_since]
        logger.info(f"Fetching virus genome list for taxon {taxon_id} (host: {host})...")
        stdout = run_cmd(cmd).stdout
        if cache is not None:
            cache.write_text(stdout)
        lines = stdout.splitlines()

    metadata: dict[str, dict] = {}
    for line in lines:
        if not line.strip():
            continue
        try:
            rec = json.loads(line)
        except json.JSONDecodeError:
            logger.warning(f"Skipping unparseable summary line: {line[:80]}")
            continue
        acc = rec.get("accession")
        if not acc:
            continue
        segment = rec.get("segment") or ""
        isolate = rec.get("isolate") or {}
        name = isolate.get("name") or ""
        metadata[acc] = {
            "genome_id": name if (segment and name) else acc,
            "date": (rec.get("release_date") or "")[:10],
            "collection_date": isolate.get("collection_date") or "",
            "segment": segment,
        }
    return metadata


def subsample_genomes(metadata: dict[str, dict],
                      all_genomes: bool,
                      seed: Optional[int]) -> dict[str, dict]:
    """Subsample whole genomes (all segments kept together) per the spec."""
    genome_ids = sorted({m["genome_id"] for m in metadata.values()})
    total = len(genome_ids)
    logger.info(f"Found {total} genomes ({len(metadata)} sequences).")

    if all_genomes or total <= SUBSAMPLE_THRESHOLD:
        return metadata

    n = math.ceil(total * SUBSAMPLE_FRACTION)
    logger.info(f"Randomly subsampling {n} genomes ({SUBSAMPLE_FRACTION:.0%}); "
                f"use --all-genomes to evaluate all {total}.")
    keep = set(random.Random(seed).sample(genome_ids, n))
    return {acc: m for acc, m in metadata.items() if m["genome_id"] in keep}


def download_sequences(accessions: list[str], genomes_fna: Path) -> Path:
    """Download nucleotide accessions into a single FASTA."""
    workdir = genomes_fna.parent
    acc_file = workdir / "accessions.txt"
    zip_path = workdir / "batch.zip"
    partial = genomes_fna.with_suffix(".partial")

    n_batches = math.ceil(len(accessions) / DOWNLOAD_BATCH_SIZE)
    with open(partial, "wb") as out:
        for i in range(0, len(accessions), DOWNLOAD_BATCH_SIZE):
            acc_file.write_text("\n".join(accessions[i:i + DOWNLOAD_BATCH_SIZE]) + "\n")
            logger.info(f"Downloading batch {i // DOWNLOAD_BATCH_SIZE + 1}/{n_batches}...")
            run_cmd(["datasets", "download", "virus", "genome", "accession",
                     "--inputfile", str(acc_file), "--include", "genome",
                     "--filename", str(zip_path), "--no-progressbar"])
            with zipfile.ZipFile(zip_path) as zf:
                for name in zf.namelist():
                    if name.endswith((".fna", ".fasta")):
                        with zf.open(name) as src:
                            shutil.copyfileobj(src, out)
            zip_path.unlink()
    acc_file.unlink()
    partial.rename(genomes_fna)  # only a complete download is reused
    return genomes_fna


def fasta_headers(fasta_path: Path) -> dict[str, str]:
    """Sequence ID -> full header line of a FASTA, without parsing sequences."""
    headers = {}
    with open(fasta_path) as f:
        for line in f:
            if line.startswith(">"):
                header = line[1:].strip()
                headers[header.split(None, 1)[0]] = header
    return headers


_SUBTYPE_RE = re.compile(r"\((H\d{1,2}N\d{1,2})\)")


def subtype_hint(description: str) -> str:
    """Influenza subtype (e.g. H3N2) from an NCBI FASTA header, if present."""
    m = _SUBTYPE_RE.search(description)
    return m.group(1) if m else ""


def download_genomes(taxon_id: str,
                     updated_since: Optional[str],
                     all_genomes: bool,
                     workdir: Path,
                     host: str = "human",
                     seed: Optional[int] = None) -> tuple[dict[str, dict], Path]:
    """
    Download genomes of `taxon_id` isolated from `host` into `workdir`.

    Optionally only genomes released on/after `updated_since`. If more than
    SUBSAMPLE_THRESHOLD genomes exist, a random SUBSAMPLE_FRACTION of them is
    used unless `all_genomes`. A previous download of the same accessions in
    `workdir` is reused.

    Returns (accession -> metadata for downloaded sequences, genomes FASTA).
    """
    metadata = fetch_virus_metadata(taxon_id, host, updated_since, workdir)
    if not metadata:
        logger.error(f"No virus genomes found for taxon {taxon_id} (host: {host}).")
        sys.exit(1)

    metadata = subsample_genomes(metadata, all_genomes, seed)
    accessions = sorted(metadata)
    genomes_fna = workdir / f"genomes_{_cache_key(*accessions)}.fna"
    if genomes_fna.exists():
        logger.info(f"Using cached genomes {genomes_fna}")
    else:
        download_sequences(accessions, genomes_fna)

    headers = fasta_headers(genomes_fna)
    missing = set(metadata) - headers.keys()
    if missing:
        logger.warning(f"{len(missing)} accessions were not returned by NCBI "
                       f"and are excluded.")
    for acc, meta in metadata.items():
        meta["subtype"] = subtype_hint(headers.get(acc, ""))
    return {acc: m for acc, m in metadata.items() if acc in headers}, genomes_fna


# --------------------------------------------------------------------------- #
# Primers
# --------------------------------------------------------------------------- #

IUPAC: dict[str, set[str]] = {
    "A": {"A"}, "C": {"C"}, "G": {"G"}, "T": {"T"}, "U": {"T"},
    "R": {"A", "G"}, "Y": {"C", "T"}, "S": {"G", "C"}, "W": {"A", "T"},
    "K": {"G", "T"}, "M": {"A", "C"}, "B": {"C", "G", "T"},
    "D": {"A", "G", "T"}, "H": {"A", "C", "T"}, "V": {"A", "C", "G"},
    "N": {"A", "C", "G", "T"},
}

# Role suffixes accepted at the end of a primer ID (e.g. amp_fwd, amp_F).
ID_ROLE_ALIASES = {
    "fwd": "fwd", "f": "fwd", "fw": "fwd", "forward": "fwd",
    "rev": "rev", "r": "rev", "rv": "rev", "reverse": "rev",
    "probe": "probe", "p": "probe", "prb": "probe",
}
# Role words accepted in the FASTA description (e.g. ">FluA 15plex FWD ...").
# Single letters are excluded as they occur in ordinary descriptions.
DESC_ROLE_ALIASES = {k: v for k, v in ID_ROLE_ALIASES.items() if len(k) > 1}

_ID_ROLE_RE = re.compile(r"(.+)[_\-]([A-Za-z]+)")


def primer_role(record_id: str, description: str) -> tuple[str, str]:
    """
    Determine (pair_id, role) of a primer from its FASTA header.

    Either the ID ends in a role suffix (``amp_fwd``, ``amp_R``) or the first
    word of the description after the ID names the role (``>amp 15plex FWD``).
    """
    m = _ID_ROLE_RE.fullmatch(record_id)
    if m and m.group(2).lower() in ID_ROLE_ALIASES:
        return m.group(1), ID_ROLE_ALIASES[m.group(2).lower()]
    for word in description.split()[1:]:
        if word.lower() in DESC_ROLE_ALIASES:
            return record_id, DESC_ROLE_ALIASES[word.lower()]
    raise PrimerError(f"Cannot determine role (fwd/rev/probe) of primer "
                      f"'{description}'")


def parse_primers(fasta_path: Path) -> dict[str, dict[str, str]]:
    """Parse primer fasta. Returns dict: pair_id -> {fwd: seq, rev: seq[, probe: seq]}."""
    primers: dict[str, dict[str, str]] = {}
    for rec in SeqIO.parse(fasta_path, "fasta"):
        pair_id, role = primer_role(rec.id, rec.description)
        seq = str(rec.seq).upper()
        invalid = set(seq) - IUPAC.keys()
        if not seq or invalid:
            raise PrimerError(f"Primer '{rec.description}' has invalid bases: "
                              f"{''.join(sorted(invalid)) or '(empty)'}")
        pair = primers.setdefault(pair_id, {})
        if role in pair:
            raise PrimerError(f"Duplicate {role} primer for pair '{pair_id}'")
        pair[role] = seq

    if not primers:
        raise PrimerError("No primers parsed from FASTA.")
    for pair_id, pair in primers.items():
        missing = {"fwd", "rev"} - pair.keys()
        if missing:
            raise PrimerError(f"Pair '{pair_id}' is missing {'/'.join(sorted(missing))} primer")
    return primers


# A primer with more degenerate positions than this expands to a large number of
# concrete sequences; we still align them all but warn so the cost is visible.
MAX_VARIANTS_WARN = 1024

# Default bowtie2 end-to-end minimum-score function. Relaxed relative to the
# bowtie2 default (L,-0.6,-0.6) so that divergent primers with several mismatches
# (or a small indel) still align and are scored as high/moderate risk rather
# than dropped as no_match. With the default mismatch penalty of 6, this admits
# roughly 5 mismatches on a 20 nt primer and ~7 on a 30 nt primer.
DEFAULT_SCORE_MIN = "L,-0.6,-1.5"


def expand_iupac(seq: str) -> list[str]:
    """
    Expand a primer containing IUPAC degenerate bases into every concrete ACGT
    sequence it represents.

    bowtie2 aligns only A/C/G/T (degenerate codes would otherwise be treated as
    mismatches), so each variant is aligned separately and the best hit per
    location is kept downstream. Expansion is deterministic.
    """
    options = [sorted(IUPAC.get(base, {base})) for base in seq.upper()]
    return ["".join(combo) for combo in itertools.product(*options)]


def classify_mismatches(mm_positions: list[int],
                        primer_len: int,
                        region_type: str = "primer") -> str:
    """
    Risk of substitutions in one oligo (positions are 0-based, 5'->3').

    High: within the last 5 nt of a primer's 3' end, or in the central probe
    region (more than 5 nt from either end). Moderate: >=3 mismatches.
    """
    if not mm_positions:
        return "low"
    for pos in mm_positions:
        if region_type == "primer" and pos >= primer_len - 5:
            return "high"
        if region_type == "probe" and 5 <= pos <= primer_len - 6:
            return "high"
    if len(mm_positions) >= 3:
        return "moderate"
    return "low"


# --------------------------------------------------------------------------- #
# Alignment
# --------------------------------------------------------------------------- #

def build_bowtie2_index(genomes_fna: Path, index_prefix: Path) -> None:
    threads = os.cpu_count() or 4
    run_cmd(["bowtie2-build", "--quiet", "--threads", str(threads),
             str(genomes_fna), str(index_prefix)])


def write_primer_queries(
    primers: dict[str, dict[str, str]], query_fasta: Path
) -> dict[str, tuple[str, str]]:
    """
    Write every primer (IUPAC-expanded) to a FASTA for bowtie2.

    Returns read_id -> (pair_id, role). Each degenerate primer contributes one
    read per concrete variant; all variants of a primer map back to the same
    (pair_id, role) so the best hit per location can be selected later.
    """
    id_map: dict[str, tuple[str, str]] = {}
    with open(query_fasta, "w") as f:
        for pair_id, pair in primers.items():
            for role, seq in pair.items():
                variants = expand_iupac(seq)
                if len(variants) > MAX_VARIANTS_WARN:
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
    score_min: str = DEFAULT_SCORE_MIN,
) -> None:
    """
    Align short primers against the genome index with bowtie2 in end-to-end mode.

    * ``--end-to-end`` aligns the whole primer (no soft-clipping), so terminal
      3' mismatches are scored rather than trimmed away.
    * bowtie2 is gapped, so insertions/deletions under a primer are reported as
      indels (always high-risk per spec) instead of being lost.
    * ``--score-min`` is relaxed (see DEFAULT_SCORE_MIN) so divergent primers
      with several mismatches still align and surface as high/moderate risk
      rather than no_match. Spurious hits this admits are discarded unless
      they form a valid amplicon (see evaluate_pair).
    * ``-N 1 -L 10`` increases seeding sensitivity for short, mismatch-bearing
      primers; ``-a`` reports every alignment so every candidate binding site
      is available for amplicon pairing.
    """
    threads = os.cpu_count() or 4
    run_cmd([
        "bowtie2", "-x", str(index_prefix), "-f", "-U", str(query_fasta),
        "-S", str(out_file), "--end-to-end", "-a", "-N", "1", "-L", "10",
        "--score-min", score_min, "--no-unal", "--no-hd", "-p", str(threads),
    ])


SAM_FLAG_UNMAPPED = 4
SAM_FLAG_REVERSE = 16

_CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
_MD_RE = re.compile(r"(\d+)|(\^[A-Za-z]+)|([A-Za-z])")


def analyse_alignment(cigar: str, md: str) -> tuple[list[int], int, int]:
    """
    Combine a SAM CIGAR and MD tag into:

    * mismatch positions (0-based) along the aligned read in forward-reference
      orientation,
    * the number of inserted/deleted bases (indel size), and
    * the reference span (bases of reference consumed by the alignment).

    Insertions consume read but not reference (skipped by MD); deletions consume
    reference but not read (appear as ``^bases`` in MD). The MD walk therefore
    steps over reference-aligned columns while read positions are tracked from
    the CIGAR.
    """
    aligned_read_pos: list[Optional[int]] = []  # read pos per ref-aligned column
    read_pos = 0
    indel_bases = 0
    ref_len = 0

    for length_s, op in _CIGAR_RE.findall(cigar):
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
    col = 0
    for num, deletion, mismatch in _MD_RE.findall(md):
        if num:
            col += int(num)
        elif deletion:
            col += len(deletion) - 1  # number of deleted reference bases
        elif mismatch:
            if 0 <= col < len(aligned_read_pos):
                rp = aligned_read_pos[col]
                if rp is not None:
                    positions.append(rp)
            col += 1

    return sorted(positions), indel_bases, ref_len


@dataclass
class Hit:
    """One oligo binding site on one sequence (1-based inclusive coordinates)."""
    strand: str
    start: int
    end: int
    mm_positions: list[int] = field(default_factory=list)  # primer 5'->3'
    indel_bases: int = 0

    @property
    def edits(self) -> int:
        return len(self.mm_positions) + self.indel_bases


def parse_sam_hits(
    sam_out: Path,
    id_map: dict[str, tuple[str, str]],
    primers: dict[str, dict[str, str]],
) -> dict[tuple[str, str], dict[str, list[Hit]]]:
    """
    Parse bowtie2 SAM into (accession, pair_id) -> role -> binding sites.

    Degenerate variants of one primer hitting the same site are collapsed to
    the variant with the fewest edits.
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
            primer_len = len(primers[pair_id][role])
            reverse = bool(flag & SAM_FLAG_REVERSE)

            md = next(
                (tag[5:] for tag in parts[11:] if tag.startswith("MD:Z:")), ""
            )
            positions, indel_bases, ref_len = analyse_alignment(parts[5], md)

            # MD/CIGAR run along the forward-strand alignment; map back to primer
            # 5'->3' coordinates (reverse-strand hits are flipped).
            if reverse:
                positions = sorted(primer_len - 1 - p for p in positions)

            hit = Hit("-" if reverse else "+", pos, pos + ref_len - 1,
                      positions, indel_bases)
            key = (acc, pair_id, role, hit.strand, hit.start)
            if key not in sites or hit.edits < sites[key].edits:
                sites[key] = hit

    hits: dict[tuple[str, str], dict[str, list[Hit]]] = {}
    for (acc, pair_id, role, _, _), hit in sites.items():
        hits.setdefault((acc, pair_id), {}).setdefault(role, []).append(hit)
    return hits


def oligo_risk(hit: Hit, primer_len: int, role: str) -> str:
    if hit.indel_bases:
        return "high"  # indels are always high-risk per spec
    return classify_mismatches(hit.mm_positions, primer_len,
                               "probe" if role == "probe" else "primer")


def find_amplicon(fwd_hits: list[Hit],
                  rev_hits: list[Hit]) -> Optional[tuple[Hit, Hit, int, int]]:
    """
    Best fwd/rev pairing that would amplify: primers on opposite strands,
    facing each other. Target may lie on either strand of the sequence.
    Prefers fewest total edits, then shortest amplicon.

    Returns (fwd, rev, amplicon_start, amplicon_end) or None.
    """
    best = None
    best_key = None
    for f, r in itertools.product(fwd_hits, rev_hits):
        if f.strand == r.strand:
            continue
        left, right = (f, r) if f.strand == "+" else (r, f)
        if left.start > right.start or left.end > right.end:
            continue
        size = right.end - left.start + 1
        key = (f.edits + r.edits, size)
        if best_key is None or key < best_key:
            best, best_key = (f, r, left.start, right.end), key
    return best


def evaluate_pair(pair: dict[str, str],
                  role_hits: dict[str, list[Hit]]) -> Optional[dict]:
    """
    Score one primer set against one sequence. Returns None if the fwd/rev
    primers do not form an amplicon on it.
    """
    amplicon = find_amplicon(role_hits.get("fwd", []), role_hits.get("rev", []))
    if amplicon is None:
        return None
    fwd, rev, amp_start, amp_end = amplicon
    chosen: dict[str, Optional[Hit]] = {"fwd": fwd, "rev": rev}

    if "probe" in pair:
        inside = [h for h in role_hits.get("probe", [])
                  if h.start >= amp_start and h.end <= amp_end]
        chosen["probe"] = min(inside, key=lambda h: h.edits, default=None)

    size = amp_end - amp_start + 1
    result: dict = {
        "amplicon_start": amp_start,
        "amplicon_end": amp_end,
        "amplicon_strand": fwd.strand,  # strand of the sequence carrying the target
        "amplicon_size": size,
        "amplicon_too_large": size > MAX_AMPLICON,
    }
    risks = []
    substitutions = 0
    for role, hit in chosen.items():
        if hit is None:
            # Probe does not bind within the amplicon: the assay cannot detect it
            result[f"{role}_mismatches"] = None
            result[f"{role}_risk"] = "no_match"
            risks.append("high")
            continue
        risk = oligo_risk(hit, len(pair[role]), role)
        result[f"{role}_mismatches"] = hit.edits
        result[f"{role}_risk"] = risk
        risks.append(risk)
        substitutions += len(hit.mm_positions)

    if result["amplicon_too_large"] or "high" in risks:
        overall = "high"
    elif "moderate" in risks or substitutions >= 3:
        # >=3 mismatches in aggregate across the assay's target regions
        overall = "moderate"
    else:
        overall = "low"
    result["overall_risk"] = overall
    result["edits"] = sum(h.edits for h in chosen.values() if h is not None)
    return result


def best_amplicons(
    hits: dict[tuple[str, str], dict[str, list[Hit]]],
    primers: dict[str, dict[str, str]],
    metadata: dict[str, dict],
) -> dict[tuple[str, str], dict]:
    """
    (genome_id, pair_id) -> best amplicon result across the genome's sequences
    (e.g. the target segment of a segmented virus). Genomes with no amplicon
    for a pair are absent.
    """
    best: dict[tuple[str, str], dict] = {}
    for (acc, pair_id), role_hits in hits.items():
        if acc not in metadata:
            continue
        res = evaluate_pair(primers[pair_id], role_hits)
        if res is None:
            continue
        res["accession"] = acc
        key = (metadata[acc]["genome_id"], pair_id)
        cur = best.get(key)
        if cur is None or (RISK_RANK[res["overall_risk"]], res["edits"]) < \
                (RISK_RANK[cur["overall_risk"]], cur["edits"]):
            best[key] = res
    return best


# --------------------------------------------------------------------------- #
# Locus coverage check
#
# A genome with no amplicon is only evidence of assay failure if its sequences
# actually span the target locus. Many NCBI virus records are partial (single
# genes, or a subset of an isolate's segments), and every influenza segment is
# flagged PARTIAL regardless, so completeness metadata cannot be used. Instead,
# amplicons found in other genomes (with flanks) are aligned locally against all
# sequences: a sequence spans the locus if some representative aligns across
# the whole amplicon. Divergent primer sites sit inside the flanked query, so
# they do not stop the local alignment extending across them.
# --------------------------------------------------------------------------- #

LOCUS_FLANK = 50
MAX_LOCUS_REPS = 50

_COMPLEMENT = str.maketrans("ACGTRYKMBVDHNacgtrykmbvdhn", "TGCAYRMKVBHDNtgcayrmkvbhdn")


def revcomp(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


def write_locus_queries(
    amplicons: dict[tuple[str, str], dict],
    genomes_fna: Path,
    query_fasta: Path,
) -> dict[str, tuple[str, int, int]]:
    """
    Write up to MAX_LOCUS_REPS distinct amplicons per primer pair (most common
    first), each with LOCUS_FLANK bases either side, as local-alignment queries.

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
                for i, (core, _) in enumerate(counter.most_common(MAX_LOCUS_REPS)):
                    amp = examples[(pair_id, core)]
                    seq = str(seqs[amp["accession"]].seq)
                    lo = max(0, amp["amplicon_start"] - 1 - LOCUS_FLANK)
                    hi = min(len(seq), amp["amplicon_end"] + LOCUS_FLANK)
                    qid = f"{pair_id}__locus__{i}"
                    f.write(f">{qid}\n{seq[lo:hi]}\n")
                    core_start = amp["amplicon_start"] - 1 - lo
                    query_map[qid] = (pair_id, core_start,
                                      core_start + amp["amplicon_size"] - 1)
    finally:
        seqs.close()
    return query_map


def run_bowtie2_local(query_fasta: Path, index_prefix: Path, out_file: Path) -> None:
    """Local alignment of locus representatives; -a keeps every target sequence."""
    threads = os.cpu_count() or 4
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
            ops = _CIGAR_RE.findall(parts[5])
            qlen = sum(int(n) for n, op in ops if op in "MIS=X")
            lead = int(ops[0][0]) if ops and ops[0][1] == "S" else 0
            trail = int(ops[-1][0]) if ops and ops[-1][1] == "S" else 0
            if flag & SAM_FLAG_REVERSE:
                # SEQ is the reverse complement of the query
                lead, trail = trail, lead
            if lead <= core_start and qlen - 1 - trail >= core_end:
                covered.add((parts[2], pair_id))
    return covered


def score_genomes(
    amplicons: dict[tuple[str, str], dict],
    primers: dict[str, dict[str, str]],
    metadata: dict[str, dict],
    locus_covered: Optional[set[tuple[str, str]]] = None,
) -> list[dict]:
    """
    One row per genome x primer pair.

    Genomes without an amplicon are no_match (the assay fails) if one of their
    sequences spans the target locus, otherwise not_assessable (the locus was
    not sequenced). Without `locus_covered`, all such genomes are no_match.
    """
    genomes: dict[str, list[str]] = {}
    for acc, meta in metadata.items():
        genomes.setdefault(meta["genome_id"], []).append(acc)

    rows: list[dict] = []
    for genome_id, accs in genomes.items():
        metas = [metadata[a] for a in accs]
        date = min((m["date"] for m in metas if m["date"]), default="")
        collection = min((m.get("collection_date", "") for m in metas
                          if m.get("collection_date")), default="")
        subtypes = collections.Counter(m.get("subtype") for m in metas if m.get("subtype"))
        for pair_id, pair in primers.items():
            row = {
                "pair_id": pair_id,
                "genome_id": genome_id,
                "accession": None,
                "subtype": subtypes.most_common(1)[0][0] if subtypes else "",
                "date": date,
                "collection_date": collection,
                "amplicon_start": None,
                "amplicon_end": None,
                "amplicon_strand": None,
                "amplicon_size": None,
                "amplicon_too_large": False,
            }
            for role in ("fwd", "rev", "probe"):
                row[f"{role}_mismatches"] = None
                row[f"{role}_risk"] = "no_match" if role in pair else "n/a"

            best = amplicons.get((genome_id, pair_id))
            if best is not None:
                row.update({k: v for k, v in best.items() if k != "edits"})
            elif locus_covered is None or \
                    any((acc, pair_id) in locus_covered for acc in accs):
                row["overall_risk"] = "no_match"
            else:
                row["overall_risk"] = NOT_ASSESSABLE
            row["covered"] = row["overall_risk"] == "low"
            rows.append(row)
    return rows


# --------------------------------------------------------------------------- #
# Summary
# --------------------------------------------------------------------------- #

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


# --------------------------------------------------------------------------- #
# CLI
# --------------------------------------------------------------------------- #

@click.command()
@click.argument("primers_fasta", type=click.Path(exists=True, path_type=Path))
@click.argument("taxon_id")
@click.option(
    "--updated-since", default=None, type=click.DateTime(formats=["%Y-%m-%d"]),
    help="Only include genomes released on or after this date (YYYY-MM-DD).",
)
@click.option(
    "--all-genomes", is_flag=True, default=False,
    help=f"Evaluate all genomes rather than a {SUBSAMPLE_FRACTION:.0%} subsample "
         f"when more than {SUBSAMPLE_THRESHOLD} are available.",
)
@click.option(
    "--host", default="human", show_default=True,
    help="Host species the viruses were isolated from.",
)
@click.option(
    "--seed", default=None, type=int,
    help="Random seed for reproducible subsampling.",
)
@click.option(
    "--workdir", default=None, type=click.Path(file_okay=False, path_type=Path),
    help="Keep (and reuse) the genome list, downloaded genomes and alignments "
         "here (default: temporary directory, deleted on exit).",
)
@click.option(
    "--output", "-o", default="primersweep_results.tsv", type=click.Path(path_type=Path),
    help="Output TSV file path; plots and tree files share its name as a prefix.",
)
@click.option(
    "--score-min", "score_min", default=DEFAULT_SCORE_MIN, show_default=True,
    help="bowtie2 end-to-end --score-min function; lower admits more "
         "mismatches/indels (reported as high risk rather than no_match).",
)
@click.option(
    "--tree-size", default=500, show_default=True, type=click.IntRange(min=0),
    help="Genomes to include in the mashtree lineage tree (0 to skip).",
)
@click.option(
    "--min-clade", default=10, show_default=True, type=click.IntRange(min=2),
    help="Smallest clade reported as a poorly covered lineage.",
)
@click.option(
    "--poor-coverage", default=50.0, show_default=True,
    type=click.FloatRange(0, 100),
    help="Clades with coverage (%) below this are reported as poorly covered.",
)
@click.option(
    "-v", "--verbose", is_flag=True, default=False,
    help="Enable debug-level logging.",
)
def main(
    primers_fasta: Path,
    taxon_id: str,
    updated_since,
    all_genomes: bool,
    host: str,
    seed: Optional[int],
    workdir: Optional[Path],
    output: Path,
    score_min: str,
    tree_size: int,
    min_clade: int,
    poor_coverage: float,
    verbose: bool,
) -> None:
    """Evaluate primer coverage and mismatch risk across viral genomes."""
    logging.basicConfig(
        level=logging.DEBUG if verbose else logging.INFO,
        format="%(asctime)s %(levelname)s %(message)s",
        datefmt="%H:%M:%S",
        stream=sys.stderr,
    )
    import primersweep_viz as viz  # matplotlib import is slow; defer

    try:
        primers = parse_primers(primers_fasta)
    except PrimerError as e:
        raise click.ClickException(str(e))
    logger.info(f"Loaded {len(primers)} primer set(s): {list(primers.keys())}")

    if workdir is None:
        workdir = Path(tempfile.mkdtemp(prefix="primersweep_"))
        cleanup = True
    else:
        workdir.mkdir(parents=True, exist_ok=True)
        cleanup = False
    prefix = output.with_suffix("")

    try:
        metadata, genomes_fna = download_genomes(
            taxon_id,
            updated_since.strftime("%Y-%m-%d") if updated_since else None,
            all_genomes, workdir, host, seed,
        )
        n_genomes = len({m["genome_id"] for m in metadata.values()})
        logger.info(f"Downloaded {len(metadata)} sequences from {n_genomes} genomes.")

        index_prefix = workdir / f"{genomes_fna.stem}_idx"
        if any(Path(f"{index_prefix}.1.{ext}").exists() for ext in ("bt2", "bt2l")):
            logger.info("Using cached bowtie2 index.")
        else:
            logger.info("Building bowtie2 index...")
            build_bowtie2_index(genomes_fna, index_prefix)

        query_fasta = workdir / "primers.fasta"
        id_map = write_primer_queries(primers, query_fasta)
        sam_out = workdir / "bowtie2_hits.sam"
        logger.info("Aligning primers...")
        run_bowtie2(query_fasta, index_prefix, sam_out, score_min)
        hits = parse_sam_hits(sam_out, id_map, primers)
        amplicons = best_amplicons(hits, primers, metadata)

        locus_covered: set[tuple[str, str]] = set()
        if amplicons:
            logger.info("Checking which genomes span the target locus...")
            locus_fasta = workdir / "loci.fasta"
            query_map = write_locus_queries(amplicons, genomes_fna, locus_fasta)
            locus_sam = workdir / "loci.sam"
            run_bowtie2_local(locus_fasta, index_prefix, locus_sam)
            locus_covered = parse_locus_hits(locus_sam, query_map)
        rows = score_genomes(amplicons, primers, metadata, locus_covered)

        df = summarise_results(rows)
        df.drop(columns="year").to_csv(output, sep="\t", index=False)
        logger.info(f"Full results written to {output}")

        for path in viz.plot_temporal(df, prefix):
            logger.info(f"Temporal plot written to {path}")

        if tree_size:
            viz.lineage_tree(df, metadata, genomes_fna, workdir, prefix,
                             tree_size, seed, min_clade, poor_coverage)
    finally:
        if cleanup:
            shutil.rmtree(workdir, ignore_errors=True)


if __name__ == "__main__":
    main()
