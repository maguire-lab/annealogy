#!/usr/bin/env python
"""
Evaluate primer scoring and coverage across viral genomes of a given taxon.
"""

import json
import logging
import os
import random
import shutil
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path
from typing import Optional

import click
import pandas as pd
from Bio import SeqIO

logger = logging.getLogger("primersweep")


def run_cmd(cmd: str, check: bool = True) -> subprocess.CompletedProcess:
    logger.debug("Running command: %s", cmd)
    result = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    if check and result.returncode != 0:
        logger.error("Error running: %s", cmd)
        logger.error(result.stderr)
        sys.exit(1)
    return result


def download_genomes(taxon_id: str,
                     updated_since: Optional[str],
                     all_genomes: bool,
                     workdir: Path) -> tuple[dict[str, tuple], Path]:
    """
    Download genomes from a given `taxon_id` via ncbi-datasets into the workdir

    Optionally specify a minimum release date (to only look at newer genomes)

    If all_genomes then download all genomes otherwise download 1000 (default)

    Returns (records_dict, fasta_dir).
    """

    count_cmd = f"datasets summary genome taxon {taxon_id} --as-json-lines"
    if updated_since:
        count_cmd += f" --released-after {updated_since}"

    logger.info("Fetching genome list for taxon %s...", taxon_id)
    result = run_cmd(count_cmd, check=False)

    accessions: list[str] = []
    dates: dict[str, str] = {}
    for line in result.stdout.strip().splitlines():
        if not line:
            continue
        try:
            rec = json.loads(line)
            acc = rec.get("accession")
            date = rec.get("currentReleaseDate") or rec.get("releaseDate", "")
            if acc:
                accessions.append(acc)
                dates[acc] = date[:10] if date else ""
        except json.JSONDecodeError:
            continue

    total = len(accessions)
    logger.info("Found %d genomes.", total)

    if total == 0:
        logger.error("No genomes found.")
        sys.exit(1)

    if not all_genomes and total > 1000:
        logger.info("Randomly subsampling 1000 genomes")
        accessions = random.sample(accessions, 1000)

    batch_size = 100
    zip_path = workdir / "genomes.zip"
    fasta_dir = workdir / "fasta"
    fasta_dir.mkdir(parents=True, exist_ok=True)

    for i in range(0, len(accessions), batch_size):
        batch = accessions[i:i + batch_size]
        acc_list = ",".join(batch)
        dl_cmd = (
            f"datasets download genome accession {acc_list} "
            f"--include genome --filename {zip_path} --no-progressbar"
        )
        logger.info("Downloading batch %d...", i // batch_size + 1)
        run_cmd(dl_cmd)

        with zipfile.ZipFile(zip_path, "r") as zf:
            for name in zf.namelist():
                if name.endswith(".fna") or name.endswith(".fasta"):
                    zf.extract(name, fasta_dir)
        zip_path.unlink()

    all_records: dict[str, tuple] = {}
    for ext in ("*.fna", "*.fasta"):
        for fasta_path in fasta_dir.rglob(ext):
            for rec in SeqIO.parse(fasta_path, "fasta"):
                acc = rec.id.split(".")[0]
                all_records[rec.id] = (rec, dates.get(acc, ""))

    return all_records, fasta_dir


def parse_primers(fasta_path: Path) -> dict[str, dict[str, str]]:
    """Parse primer fasta. Returns dict: pair_id -> {fwd: seq, rev: seq, probe: seq}."""
    primers: dict[str, dict[str, str]] = {}
    for rec in SeqIO.parse(fasta_path, "fasta"):
        pid = rec.id
        seq = str(rec.seq).upper()
        if pid.endswith("_fwd") or pid.endswith("_F"):
            base = pid.rsplit("_", 1)[0]
            primers.setdefault(base, {})["fwd"] = seq
        elif pid.endswith("_rev") or pid.endswith("_R"):
            base = pid.rsplit("_", 1)[0]
            primers.setdefault(base, {})["rev"] = seq
        elif pid.endswith("_probe") or pid.endswith("_P"):
            base = pid.rsplit("_", 1)[0]
            primers.setdefault(base, {})["probe"] = seq
        else:
            low = pid.lower()
            if "fwd" in low or "_f" in low:
                base = pid.rsplit("_", 1)[0]
                primers.setdefault(base, {})["fwd"] = seq
            elif "rev" in low or "_r" in low:
                base = pid.rsplit("_", 1)[0]
                primers.setdefault(base, {})["rev"] = seq
            else:
                primers.setdefault(pid, {})["fwd"] = seq
    return primers


IUPAC: dict[str, set[str]] = {
    "A": {"A"}, "C": {"C"}, "G": {"G"}, "T": {"T"}, "U": {"T"},
    "R": {"A", "G"}, "Y": {"C", "T"}, "S": {"G", "C"}, "W": {"A", "T"},
    "K": {"G", "T"}, "M": {"A", "C"}, "B": {"C", "G", "T"},
    "D": {"A", "G", "T"}, "H": {"A", "C", "T"}, "V": {"A", "C", "G"},
    "N": {"A", "C", "G", "T"},
}


def iupac_match(primer_base: str, genome_base: str) -> bool:
    return genome_base.upper() in IUPAC.get(primer_base.upper(), {primer_base.upper()})


def classify_mismatches(
    mm_positions: list[int], primer_len: int, region_type: str = "primer"
) -> str:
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


def build_blast_db(fasta_dir: Path, db_path: Path) -> None:
    """Concatenate all genome fastas and build a BLAST nucleotide database."""
    all_fasta = Path(f"{db_path}.fna")
    run_cmd(
        f"find {fasta_dir} \\( -name '*.fna' -o -name '*.fasta' \\) -print0 "
        f"| xargs -0 cat > {all_fasta}"
    )
    run_cmd(f"makeblastdb -in {all_fasta} -dbtype nucl -out {db_path} -parse_seqids")


def write_primer_queries(
    primers: dict[str, dict[str, str]], query_fasta: Path
) -> dict[str, tuple[str, str]]:
    """Write all primers to a FASTA for BLAST. Returns query_id -> (pair_id, role)."""
    id_map: dict[str, tuple[str, str]] = {}
    with open(query_fasta, "w") as f:
        for pair_id, pair in primers.items():
            for role, seq in pair.items():
                qid = f"{pair_id}__{role}"
                f.write(f">{qid}\n{seq}\n")
                id_map[qid] = (pair_id, role)
    return id_map


def run_blastn(query_fasta: Path, db_path: Path, out_file: Path) -> None:
    """Run blastn-short against the genome database, reporting aligned sequences."""
    threads = os.cpu_count() or 4
    cmd = (
        f"blastn -task blastn-short -query {query_fasta} -db {db_path} "
        f"-out {out_file} "
        f"-outfmt '6 qseqid sseqid pident length mismatch gapopen "
        f"qstart qend sstart send evalue bitscore qseq sseq' "
        f"-perc_identity 70 -word_size 7 -dust no "
        f"-max_hsps 1 -num_threads {threads} -strand both"
    )
    run_cmd(cmd)


BLAST_COLS = [
    "qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
    "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qseq", "sseq",
]


def get_mismatch_positions(
    qseq: str, sseq: str, qstart: int
) -> tuple[list[int], bool]:
    """
    Parse aligned primer/genome sequences into 0-based primer mismatch positions.
    Returns (positions, has_indel). Indels are always high-risk per spec.
    """
    positions: list[int] = []
    has_indel = False
    q_pos = qstart - 1  # convert BLAST 1-based to 0-based
    for qb, sb in zip(qseq.upper(), sseq.upper()):
        if qb == "-" or sb == "-":
            has_indel = True
            if qb != "-":
                q_pos += 1
        else:
            if not iupac_match(qb, sb):
                positions.append(q_pos)
            q_pos += 1
    return positions, has_indel


def parse_blast_output(
    blast_out: Path,
    id_map: dict[str, tuple[str, str]],
    primers: dict[str, dict[str, str]],
    genome_ids: set[str],
    genome_dates: dict[str, str],
) -> list[dict]:
    """
    Parse BLAST tabular output into per-genome per-pair results.
    Every genome_id × pair_id combination is represented (no_match if no hit).
    """
    # Best hit per (pair_id, role, genome_id), scored by total mismatches + indel penalty
    best_hits: dict[tuple[str, str, str], dict] = {}

    with open(blast_out) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 14:
                continue
            row = dict(zip(BLAST_COLS, parts))

            qid = row["qseqid"]
            if qid not in id_map:
                continue
            pair_id, role = id_map[qid]
            genome_id = row["sseqid"]

            mm_positions, has_indel = get_mismatch_positions(
                row["qseq"], row["sseq"], int(row["qstart"])
            )
            score = len(mm_positions) + (1000 if has_indel else 0)
            key = (pair_id, role, genome_id)

            if key not in best_hits or score < best_hits[key]["score"]:
                best_hits[key] = {
                    "mm_positions": mm_positions,
                    "has_indel": has_indel,
                    "primer_len": len(primers[pair_id][role]),
                    "sstart": int(row["sstart"]),
                    "send": int(row["send"]),
                    "score": score,
                }

    rows: list[dict] = []
    for genome_id in genome_ids:
        for pair_id, pair in primers.items():
            result: dict = {
                "pair_id": pair_id,
                "genome_id": genome_id,
                "date": genome_dates.get(genome_id, ""),
                "fwd_mismatches": None,
                "rev_mismatches": None,
                "probe_mismatches": None,
                "fwd_risk": "no_match",
                "rev_risk": "no_match",
                "probe_risk": "no_match",
                "amplicon_size": None,
                "amplicon_too_large": False,
                "overall_risk": "no_match",
                "covered": False,
            }

            fwd_start: Optional[int] = None
            rev_end: Optional[int] = None

            for role in pair:
                key = (pair_id, role, genome_id)
                if key not in best_hits:
                    continue
                hit = best_hits[key]

                if hit["has_indel"]:
                    risk = "high"
                    n_mm = len(hit["mm_positions"]) + 1
                else:
                    region_type = "probe" if role == "probe" else "primer"
                    risk = classify_mismatches(
                        hit["mm_positions"], hit["primer_len"], region_type
                    )
                    n_mm = len(hit["mm_positions"])

                result[f"{role}_mismatches"] = n_mm
                result[f"{role}_risk"] = risk

                # fwd hits + strand (sstart < send); rev hits - strand (sstart > send)
                if role == "fwd":
                    fwd_start = min(hit["sstart"], hit["send"])
                elif role == "rev":
                    rev_end = max(hit["sstart"], hit["send"])

            if fwd_start is not None and rev_end is not None and fwd_start < rev_end:
                amplicon = rev_end - fwd_start + 1
                result["amplicon_size"] = amplicon
                result["amplicon_too_large"] = amplicon > 1000

            risks = [
                result[r]
                for r in ("fwd_risk", "rev_risk", "probe_risk")
                if result[r] != "no_match"
            ]

            if result["amplicon_too_large"]:
                result["overall_risk"] = "high"
            elif "high" in risks:
                result["overall_risk"] = "high"
            elif "moderate" in risks:
                result["overall_risk"] = "moderate"
            elif risks:
                result["overall_risk"] = "low"

            result["covered"] = (
                result["overall_risk"] == "low" and not result["amplicon_too_large"]
            )
            rows.append(result)

    return rows


def summarise_results(rows: list[dict]) -> pd.DataFrame:
    df = pd.DataFrame(rows)

    click.echo("\n=== Mutation Risk Distribution ===")
    risk_summary = (
        df.groupby(["pair_id", "overall_risk"])
        .size()
        .unstack(fill_value=0)
        .reset_index()
    )
    click.echo(risk_summary.to_string(index=False))

    click.echo("\n=== Coverage per Primer Pair ===")
    total = df["genome_id"].nunique()
    cov = df.groupby("pair_id")["covered"].sum().reset_index()
    cov["total_genomes"] = total
    cov["coverage_pct"] = (cov["covered"] / total * 100).round(1)
    click.echo(cov.to_string(index=False))

    if "date" in df.columns and df["date"].ne("").any():
        click.echo("\n=== Temporal Trends (risk by year) ===")
        df["year"] = pd.to_datetime(df["date"], errors="coerce").dt.year
        temporal = (
            df.dropna(subset=["year"])
            .groupby(["pair_id", "year", "overall_risk"])
            .size()
            .unstack(fill_value=0)
            .reset_index()
        )
        click.echo(temporal.to_string(index=False))

    return df


@click.command()
@click.argument("primers_fasta", type=click.Path(exists=True, path_type=Path))
@click.argument("taxon_id")
@click.option(
    "--updated-since", default=None,
    help="Only include genomes released after this date (YYYY-MM-DD).",
)
@click.option(
    "--all-genomes", is_flag=True, default=False,
    help="Download all genomes, skipping the 10% subsample limit.",
)
@click.option(
    "--output", "-o", default="primersweep_results.tsv", type=click.Path(path_type=Path),
    help="Output TSV file path.",
)
@click.option(
    "-v", "--verbose", is_flag=True, default=False,
    help="Enable debug-level logging.",
)
def main(
    primers_fasta: Path,
    taxon_id: str,
    updated_since: Optional[str],
    all_genomes: bool,
    output: Path,
    verbose: bool,
) -> None:
    """Evaluate primer coverage and mismatch risk across viral genomes."""
    logging.basicConfig(
        level=logging.DEBUG if verbose else logging.INFO,
        format="%(asctime)s %(levelname)s %(message)s",
        datefmt="%H:%M:%S",
        stream=sys.stderr,
    )

    primers = parse_primers(primers_fasta)
    if not primers:
        logger.error("No primers parsed from FASTA.")
        sys.exit(1)
    logger.info("Loaded %d primer pair(s): %s", len(primers), list(primers.keys()))

    tmpdir = Path(tempfile.mkdtemp(prefix="primersweep_"))
    try:
        genome_records, fasta_dir = download_genomes(
            taxon_id, updated_since, all_genomes, tmpdir
        )
        logger.info("Downloaded %d genome sequences.", len(genome_records))

        logger.info("Building BLAST database...")
        db_path = tmpdir / "blastdb"
        build_blast_db(fasta_dir, db_path)

        query_fasta = tmpdir / "primers.fasta"
        id_map = write_primer_queries(primers, query_fasta)

        blast_out = tmpdir / "blast_hits.tsv"
        logger.info("Running blastn against %d genomes...", len(genome_records))
        run_blastn(query_fasta, db_path, blast_out)

        genome_dates = {gid: date for gid, (_, date) in genome_records.items()}
        rows = parse_blast_output(
            blast_out, id_map, primers, set(genome_records.keys()), genome_dates
        )
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)

    df = summarise_results(rows)
    df.to_csv(output, sep="\t", index=False)
    logger.info("Full results written to %s", output)


if __name__ == "__main__":
    main()
