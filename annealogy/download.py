"""Fetch virus genome metadata and sequences with NCBI datasets."""

import datetime
import json
import math
import random
import re
import shutil
import sys
import zipfile
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

from annealogy.utils import cache_key, logger, run_cmd


@dataclass
class GenomeSet:
    """Downloaded genomes and how they were chosen."""
    metadata: dict[str, dict]  # accession -> metadata, for downloaded sequences
    fasta: Path
    taxon_name: str
    subsampled: bool
    list_date: str  # when the genome list was fetched from NCBI (YYYY-MM-DD)


def _list_date(cache: Path) -> str:
    """Date a cached genome list was fetched: from its .date file, or for
    caches without one, the date the list was written."""
    date_file = cache.with_suffix(".date")
    if date_file.exists():
        return date_file.read_text().strip()
    return datetime.date.fromtimestamp(cache.stat().st_mtime).isoformat()


def _taxon_name(rec: dict, taxon_id: str) -> Optional[str]:
    """Name of `taxon_id` if it is this record's virus or one of its ancestors."""
    virus = rec.get("virus") or {}
    own = {"tax_id": virus.get("tax_id"), "name": virus.get("organism_name")}
    for taxon in [own, *(virus.get("lineage") or [])]:
        if str(taxon.get("tax_id")) == str(taxon_id) and taxon.get("name"):
            return taxon["name"]
    return None


def fetch_virus_metadata(taxon_id: str,
                         host: str,
                         released_after: Optional[str],
                         cache_dir: Optional[Path] = None) -> tuple[dict[str, dict], str, str]:
    """
    Fetch per-sequence metadata for all virus genomes of `taxon_id` from a given
    host via `datasets summary virus genome`.

    Returns (accession -> {genome_id, date, collection_date, segment}, the
    taxon's name, the date the list was fetched). The name comes from the records' virus lineages; if it
    isn't found, `taxon_id` itself is used (it may already be a name). Segments
    of a segmented virus (e.g. influenza) share a genome_id (the isolate name)
    so coverage is evaluated per genome rather than per segment; unsegmented
    sequences are their own genome.

    The raw summary is cached in `cache_dir` (large taxa take many minutes),
    with the date it was fetched alongside in a .date file.
    """
    cache = None
    if cache_dir is not None:
        cache = cache_dir / f"summary_{cache_key(taxon_id, host, released_after)}.jsonl"

    if cache is not None and cache.exists():
        list_date = _list_date(cache)
        logger.info(f"Using cached genome list {cache} (downloaded {list_date})")
        lines = cache.read_text().splitlines()
    else:
        cmd = ["datasets", "summary", "virus", "genome", "taxon", str(taxon_id),
               "--host", host, "--as-json-lines"]
        if released_after:
            cmd += ["--released-after", released_after]
        logger.info(f"Fetching virus genome list for taxon {taxon_id} (host: {host})...")
        stdout = run_cmd(cmd).stdout
        list_date = datetime.date.today().isoformat()
        if cache is not None:
            cache.write_text(stdout)
            cache.with_suffix(".date").write_text(list_date + "\n")
        lines = stdout.splitlines()

    metadata: dict[str, dict] = {}
    taxon_name = None
    for line in lines:
        if not line.strip():
            continue
        try:
            rec = json.loads(line)
        except json.JSONDecodeError:
            logger.warning(f"Skipping unparseable summary line: {line[:80]}")
            continue
        taxon_name = taxon_name or _taxon_name(rec, taxon_id)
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
    if taxon_name is None:
        taxon_name = f"taxon {taxon_id}" if str(taxon_id).isdigit() else str(taxon_id)
    return metadata, taxon_name, list_date


def subsample_genomes(metadata: dict[str, dict],
                      all_genomes: bool,
                      seed: Optional[int],
                      *,
                      threshold: int,
                      fraction: float) -> dict[str, dict]:
    """
    If there are more than `threshold` genomes, keep a random `fraction` of
    them unless `all_genomes`. All segments of a genome are kept together.
    """
    genome_ids = sorted({m["genome_id"] for m in metadata.values()})
    total = len(genome_ids)
    logger.info(f"Found {total} genomes ({len(metadata)} sequences).")

    if all_genomes or total <= threshold:
        return metadata

    n = math.ceil(total * fraction)
    logger.info(f"Randomly subsampling {n} genomes ({fraction:.0%}); "
                f"use --all-genomes to evaluate all {total}.")
    keep = set(random.Random(seed).sample(genome_ids, n))
    return {acc: m for acc, m in metadata.items() if m["genome_id"] in keep}


def download_sequences(accessions: list[str], genomes_fna: Path, *,
                       batch_size: int) -> Path:
    """Download nucleotide accessions into a single FASTA, `batch_size` per request."""
    workdir = genomes_fna.parent
    acc_file = workdir / "accessions.txt"
    zip_path = workdir / "batch.zip"
    partial = genomes_fna.with_suffix(".partial")

    n_batches = math.ceil(len(accessions) / batch_size)
    with open(partial, "wb") as out:
        for i in range(0, len(accessions), batch_size):
            acc_file.write_text("\n".join(accessions[i:i + batch_size]) + "\n")
            logger.info(f"Downloading batch {i // batch_size + 1}/{n_batches}...")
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
                     released_after: Optional[str],
                     all_genomes: bool,
                     workdir: Path,
                     host: str,
                     seed: Optional[int],
                     *,
                     subsample_threshold: int,
                     subsample_fraction: float,
                     batch_size: int) -> GenomeSet:
    """
    Download genomes of `taxon_id` isolated from `host` into `workdir`.

    Optionally only genomes released on/after `released_after`. If more than
    `subsample_threshold` genomes exist, a random `subsample_fraction` of them
    is used unless `all_genomes`. A previous download of the same accessions
    in `workdir` is reused.
    """
    metadata, taxon_name, list_date = fetch_virus_metadata(taxon_id, host, released_after,
                                                           workdir)
    if not metadata:
        logger.error(f"No virus genomes found for taxon {taxon_id} (host: {host}).")
        sys.exit(1)

    sampled = subsample_genomes(metadata, all_genomes, seed,
                                threshold=subsample_threshold,
                                fraction=subsample_fraction)
    subsampled = len(sampled) < len(metadata)
    metadata = sampled
    accessions = sorted(metadata)
    genomes_fna = workdir / f"genomes_{cache_key(*accessions)}.fna"
    if genomes_fna.exists():
        logger.info(f"Using cached genomes {genomes_fna}")
    else:
        download_sequences(accessions, genomes_fna, batch_size=batch_size)

    headers = fasta_headers(genomes_fna)
    missing = set(metadata) - headers.keys()
    if missing:
        logger.warning(f"{len(missing)} accessions were not returned by NCBI "
                       f"and are excluded.")
    for acc, meta in metadata.items():
        meta["subtype"] = subtype_hint(headers.get(acc, ""))
    downloaded = {acc: m for acc, m in metadata.items() if acc in headers}
    return GenomeSet(downloaded, genomes_fna, taxon_name, subsampled, list_date)
