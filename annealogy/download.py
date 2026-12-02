"""Fetch virus genome metadata and sequences with NCBI datasets."""

import datetime
import http.client
import json
import math
import os
import random
import re
import shutil
import sys
import tempfile
import time
import urllib.parse
import urllib.request
import zipfile
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Optional, TypeVar

from annealogy.utils import cache_key, logger, run_cmd

T = TypeVar("T")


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


# --------------------------------------------------------------------------- #
# Influenza: select records by subtype and segment
#
# NCBI no longer files new influenza records under subtype or strain taxa:
# they sit directly under the species (e.g. Influenza A virus, 11320), with
# the subtype only in the GenBank /serotype qualifier, which `datasets` does
# not report. Influenza genome lists are therefore built from an Entrez
# search of the nucleotide database, then summarised with `datasets` like
# any other taxon.
# --------------------------------------------------------------------------- #

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
ORTHOMYXOVIRIDAE = 11308
EFETCH_PAGE = 10_000  # most accessions efetch returns per request
EUTILS_RETRIES = 3
_ACCESSION_RE = re.compile(r"[A-Z]+_?\d+\.\d+")


def influenza_query(taxon_id: str, subtype: Optional[str], segments: list[str],
                    released_after: Optional[str] = None) -> str:
    """
    Entrez nucleotide query for the influenza records of `taxon_id` with the
    given subtype (e.g. H1N1) and segment numbers. Records are matched on their
    /serotype qualifier or, for older records, the subtype's taxon. Restricting
    to Orthomyxoviridae keeps the query to influenza whatever the taxon.
    `released_after` (YYYY-MM-DD) only narrows the search: `datasets` applies
    the exact release-date filter.
    """
    taxon = f"txid{taxon_id}" if str(taxon_id).isdigit() else f'"{taxon_id}"'
    terms = [f"{taxon}[Organism:exp]", f"txid{ORTHOMYXOVIRIDAE}[Organism:exp]"]
    if subtype:
        terms.append(f'("serotype {subtype}"[Text Word] OR '
                     f'"{subtype} subtype"[Organism:exp])')
    if segments:
        terms.append("(" + " OR ".join(f'"segment {s}"[Text Word]' for s in segments) + ")")
    if released_after:
        terms.append(f"{released_after.replace('-', '/')}:3000[PDAT]")
    return " AND ".join(terms)


def _filter_desc(subtype: Optional[str], segments: tuple[str, ...]) -> str:
    """e.g. 'subtype H1N1, segment 4/6', for log messages."""
    parts = ([f"subtype {subtype}"] if subtype else []) + \
        ([f"segment {'/'.join(segments)}"] if segments else [])
    return ", ".join(parts)


def _eutils(endpoint: str, params: dict, parse: Callable[[str], Optional[T]]) -> T:
    """
    POST an E-utilities request within NCBI's rate limit (3 requests/s, or
    10/s with an API key in $NCBI_API_KEY) and `parse` the response. Failed
    requests, and responses `parse` rejects by returning None (NCBI can send
    an error page as a success), are retried.
    """
    params = {"tool": "annealogy", **params}
    api_key = os.environ.get("NCBI_API_KEY")
    if api_key:
        params["api_key"] = api_key
    data = urllib.parse.urlencode(params).encode()
    for attempt in range(EUTILS_RETRIES + 1):
        time.sleep(0.11 if api_key else 0.34)
        try:
            with urllib.request.urlopen(f"{EUTILS}/{endpoint}", data=data,
                                        timeout=300) as resp:
                result = parse(resp.read().decode())
            if result is not None:
                return result
            problem = "invalid response"
        except (OSError, http.client.HTTPException) as e:
            problem = str(e)
        if attempt == EUTILS_RETRIES:
            logger.error(f"NCBI E-utilities {endpoint} request failed: {problem}")
            sys.exit(1)
        logger.warning(f"NCBI E-utilities {endpoint} request failed ({problem}); retrying...")
        time.sleep(2 ** attempt)
    raise AssertionError("unreachable")


def _parse_esearch(text: str) -> Optional[dict]:
    try:
        return json.loads(text)["esearchresult"]
    except (json.JSONDecodeError, KeyError, TypeError):
        return None


def _parse_accessions(text: str) -> Optional[list[str]]:
    accessions = text.split()
    if accessions and all(_ACCESSION_RE.fullmatch(acc) for acc in accessions):
        return accessions
    return None


def entrez_accessions(query: str) -> list[str]:
    """Accessions (with version) of the nucleotide records matching `query`."""
    result = _eutils("esearch.fcgi", {"db": "nuccore", "term": query, "usehistory": "y",
                                      "retmax": 0, "retmode": "json"}, _parse_esearch)
    if "ERROR" in result:
        logger.error(f"NCBI rejected the query {query!r}: {result['ERROR']}")
        sys.exit(1)
    count = int(result["count"])
    logger.info(f"{count} nucleotide records match {query}")

    accessions: list[str] = []
    for start in range(0, count, EFETCH_PAGE):
        logger.info(f"Listing accessions {start + 1}-{min(start + EFETCH_PAGE, count)} "
                    f"of {count}...")
        accessions += _eutils("efetch.fcgi", {
            "db": "nuccore", "query_key": result["querykey"], "WebEnv": result["webenv"],
            "rettype": "acc", "retmode": "text", "retstart": start, "retmax": EFETCH_PAGE,
        }, _parse_accessions)
    return list(dict.fromkeys(accessions))


def summarise_accessions(accessions: list[str], host: str,
                         released_after: Optional[str], *, batch_size: int) -> str:
    """`datasets summary virus genome` JSON lines for `accessions` from `host`,
    `batch_size` per request. Host lineages, which are never used, are dropped
    to keep large lists small."""
    out = []
    n_batches = math.ceil(len(accessions) / batch_size)
    with tempfile.TemporaryDirectory(prefix="annealogy_") as tmp:
        acc_file = Path(tmp) / "accessions.txt"
        for i in range(0, len(accessions), batch_size):
            acc_file.write_text("\n".join(accessions[i:i + batch_size]) + "\n")
            logger.info(f"Fetching genome metadata, batch {i // batch_size + 1}/{n_batches}...")
            cmd = ["datasets", "summary", "virus", "genome", "accession",
                   "--inputfile", str(acc_file), "--host", host, "--as-json-lines"]
            if released_after:
                cmd += ["--released-after", released_after]
            for line in run_cmd(cmd).stdout.splitlines():
                if not line.strip():
                    continue
                try:
                    rec = json.loads(line)
                except json.JSONDecodeError:
                    out.append(line)  # reported when parsed
                    continue
                (rec.get("host") or {}).pop("lineage", None)
                out.append(json.dumps(rec, separators=(",", ":")))
    return "".join(line + "\n" for line in out)


def fetch_virus_metadata(taxon_id: str,
                         host: str,
                         released_after: Optional[str],
                         cache_dir: Optional[Path] = None,
                         *,
                         subtype: Optional[str] = None,
                         segments: tuple[str, ...] = (),
                         batch_size: int = 5000) -> tuple[dict[str, dict], str, str]:
    """
    Fetch per-sequence metadata for all virus genomes of `taxon_id` from a given
    host via `datasets summary virus genome`.

    Returns (accession -> {genome_id, date, collection_date, segment}, the
    taxon's name, the date the list was fetched). The name comes from the records' virus lineages; if it
    isn't found, `taxon_id` itself is used (it may already be a name). Segments
    of a segmented virus (e.g. influenza) share a genome_id (the isolate name)
    so coverage is evaluated per genome rather than per segment; unsegmented
    sequences are their own genome.

    For influenza, `subtype` (e.g. H1N1) and `segments` (e.g. ("4",)) restrict
    the list to those records, found by an Entrez search (see
    `influenza_query`) and summarised `batch_size` accessions at a time.

    The raw summary is cached in `cache_dir` (large taxa take many minutes),
    with the date it was fetched alongside in a .date file.
    """
    influenza = bool(subtype or segments)
    cache = None
    if cache_dir is not None:
        # plain taxa keep the key they had before influenza filters existed
        parts = (taxon_id, host, released_after) + ((subtype, *segments) if influenza else ())
        cache = cache_dir / f"summary_{cache_key(*parts)}.jsonl"

    if cache is not None and cache.exists():
        list_date = _list_date(cache)
        logger.info(f"Using cached genome list {cache} (downloaded {list_date})")
        lines = cache.read_text().splitlines()
    else:
        list_date = datetime.date.today().isoformat()
        if influenza:
            logger.info(f"Searching NCBI for influenza records of taxon {taxon_id} "
                        f"({_filter_desc(subtype, segments)})...")
            accessions = entrez_accessions(
                influenza_query(taxon_id, subtype, list(segments), released_after))
            stdout = summarise_accessions(accessions, host, released_after,
                                          batch_size=batch_size) if accessions else ""
            # Entrez can list records NCBI Virus doesn't have yet (or from other hosts)
            logger.info(f"{len(stdout.splitlines())} of {len(accessions)} records are in NCBI "
                        f"Virus from host {host}"
                        f"{f' released from {released_after}' if released_after else ''}.")
        else:
            cmd = ["datasets", "summary", "virus", "genome", "taxon", str(taxon_id),
                   "--host", host, "--as-json-lines"]
            if released_after:
                cmd += ["--released-after", released_after]
            logger.info(f"Fetching virus genome list for taxon {taxon_id} (host: {host})...")
            stdout = run_cmd(cmd).stdout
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
        if segments and segment not in segments:
            continue  # the text search can match a segment mentioned elsewhere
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


def influenza_label(taxon_name: str, subtype: Optional[str], segments: tuple[str, ...]) -> str:
    """Name of the genome set for reports, e.g. 'Influenza A virus H1N1 (segment 4)'."""
    label = f"{taxon_name} {subtype}" if subtype and subtype not in taxon_name else taxon_name
    if segments:
        label += f" (segment{'s' if len(segments) > 1 else ''} {', '.join(segments)})"
    return label


def collected_on_or_after(collection_date: str, cutoff: str) -> bool:
    """Whether a collection date (YYYY, YYYY-MM or YYYY-MM-DD) is on or after
    `cutoff` (YYYY-MM-DD). A year or month counts from its first day, so it
    passes only if all of it is on or after `cutoff`; no date never passes."""
    m = re.match(r"(\d{4})(?:-(\d{2}))?(?:-(\d{2}))?", collection_date or "")
    return bool(m) and f"{m[1]}-{m[2] or '01'}-{m[3] or '01'}" >= cutoff


def download_genomes(taxon_id: str,
                     released_after: Optional[str],
                     all_genomes: bool,
                     workdir: Path,
                     host: str,
                     seed: Optional[int],
                     *,
                     subsample_threshold: int,
                     subsample_fraction: float,
                     batch_size: int,
                     subtype: Optional[str] = None,
                     segments: tuple[str, ...] = (),
                     collected_after: Optional[str] = None) -> GenomeSet:
    """
    Download genomes of `taxon_id` isolated from `host` into `workdir`.

    Optionally only genomes released on/after `released_after` or collected
    on/after `collected_after`, and for influenza only those of `subtype` and
    only `segments`. If more than
    `subsample_threshold` genomes exist, a random `subsample_fraction` of them
    is used unless `all_genomes`. A previous download of the same accessions
    in `workdir` is reused.
    """
    segments = tuple(sorted(set(map(str, segments)), key=int))
    metadata, taxon_name, list_date = fetch_virus_metadata(
        taxon_id, host, released_after, workdir,
        subtype=subtype, segments=segments, batch_size=batch_size)
    if not metadata:
        if subtype or segments:
            logger.error(f"No influenza genomes found for taxon {taxon_id} (host: {host}, "
                         f"{_filter_desc(subtype, segments)}). "
                         f"--subtype and --segment only apply to influenza.")
        else:
            logger.error(f"No virus genomes found for taxon {taxon_id} (host: {host}).")
        sys.exit(1)
    if collected_after:
        n_all = len({m["genome_id"] for m in metadata.values()})
        metadata = {acc: m for acc, m in metadata.items()
                    if collected_on_or_after(m["collection_date"], collected_after)}
        n_kept = len({m["genome_id"] for m in metadata.values()})
        logger.info(f"{n_kept} of {n_all} genomes were collected on or after "
                    f"{collected_after} (genomes with no collection date, or only a "
                    f"year or month that starts before it, are excluded).")
        if not metadata:
            logger.error(f"No genomes of taxon {taxon_id} were collected on or after "
                         f"{collected_after}.")
            sys.exit(1)
    if subtype and taxon_name.endswith(" subtype"):
        logger.warning(f"Taxon {taxon_id} ({taxon_name}) is a subtype taxon, under which "
                       f"NCBI no longer files new records. Use the species taxon "
                       f"(e.g. 11320, Influenza A virus) with --subtype to include them.")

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
        meta["subtype"] = subtype_hint(headers.get(acc, "")) or subtype or ""
    downloaded = {acc: m for acc, m in metadata.items() if acc in headers}
    if subtype:
        # the /serotype search is a text match, so check the record names agree
        other = {acc for acc, m in downloaded.items() if m["subtype"] != subtype}
        if other:
            logger.warning(f"{len(other)} sequences are named as a subtype other than "
                           f"{subtype} and are excluded.")
            downloaded = {acc: m for acc, m in downloaded.items() if acc not in other}
    taxon_name = influenza_label(taxon_name, subtype, segments)
    return GenomeSet(downloaded, genomes_fna, taxon_name, subsampled, list_date)
