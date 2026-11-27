"""Command-line interface: runs the full primersweep pipeline."""

import logging
import os
import shutil
import sys
import tempfile
from pathlib import Path
from typing import Optional

import click

from primersweep.align import (build_bowtie2_index, parse_sam_hits, run_bowtie2,
                               write_primer_queries)
from primersweep.download import download_genomes
from primersweep.locus import parse_locus_hits, run_bowtie2_local, write_locus_queries
from primersweep.primers import PrimerError, parse_primers
from primersweep.scoring import best_amplicons, score_genomes
from primersweep.summary import summarise_results
from primersweep.utils import logger


@click.command(context_settings={"help_option_names": ["-h", "--help"]})
@click.argument("primers_fasta", type=click.Path(exists=True, path_type=Path))
@click.argument("taxon_id")
@click.option(
    "-u", "--updated-since", default=None, type=click.DateTime(formats=["%Y-%m-%d"]),
    help="Only include genomes released on or after this date (YYYY-MM-DD).",
)
@click.option(
    "-a", "--all-genomes", is_flag=True, default=False,
    help="Evaluate all genomes rather than subsampling when more than "
         "--subsample-threshold are available.",
)
@click.option(
    "-n", "--subsample-threshold", default=1000, show_default=True, type=click.IntRange(min=1),
    help="Subsample genomes when a taxon has more than this many.",
)
@click.option(
    "-f", "--subsample-fraction", default=0.1, show_default=True,
    type=click.FloatRange(0, 1, min_open=True),
    help="Fraction of genomes kept when subsampling.",
)
@click.option(
    "-b", "--download-batch-size", default=5000, show_default=True, type=click.IntRange(min=1),
    help="Accessions per `datasets download` request.",
)
@click.option(
    "-H", "--host", default="human", show_default=True,
    help="Host species the viruses were isolated from.",
)
@click.option(
    "-s", "--seed", default=None, type=int,
    help="Random seed for reproducible subsampling.",
)
@click.option(
    "-w", "--workdir", default=None, type=click.Path(file_okay=False, path_type=Path),
    help="Keep (and reuse) the genome list, downloaded genomes and alignments "
         "here (default: temporary directory, deleted on exit).",
)
@click.option(
    "-o", "--output", default="primersweep_results.tsv", type=click.Path(path_type=Path),
    help="Output TSV file path; plots and tree files share its name as a prefix.",
)
@click.option(
    # Relaxed relative to the bowtie2 default (L,-0.6,-0.6) so that divergent
    # primers with several mismatches (or a small indel) still align and are
    # scored as high/moderate risk rather than dropped as no_match. With the
    # default mismatch penalty of 6, this admits roughly 5 mismatches on a
    # 20 nt primer and ~7 on a 30 nt primer.
    "-m", "--score-min", default="L,-0.6,-1.5", show_default=True,
    help="bowtie2 end-to-end --score-min function; lower admits more "
         "mismatches/indels (reported as high risk rather than no_match).",
)
@click.option(
    "-L", "--max-amplicon", default=2000, show_default=True, type=click.IntRange(min=1),
    help="Amplicons longer than this (bp) are high risk.",
)
@click.option(
    "-V", "--max-variants-warn", default=1024, show_default=True, type=click.IntRange(min=1),
    help="Warn when a degenerate primer expands to more variants than this.",
)
@click.option(
    "-F", "--locus-flank", default=50, show_default=True, type=click.IntRange(min=0),
    help="Flank (bp) either side of amplicons used in the target-locus check.",
)
@click.option(
    "-R", "--max-locus-reps", default=50, show_default=True, type=click.IntRange(min=1),
    help="Distinct amplicons per assay used in the target-locus check.",
)
@click.option(
    "-T", "--tree-size", default=500, show_default=True, type=click.IntRange(min=0),
    help="Genomes to include in the mashtree lineage tree (0 to skip).",
)
@click.option(
    "-c", "--min-clade", default=10, show_default=True, type=click.IntRange(min=2),
    help="Smallest clade reported as a poorly covered lineage.",
)
@click.option(
    "-p", "--poor-coverage", default=50.0, show_default=True,
    type=click.FloatRange(0, 100),
    help="Clades with coverage (%) below this are reported as poorly covered.",
)
@click.option(
    "-y", "--min-year-genomes", default=10, show_default=True, type=click.IntRange(min=1),
    help="Years with fewer assessable genomes are drawn as open markers and "
         "omitted from per-oligo rates in temporal plots.",
)
@click.option(
    "-t", "--threads", default=lambda: os.cpu_count() or 4,
    show_default="all CPUs", type=click.IntRange(min=1),
    help="Threads for bowtie2 and mashtree.",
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
    subsample_threshold: int,
    subsample_fraction: float,
    download_batch_size: int,
    host: str,
    seed: Optional[int],
    workdir: Optional[Path],
    output: Path,
    score_min: str,
    max_amplicon: int,
    max_variants_warn: int,
    locus_flank: int,
    max_locus_reps: int,
    tree_size: int,
    min_clade: int,
    poor_coverage: float,
    min_year_genomes: int,
    threads: int,
    verbose: bool,
) -> None:
    """Evaluate primer coverage and mismatch risk across viral genomes."""
    logging.basicConfig(
        level=logging.DEBUG if verbose else logging.INFO,
        format="%(asctime)s %(levelname)s %(message)s",
        datefmt="%H:%M:%S",
        stream=sys.stderr,
    )
    # matplotlib import is slow; defer
    from primersweep.lineage import lineage_tree
    from primersweep.plotting import plot_temporal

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
            subsample_threshold=subsample_threshold,
            subsample_fraction=subsample_fraction,
            batch_size=download_batch_size,
        )
        n_genomes = len({m["genome_id"] for m in metadata.values()})
        logger.info(f"Downloaded {len(metadata)} sequences from {n_genomes} genomes.")

        index_prefix = workdir / f"{genomes_fna.stem}_idx"
        if any(Path(f"{index_prefix}.1.{ext}").exists() for ext in ("bt2", "bt2l")):
            logger.info("Using cached bowtie2 index.")
        else:
            logger.info("Building bowtie2 index...")
            build_bowtie2_index(genomes_fna, index_prefix, threads=threads)

        query_fasta = workdir / "primers.fasta"
        id_map = write_primer_queries(primers, query_fasta,
                                      max_variants_warn=max_variants_warn)
        sam_out = workdir / "bowtie2_hits.sam"
        logger.info("Aligning primers...")
        run_bowtie2(query_fasta, index_prefix, sam_out,
                    score_min=score_min, threads=threads)
        hits = parse_sam_hits(sam_out, id_map, primers)
        amplicons = best_amplicons(hits, primers, metadata, max_amplicon=max_amplicon)

        locus_covered: set[tuple[str, str]] = set()
        if amplicons:
            logger.info("Checking which genomes span the target locus...")
            locus_fasta = workdir / "loci.fasta"
            query_map = write_locus_queries(amplicons, genomes_fna, locus_fasta,
                                            flank=locus_flank, max_reps=max_locus_reps)
            locus_sam = workdir / "loci.sam"
            run_bowtie2_local(locus_fasta, index_prefix, locus_sam, threads=threads)
            locus_covered = parse_locus_hits(locus_sam, query_map)
        rows = score_genomes(amplicons, primers, metadata, locus_covered)

        df = summarise_results(rows)
        df.drop(columns="year").to_csv(output, sep="\t", index=False)
        logger.info(f"Full results written to {output}")

        for path in plot_temporal(df, prefix, min_n=min_year_genomes):
            logger.info(f"Temporal plot written to {path}")

        if tree_size:
            lineage_tree(df, metadata, genomes_fna, workdir, prefix,
                         tree_size, seed, min_clade, poor_coverage, threads=threads)
    finally:
        if cleanup:
            shutil.rmtree(workdir, ignore_errors=True)
