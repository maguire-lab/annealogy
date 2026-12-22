<h1 align="center">
  <img src="docs/logo.webp" alt="annealogy logo" width="200"><br>
  annealogy
</h1>

<p align="center">
  <a href="https://github.com/maguire-lab/annealogy/actions/workflows/tests.yml"><img src="https://github.com/maguire-lab/annealogy/actions/workflows/tests.yml/badge.svg" alt="Tests"></a>
</p>

Evaluate how well PCR primer/probe sets cover the publicly available genomes of
a viral taxon. annealogy downloads the genomes from NCBI, aligns every oligo
against them, classifies primer-template mismatches by risk, and reports coverage
overall, by collection year, and by lineage.

## Installation

<!---
From PyPI:

```sh
pip install annealogy
```

pip doesn't install the external tools: annealogy also needs
[bowtie2](https://github.com/BenLangmead/bowtie2) and NCBI
[datasets](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/command-line-tools/download-and-install/)
on your `PATH`, and optionally [mashtree](https://github.com/lskatz/mashtree)
for the lineage tree. Bioconda installs bowtie2 and datasets for you
(once the recipe in `recipes/annealogy` is accepted):

```sh
conda install -c conda-forge -c bioconda annealogy
```
--->

For development, dependencies are managed with [pixi](https://pixi.sh):

```sh
pixi install
```

mashtree (used for the lineage tree) lives in a separate `tree` environment
because its dependencies conflict with Python 3.14. The `annealogy` and `test`
tasks install it and point to it via `$MASHTREE` automatically. Outside pixi,
set `$MASHTREE` to the mashtree executable or put it on your `PATH`. If
mashtree is not found, the lineage tree step is skipped.

## Usage

```sh
pixi run annealogy PRIMERS_FASTA TAXON_ID [OPTIONS]
```

For example, to evaluate influenza A assays against human isolates released
since 2020, keeping downloads for reuse:

```sh
pixi run annealogy primers/flu_a.fasta 11320 \
    --released-after 2020-01-01 --workdir cache/flu_a -o results/flu_a.tsv
```

`primers/targets.tsv` lists the bundled primer files with their NCBI taxon IDs.

### Influenza

NCBI no longer files new influenza records under subtype or strain taxa. They
sit directly under the species (Influenza A virus, 11320), and the subtype is
only in each record's `/serotype` qualifier. A subtype taxon such as H1N1
(114727) therefore misses most genomes, including nearly all recent ones. To
select influenza genomes by subtype, pass the species taxon with `--subtype`.
For example, to evaluate the bundled A(H1N1)pdm09 HA assays against H1N1
viruses collected since the 2009 pandemic (see [Example](#example)):

```sh
pixi run annealogy primers/flu_a_h1pdm.fasta 11320 --subtype H1N1 --segment 4 \
    --collected-after 2009-01-01 --workdir cache/flu_h1pdm -o results/flu_h1pdm.tsv
```

`--segment` (repeatable) keeps only the segments the assays target, e.g. 4
for HA, 6 for NA and 7 for M, which cuts the download up to eightfold. It works
with or without `--subtype`, for influenza A or B. With either option, the
genome list comes from an Entrez search of NCBI's nucleotide database (see
Method). Setting `$NCBI_API_KEY` to an NCBI API key (from your NCBI account
settings) makes the search faster.

When installed with pip or conda, run `annealogy` directly (or
`python -m annealogy`).

### Primer FASTA

Each record is one oligo. Oligos are grouped into assays by name, and the role
(forward, reverse or probe) is taken either from an ID suffix:

```
>amp_fwd        (also _F, _fw, _forward; _rev, _R, _rv, _reverse; _probe, _P, _prb)
```

or from a word in the description (FWD/forward, REV/reverse, Probe/prb), in
which case the words before it name the assay:

```
>FluA 15plex FWD Matrix(M) WHO/CDC        (assay FluA_15plex)
gaccratcctgtcacctctgac
>FluA 15plex REV Matrix(M) WHO/CDC
agggcattytggacaaakcgtcta
>FluA 15plex Probe Matrix(M) WHO/CDC
tgcagtcctcgctcactgggcacg
```

Spaces and other characters that aren't letters, digits, `.` or `-` in assay
names are replaced by `_`.

Every assay needs a forward and a reverse primer; the probe is optional. IUPAC
degenerate bases are supported: each primer is expanded to all concrete
variants and the best-matching variant is used at each site.

### Options

| Option | Default | Description |
|---|---|---|
| `-r, --released-after YYYY-MM-DD` | | Only genomes released on or after this date |
| `-C, --collected-after YYYY-MM-DD` | | Only genomes collected on or after this date; those with no collection date, or dated only to a year or month that starts before it, are excluded |
| `-a, --all-genomes` | off | Don't subsample large taxa |
| `-n, --subsample-threshold` | 1000 | Subsample when a taxon has more genomes than this |
| `-f, --subsample-fraction` | 0.1 | Fraction of genomes kept when subsampling |
| `-s, --seed` | 0 | Random seed for subsampling and tree genome selection; keep it fixed to reuse a workdir |
| `-H, --host` | human | Host the viruses were isolated from |
| `-S, --subtype` | | Influenza A only: only genomes of this subtype, e.g. H1N1 (use with taxon 11320) |
| `-g, --segment` | | Influenza only: only this segment (1-8); repeat for several |
| `-w, --workdir DIR` | temp dir | Keep and reuse the genome list, downloads, index and alignments |
| `-o, --output` | `annealogy_results.tsv` | Results TSV; also the prefix for other outputs |
| `-b, --download-batch-size` | 5000 | Accessions per `datasets` request |
| `-m, --score-min` | `L,-0.6,-1.5` | bowtie2 `--score-min`; lower admits more divergent binding sites |
| `-N, --skip-ref-n` | off | Don't count reference N bases under an oligo as mismatches |
| `-L, --max-amplicon` | 1000 | Amplicons longer than this (bp) are high risk |
| `-V, --max-variants-warn` | 1024 | Warn when a degenerate primer expands to more variants |
| `-F, --locus-flank` | 50 | Flank (bp) around amplicons used in the locus check |
| `-R, --max-locus-reps` | 50 | Distinct amplicons per assay used in the locus check |
| `-T, --tree-size` | 500 | Genomes in the lineage tree (0 to skip) |
| `-c, --min-clade` | 10 | Smallest clade reported as poorly covered |
| `-p, --poor-coverage` | 50 | Coverage (%) below which a clade is poorly covered |
| `-y, --min-year-genomes` | 10 | Years with fewer assessable genomes are shown as sparse in plots |
| `-t, --threads` | all CPUs | Threads for bowtie2 and mashtree |
| `-v, --verbose` | off | Debug logging |
| `-h, --help` | | Show help and exit |

## Method

1. **Download.** `datasets summary virus genome` lists the genomes of the taxon
   from the given host. Segments of a segmented virus (e.g. influenza) are
   grouped by isolate so that each genome is evaluated as a whole. Large taxa
   are randomly subsampled by genome. Sequences are then downloaded in batches.

   With `--subtype` or `--segment`, the list instead starts from an Entrez
   search of the nucleotide database for influenza records of the taxon whose
   `/serotype` qualifier is the subtype (or that are filed under the subtype's
   taxon), and whose `/segment` qualifier is one of the segments. The matching
   accessions are summarised with `datasets`, which applies the host and
   release-date filters. Records that Entrez lists but NCBI Virus doesn't yet
   have are left out. Sequences whose FASTA header names a different subtype
   are excluded after download.
2. **Align.** Every oligo variant is aligned with bowtie2 in end-to-end mode,
   reporting all hits (`-a`). End-to-end alignment scores 3' mismatches rather
   than clipping them, and gapped alignment catches indels.
3. **Amplicons.** For each sequence, forward and reverse hits on opposite
   strands facing each other form candidate amplicons. The pairing with the
   fewest edits (then shortest length) is kept, and the probe must bind inside
   it. The best amplicon across a genome's sequences is used.
4. **Risk.** Each oligo site is classified as:
   - **high**: any indel; a mismatch within the last 5 nt of a primer's 3'
     end; or a mismatch in the central probe region (more than 5 nt from
     either end)
   - **moderate**: >=3 mismatches
   - **low**: otherwise

   bowtie2 stores every ambiguous reference base as N. An N under an oligo
   counts as a mismatch, and a warning reports how many genomes this affects
   per assay. With `--skip-ref-n` they are ignored instead.

   A genome's overall risk is high if any oligo is high risk, the probe does
   not bind within the amplicon, or the amplicon exceeds `--max-amplicon`. It
   is moderate if any oligo is moderate or there are >=3 mismatches across all
   oligos. Genomes with no amplicon are `no_match`. Only low-risk genomes count
   as covered.
5. **Locus check.** Many NCBI records are partial, so a missing amplicon may
   just mean the target region wasn't sequenced. Amplicons found in other
   genomes, with flanking sequence, are aligned locally against every sequence.
   Genomes that span the target locus but don't amplify are `no_match`; those
   that don't span it are `not_assessable` and are excluded from coverage.
6. **Summaries.** Coverage is reported overall and per
   collection year, and plotted over time. An approximate whole-genome tree is
   built with mashtree from a sample of assessable genomes. The most specific
   clades with coverage below `--poor-coverage` are reported.

## Outputs

With `-o results/flu_a.tsv`:

| File | Contents |
|---|---|
| `results/flu_a.tsv` | One row per genome and assay: accession, subtype, dates, amplicon coordinates and size, per-oligo mismatches and risk, overall risk, covered |
| `results/flu_a_<assay>_temporal.png` | Coverage, sample size, risk composition and per-oligo high-risk rates by collection year |
| `results/flu_a_tree.nwk` | mashtree lineage tree (Newick) |
| `results/flu_a_<assay>_tree.png` | Tree with branches coloured by risk (grey where descendants differ), year and subtype strips, and poorly covered clades marked |
| `results/flu_a_<assay>_poor_clades.tsv` | Poorly covered clades: size, coverage with CI, main failure, subtypes, years, example genomes |

Coverage and temporal summary tables are also printed to stdout.

## Example

The PIV3 HN assay in `primers/piv3.fasta`, evaluated against all 4,143 human
parainfluenza virus 3 genomes in NCBI Virus (downloaded September 2026):

```sh
pixi run annealogy primers/piv3.fasta 11216 --all-genomes --seed 42 -o results/piv3_all.tsv
```

Of the 3,345 genomes that span the target locus, 72.5% (95% CI 70.9-74.0%)
are low risk. Coverage dips in 2021 and 2023, and the per-oligo panel shows
that the probe accounts for nearly all high-risk binding:

![PIV3 HN coverage by collection year](https://raw.githubusercontent.com/maguire-lab/annealogy/main/docs/piv3_temporal.png)

The failures cluster by lineage. Five clades of at least 10 genomes have
coverage below 50%, from 0% to 36%, and in each one the probe is the main
failure:

![PIV3 HN lineage tree coloured by PCR risk](https://raw.githubusercontent.com/maguire-lab/annealogy/main/docs/piv3_tree.png)

## Package layout

| Module | Contents |
|---|---|
| `annealogy/cli.py` | Command-line interface and pipeline |
| `annealogy/download.py` | NCBI metadata, subsampling and genome download |
| `annealogy/primers.py` | Primer FASTA parsing and IUPAC expansion |
| `annealogy/align.py` | bowtie2 indexing, alignment and SAM parsing |
| `annealogy/scoring.py` | Mismatch risk, amplicon detection, per-genome scoring |
| `annealogy/locus.py` | Target-locus coverage check |
| `annealogy/summary.py` | Coverage statistics and text summaries |
| `annealogy/plotting.py` | Temporal and tree figures |
| `annealogy/lineage.py` | mashtree and poorly covered clades |
| `annealogy/utils.py` | Shared helpers |

## Tests

```sh
pixi run test
```

The bowtie2 and mashtree integration tests are skipped if those tools aren't
available. GitHub Actions runs the tests on every push and pull request
(`.github/workflows/tests.yml`).

| Path | Contents |
|---|---|
| `tests/test_annealogy.py` | Parsing, alignment, scoring, locus check, download and CLI tests |
| `tests/test_annealogy_viz.py` | Plot and lineage tree tests |
| `tests/data/flua_15plex.fasta` | FluA 15plex assay in description-style FASTA |
| `tests/data/15plex_panel.txt` | Full 15plex primer/probe panel (name, sequence, count) |

## License

Copyright (C) 2026 Finlay Maguire

annealogy is free software: you can redistribute it and/or modify it under the
terms of the GNU General Public License as published by the Free Software
Foundation, either version 3 of the License, or (at your option) any later
version. See [LICENSE](LICENSE) for the full text.
