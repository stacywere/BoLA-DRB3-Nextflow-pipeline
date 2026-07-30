# BoLA-DRB3 MAP Nextflow Pipeline

AB1 chromatograms → QC → orientation-corrected, primer-trimmed, MAFFT-aligned
consensus sequences → SNP/variant analysis → MAP-infection association
testing → BLAST best-reference allele matching. Every Nextflow process wraps
exactly one existing script — no scientific logic was rewritten, only
parametrized (CLI args instead of hardcoded filenames) and, in a few places,
hardened with clearer error messages.

## Layout

```
BoLA_DRB3_Nextflow/
├── main.nf                    workflow controller — wires modules together
├── nextflow.config             params, executor/resource settings, profiles
├── environment.yml             conda env: mafft, blast, seqkit, fastqc/multiqc, R, python
├── .gitignore
│
├── bin/                        every script, flat (Nextflow adds this to PATH automatically)
│   ├── ab1_to_fastq.py
│   ├── fast_multi_qc.sh
│   ├── strict_trim.py
│   ├── clean_ref.py
│   ├── makeblastdb.sh
│   ├── orientation_check.sh
│   ├── fix_orientation.sh
│   ├── create_oriented_fasta.sh
│   ├── remove_primer.py
│   ├── mafft_align.sh
│   ├── helpers.R                shared R functions (decode_iupac, load_metadata, ...)
│   ├── 01_variable_sites.R … 10_visualizations.R
│   ├── bola_utils.py             helpers for best_match_allele.py
│   └── best_match_allele.py      BLAST best-reference matching + MAP association
│
├── modules/
│   ├── preprocessing.nf         AB1_TO_FASTQ, FASTQC_MULTIQC, QUALITY_TRIM,
│   │                             CLEAN_REFERENCE, MAKE_BLAST_DB, ORIENTATION_CHECK,
│   │                             FIX_ORIENTATION, CONCAT_ORIENTED, REMOVE_PRIMERS
│   ├── alignment.nf              MAFFT_ALIGN
│   ├── variant_analysis.nf       VARIABLE_SITES, GENOTYPE_MATRIX, SNP_QC, SNP_CATALOGUE
│   ├── population_analysis.nf    METADATA_MERGE, ALLELE_FREQUENCY, GENOTYPE_FREQUENCY,
│   │                             ASSOCIATION_TESTS, BREED_STATISTICS, VISUALIZATIONS
│   └── allele_assignment.nf      BEST_MATCH_ALLELE
│
├── data/                        put your inputs here (see "Inputs" below)
└── results/                     created by Nextflow; publishDir output
```

Scripts live flat in `bin/` (not `bin/Python/`, `bin/R/`) because Nextflow
only auto-adds the top-level `bin/` directory to each process's `PATH` — a
subdirectory wouldn't be found. `best_match_allele.py` relies on this: it
does `sys.path.insert(0, dirname(__file__))` to find `bola_utils.py`, and
the R scripts' `helpers.R` is located the same way, so both need to sit
next to their dependency in the same flat directory.

## Pipeline order (as run in `main.nf`)

```
ab1_to_fastq.py
       │
       ├──────────────► fast_multi_qc.sh   (QC report only, not gating)
       ▼
strict_trim.py  ──► trimmed_fastas/
       │
       │   clean_ref.py ──► makeblastdb.sh ──► bola_allele_db
       │                                            │
       ▼                                            ▼
orientation_check.sh  (BLAST each trimmed FASTA against bola_allele_db)
       ▼
fix_orientation.sh  ──► trimmed_fastas_oriented/
       ▼
create_oriented_fasta.sh  ──► all_oriented.fasta
       ▼
remove_primer.py  ──► primer_removed.fasta
       ▼
mafft_align.sh  ──► aligned_drb3_trimmed.fasta + fastalist.txt
       │
       ├─────────────────────────────────────────────┐
       ▼                                              ▼
01_variable_sites.R → 02_genotype_matrix.R      best_match_allele.py
  → 03_snp_qc.R → 04_snp_catalogue.R             (needs bola_utils.py,
       ▼                                          alleles_ref_clean.fasta,
05_metadata_merge.R                               metadata_filtered.csv)
       ├── 06_allele_frequency.R
       ├── 07_genotype_frequency.R
       ├── 08_association_tests.R
       └── 09_breed_statistics.R (also needs fastalist.txt)
              ▼
       10_visualizations.R
```

This matches the order you specified, with `fast_multi_qc.sh` running
alongside (not gating) the main path, and `clean_ref.py` /
`makeblastdb.sh` forming the prerequisite branch that `orientation_check.sh`
needs before it can run.

## Inputs

Point `nextflow.config` (or `--flag` overrides) at:

| Param             | Default                             | What it is                                      |
|--------------------|--------------------------------------|--------------------------------------------------|
| `--ab1_dir`         | `data/raw_sequences/seqs`            | Directory of `.ab1`/`.abi` chromatogram files    |
| `--raw_reference`   | `data/alleles.txt`                   | Raw IPD-MHC-style reference (pipe-delimited headers) |
| `--metadata`        | `data/metadata_filtered.csv`         | `sample_id, status, Breed, ...`                  |

## Running

```bash
nextflow run main.nf
```

or with overrides:

```bash
nextflow run main.nf \
    --ab1_dir data/raw_sequences/seqs \
    --raw_reference data/alleles.txt \
    --metadata data/metadata_filtered.csv \
    --outdir results
```

Re-run after a failure/tweak without redoing finished steps:

```bash
nextflow run main.nf -resume
```

Run inside the bundled conda environment:

```bash
nextflow run main.nf -profile conda
```

## Outputs (`results/`)

```
results/
├── preprocessing/
│   ├── ab1_to_fastq/{fastqs, raw_reads.fastq, raw_reads.fasta}
│   ├── qc/{fastqc_out, multiqc_out}
│   ├── trimmed/trimmed_fastas/
│   ├── reference/alleles_ref_clean.fasta
│   ├── blastdb/bola_allele_db.*
│   ├── orientation/orientation_out/{orientation_results.tsv, no_blast_match.txt, empty_sequences.txt}
│   ├── oriented/trimmed_fastas_oriented/
│   ├── concat/all_oriented.fasta
│   └── primer_removed/primer_removed.fasta
│
├── alignment/{aligned_drb3.fasta, aligned_drb3_trimmed.fasta, fastalist.txt}
│
├── variants/{variable_positions.csv, genotype_matrix.{csv,rds}, snp_matrix_raw.rds,
│             genotype_matrix_qc.{csv,rds}, site_qc.csv, snp_catalogue.csv}
│
├── population/
│   ├── genotype_metadata.rds
│   ├── frequencies/{allele_frequencies.csv, allele_freq_by_infection.csv,
│   │                genotype_frequencies.csv, genotype_freq_by_infection.csv}
│   └── association/{fisher_infection_vs_allele.csv, fisher_infection_vs_genotype.csv,
│                     effect_size_top_variants.csv, breed_table.csv, breed_statistics.txt}
│
├── plots/{maf_distribution.png, manhattan_retained.png, coverage.png, missingness.png}
│
├── allele_assignment/results_bola_typing/
│   ├── query_sequences_ungapped.fasta
│   ├── blast_raw_hits.tsv
│   ├── best_match_reference_assignment.csv
│   ├── best_match_frequencies.csv
│   └── unassigned_samples.txt
│
└── pipeline_info/{trace.txt, report.html, timeline.html}
```

## Warning silencing (as requested)

- **`makeblastdb.sh`**: no longer lets a raw BLAST+ stack trace reach the
  console. It checks that `makeblastdb` is on `PATH`, checks the reference
  FASTA is non-empty, captures `makeblastdb`'s own stdout/stderr and only
  prints it if the exit code is non-zero, and verifies the `.nsq` index
  file actually got created. On success it prints a one-line summary
  (`N sequences indexed`) instead of BLAST's default log spam.
- **`orientation_check.sh`**: the `"Examining 5 or more matches is
  recommended"` notice (triggered because the script intentionally uses
  `-max_target_seqs 1` to get the single best hit) is filtered out of each
  sample's `blastn` stderr before it's shown. Any *other* stderr content is
  still surfaced, tagged with the sample name, so real problems aren't
  hidden. At the end it prints a summary: samples processed / matched / no
  match / empty.
- **`fix_orientation.sh`**: added `-t dna` to the `seqkit seq -r -p` call,
  which is exactly the flag seqkit was asking for — this removes the
  `"flag -t (--seq-type) is recommended"` warning rather than just hiding
  it. It also now prints a summary: how many sequences were left as-is
  (plus strand), how many were reverse-complemented (minus strand), and how
  many were skipped (e.g. missing input file or unrecognized strand value).
- The `full_refseq.fasta` / "No alias or index file found" error you saw
  is a mismatched-database error — it happens if `blastn` is pointed at a
  path that was never built with `makeblastdb`. `blastloop.sh` (which
  queries `full_refseq.fasta`) isn't wired into this pipeline for that
  reason; `orientation_check.sh` and `best_match_allele.py` each build (or
  are given) their own valid BLAST database before querying it, so this
  specific error shouldn't recur as part of `main.nf`. If you still need
  `blastloop.sh` for something separate, point its `-db` at a database
  you've actually run `makeblastdb` on.

## Requirements

NCBI BLAST+ (`makeblastdb`, `blastn`), `mafft`, `trimal`, `seqkit`,
`fastqc`, `multiqc`, Python 3 with `biopython`, `pandas`, `numpy`, `scipy`,
`statsmodels`, and R with `Biostrings`, `tidyverse`, `ggplot2`, `pegas`,
`adegenet`. All pinned in `environment.yml` — see `-profile conda` above.

## Not included

`orientation_check.sh` and `fix_orientation.sh` replace the need for a
separate `orient_sequences.py` mentioned in earlier planning notes — that
script was never provided, and this pipeline's actual orientation logic
(BLAST-then-reverse-complement) already lives in the two shell scripts
above. `blastloop.sh` (queries `full_refseq.fasta`) is not part of the
Nextflow DAG — see the warning-silencing note above for why.
