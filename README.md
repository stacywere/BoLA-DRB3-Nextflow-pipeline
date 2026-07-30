## Pipeline structure

The pipeline is implemented using **Nextflow DSL2** and is organised into modular workflow components. The `main.nf` workflow acts as the controller, connecting individual modules responsible for sequence preprocessing, alignment, variant analysis, population genetics, and allele assignment.

Each module contains Nextflow processes that call reproducible scripts stored in the `bin/` directory. Software dependencies are managed through Conda environments defined in `envs/`.

```

Operating the pipeline
1. Prepare input files

Before running the pipeline, organise input data according to the expected directory structure.

Example:

data/
├── raw_sequences/
│   └── seqs/
│       ├── sample001.ab1
│       ├── sample002.ab1
│       └── ...
│
├── alleles.txt
│
└── metadata_filtered.csv

Required inputs
1. Sanger chromatograms

Location:

data/raw_sequences/seqs/

Required format:

.ab1 or .abi Sanger chromatogram files
Sample identifiers should correspond to identifiers used in the metadata file

These files are converted automatically to FASTQ/FASTA during the preprocessing stage.

2. Reference allele database

Location:

data/alleles.txt

The reference file should contain BoLA-DRB3 allele sequences in FASTA format or IPD-MHC style format.

Example:

>BoLA-DRB3*00101
ATGCGTACGTAGCTAGCTAG...

>BoLA-DRB3*00201
ATGCGTACGTAGATAGCTAG...

The pipeline automatically cleans the reference file and builds a BLAST database.

3. Sample metadata

Location:

data/metadata_filtered.csv

The metadata file should contain at minimum:

Column	Description
sample_id	Unique sample identifier matching sequence files
status	MAP infection status (positive/negative)
Breed	Animal breed information

Example:

sample_id,status,Breed
sample001,positive,Ankole
sample002,negative,Holstein

Additional metadata columns can be included for downstream analyses.

Running the pipeline
Standard Conda execution

Run the complete workflow using:

nextflow run main.nf -profile conda


PIPELINE TREE STRUCTURE:

BoLA_DRB3_Nextflow/
│
├── main.nf                         workflow controller; imports and connects
│                                   all pipeline modules
│
├── nextflow.config                  pipeline parameters, resource allocation,
│                                   execution profiles, and reporting settings
│
├── envs/
│   ├── tools.yml                    Conda environment containing command-line
│   │                                bioinformatics tools (BLAST, MAFFT,
│   │                                FastQC, MultiQC, seqkit, etc.)
│   │
│   └── r.yml                        Conda environment containing R,
│                                    Bioconductor, and statistical packages
│
├── modules/
│   │
│   ├── preprocessing.nf              raw sequence processing workflow
│   │   │
│   │   ├── AB1_TO_FASTQ             converts Sanger chromatograms (.ab1/.abi)
│   │   │                            into FASTQ/FASTA sequences
│   │   │
│   │   ├── FASTQC_MULTIQC            performs sequence quality assessment
│   │   │                            and generates QC reports
│   │   │
│   │   ├── QUALITY_TRIM              removes low-quality sequence regions
│   │   │                            using Phred-based trimming
│   │   │
│   │   ├── CLEAN_REFERENCE           prepares reference BoLA-DRB3 allele
│   │   │                            sequences for BLAST comparison
│   │   │
│   │   ├── MAKE_BLAST_DB             creates nucleotide BLAST database
│   │   │                            from reference alleles
│   │   │
│   │   ├── ORIENTATION_CHECK         determines sequence orientation by
│   │   │                            BLAST comparison
│   │   │
│   │   ├── FIX_ORIENTATION           reverse-complements sequences requiring
│   │   │                            orientation correction
│   │   │
│   │   ├── CONCAT_ORIENTED           combines corrected sequences into a
│   │   │                            single FASTA dataset
│   │   │
│   │   └── REMOVE_PRIMERS            removes PCR primer regions before
│   │                                alignment
│   │
│   ├── alignment.nf                  sequence alignment workflow
│   │   │
│   │   └── MAFFT_ALIGN               performs multiple sequence alignment
│   │                                using MAFFT
│   │
│   ├── variant_analysis.nf            variant discovery and SNP processing
│   │   │
│   │   ├── VARIABLE_SITES             identifies polymorphic alignment sites
│   │   │
│   │   ├── GENOTYPE_MATRIX            creates sample-by-position genotype
│   │   │                                matrix
│   │   │
│   │   ├── SNP_QC                     filters SNPs based on minor allele
│   │   │                                count and missingness thresholds
│   │   │
│   │   └── SNP_CATALOGUE              generates summary catalogue of
│   │                                    retained variants
│   │
│   ├── population_analysis.nf         population genetics and association
│   │                                  analysis workflow
│   │
│   │   ├── METADATA_MERGE             integrates genotype data with sample
│   │   │                                metadata
│   │   │
│   │   ├── ALLELE_FREQUENCY           calculates allele/nucleotide frequencies
│   │   │
│   │   ├── GENOTYPE_FREQUENCY         calculates observed genotype frequencies
│   │   │
│   │   ├── ASSOCIATION_TESTS          performs MAP case-control association
│   │   │                                analysis using Fisher's exact test
│   │   │                                with multiple-testing correction
│   │   │
│   │   ├── BREED_STATISTICS           evaluates breed-associated variation
│   │   │
│   │   └── VISUALIZATIONS             generates figures summarising genetic
│   │                                    variation and association results
│   │
│   └── allele_assignment.nf           reference allele comparison workflow
│       │
│       └── BEST_MATCH_ALLELE          performs BLAST-based best-reference
│                                      allele matching
│
├── bin/                              analysis scripts called by Nextflow
│   │                                  processes (automatically added to PATH)
│   │
│   ├── ab1_to_fastq.py                converts AB1 chromatograms into
│   │                                  FASTQ/FASTA sequence files
│   │
│   ├── fast_multi_qc.sh               runs FastQC and MultiQC quality
│   │                                  assessment
│   │
│   ├── strict_trim.py                 performs sliding-window Phred quality
│   │                                  trimming and removes poor sequences
│   │
│   ├── clean_ref.py                   cleans reference allele FASTA files
│   │                                  before BLAST database creation
│   │
│   ├── makeblastdb.sh                 builds BLAST nucleotide databases
│   │
│   ├── orientation_check.sh            checks sequence orientation against
│   │                                  BoLA-DRB3 reference sequences
│   │
│   ├── fix_orientation.sh              corrects reverse-complement sequences
│   │
│   ├── create_oriented_fasta.sh        combines oriented sequences into FASTA
│   │
│   ├── remove_primer.py                removes primer sequences
│   │
│   ├── mafft_align.sh                  executes MAFFT alignment
│   │
│   ├── helpers.R                       shared R functions including IUPAC
│   │                                  decoding, metadata loading, and utility
│   │                                  functions
│   │
│   ├── 01_variable_sites.R             identifies variable nucleotide positions
│   │
│   ├── 02_genotype_matrix.R             generates genotype matrix from alignment
│   │
│   ├── 03_snp_qc.R                     performs SNP filtering using MAC and
│   │                                  missingness thresholds
│   │
│   ├── 04_snp_catalogue.R              creates SNP summary tables
│   │
│   ├── 05_metadata_merge.R             merges variants with sample metadata
│   │
│   ├── 06_allele_frequency.R           calculates allele frequencies
│   │
│   ├── 07_genotype_frequency.R         calculates genotype frequencies
│   │
│   ├── 08_association_tests.R          performs Fisher's exact tests and
│   │                                  false discovery rate correction
│   │
│   ├── 09_breed_statistics.R            performs breed-level analyses
│   │
│   ├── 10_visualizations.R              generates analysis plots
│   │
│   ├── bola_utils.py                   shared Python functions for allele
│   │                                  assignment
│   │
│   └── best_match_allele.py            BLAST-based best-reference allele
│                                      assignment and summary generation
│
└── data/                              input data directory
    ├── raw_sequences/                  raw AB1 chromatogram files
    ├── alleles.txt                     reference allele sequences
    └── metadata_filtered.csv           sample metadata table
```

### Module overview

| Module                   | Purpose                                                                  |
| ------------------------ | ------------------------------------------------------------------------ |
| `preprocessing.nf`       | Converts raw chromatograms into cleaned, oriented, primer-free sequences |
| `alignment.nf`           | Performs multiple sequence alignment                                     |
| `variant_analysis.nf`    | Identifies variable sites, generates SNP matrices, and applies SNP QC    |
| `population_analysis.nf` | Calculates population statistics and performs MAP association analyses   |
| `allele_assignment.nf`   | Performs BLAST-based best-reference allele matching                      |

All scripts are maintained in the `bin/` directory and are executed through
Nextflow processes. This structure separates workflow logic from analysis
scripts, allowing individual steps to be updated, tested, or reused without
modifying the complete pipeline.
