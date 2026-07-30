#!/usr/bin/env nextflow
/*
 * BoLA-DRB3 MAP pipeline
 * =======================
 * AB1 chromatograms -> QC -> quality trim -> orientation fix -> primer
 * removal -> MAFFT alignment -> SNP/variant analysis -> population
 * genetics / association testing -> BLAST best-reference allele matching.
 *
 * Every process wraps exactly one existing script from bin/ (which
 * Nextflow automatically adds to PATH). No script logic was rewritten —
 * only parametrized (CLI args instead of hardcoded filenames) and, where
 * noted in bin/, hardened with clearer error messages / warning filtering.
 *
 * Usage:
 *   nextflow run main.nf
 *   nextflow run main.nf -resume
 *   nextflow run main.nf --ab1_dir data/raw_sequences/seqs \
 *       --raw_reference data/alleles.txt --metadata data/metadata_filtered.csv
 */

nextflow.enable.dsl = 2

include { AB1_TO_FASTQ; FASTQC_MULTIQC; QUALITY_TRIM; CLEAN_REFERENCE; MAKE_BLAST_DB; ORIENTATION_CHECK; FIX_ORIENTATION; CONCAT_ORIENTED; REMOVE_PRIMERS } from './modules/preprocessing.nf'
include { MAFFT_ALIGN } from './modules/alignment.nf'
include { VARIABLE_SITES; GENOTYPE_MATRIX; SNP_QC; SNP_CATALOGUE } from './modules/variant_analysis.nf'
include { METADATA_MERGE; ALLELE_FREQUENCY; GENOTYPE_FREQUENCY; ASSOCIATION_TESTS; BREED_STATISTICS; VISUALIZATIONS } from './modules/population_analysis.nf'
include { BEST_MATCH_ALLELE } from './modules/allele_assignment.nf'

workflow {

    // ── Inputs ──────────────────────────────────────────────────────
    ab1_dir       = Channel.fromPath(params.ab1_dir,       type: 'dir', checkIfExists: true)
    raw_reference = Channel.fromPath(params.raw_reference, checkIfExists: true)
    metadata      = Channel.fromPath(params.metadata,      checkIfExists: true)

    // ── 1-3: AB1 -> FASTQ -> QC report + quality trim ─────────────────
    AB1_TO_FASTQ(ab1_dir)
    FASTQC_MULTIQC(AB1_TO_FASTQ.out.fastq_dir)
    QUALITY_TRIM(AB1_TO_FASTQ.out.fastq_dir)

    // ── 4-5: clean reference + build BLAST db (needed for orientation) ─
    CLEAN_REFERENCE(raw_reference)
    MAKE_BLAST_DB(CLEAN_REFERENCE.out.clean_ref)

    // ── 7-9: orientation check/fix, concatenate ───────────────────────
    ORIENTATION_CHECK(
        QUALITY_TRIM.out.trimmed_dir,
        MAKE_BLAST_DB.out.db_files,
        MAKE_BLAST_DB.out.db_prefix
    )
    FIX_ORIENTATION(QUALITY_TRIM.out.trimmed_dir, ORIENTATION_CHECK.out.results_tsv)
    CONCAT_ORIENTED(FIX_ORIENTATION.out.oriented_dir)

    // ── 10: primer removal ─────────────────────────────────────────────
    REMOVE_PRIMERS(CONCAT_ORIENTED.out.all_oriented)

    // ── 11: MAFFT alignment + trimAl + fastalist.txt ───────────────────
    MAFFT_ALIGN(REMOVE_PRIMERS.out.primer_removed)

    // ── 12: variant analysis (R 01-04) ─────────────────────────────────
    VARIABLE_SITES(MAFFT_ALIGN.out.aligned_trimmed)
    GENOTYPE_MATRIX(MAFFT_ALIGN.out.aligned_trimmed, VARIABLE_SITES.out.variable_positions)
    SNP_QC(GENOTYPE_MATRIX.out.genotype_rds)
    SNP_CATALOGUE(SNP_QC.out.qc_rds, SNP_QC.out.site_qc_csv, GENOTYPE_MATRIX.out.snpmat_rds)

    // ── population genetics / association (R 05-10) ────────────────────
    METADATA_MERGE(SNP_QC.out.qc_rds, metadata)
    ALLELE_FREQUENCY(METADATA_MERGE.out.geno_meta_rds)
    GENOTYPE_FREQUENCY(METADATA_MERGE.out.geno_meta_rds)
    ASSOCIATION_TESTS(METADATA_MERGE.out.geno_meta_rds)
    BREED_STATISTICS(metadata, MAFFT_ALIGN.out.fastalist)
    VISUALIZATIONS(SNP_CATALOGUE.out.catalogue_csv, ASSOCIATION_TESTS.out.allele_fisher_csv)

    // ── 15-16: BLAST best-reference allele matching ────────────────────
    BEST_MATCH_ALLELE(
        MAFFT_ALIGN.out.aligned_trimmed,
        metadata,
        CLEAN_REFERENCE.out.clean_ref
    )
}
