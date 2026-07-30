// modules/population_analysis.nf
// Metadata merge -> allele/genotype frequencies -> association tests ->
// breed statistics -> plots. Wraps scripts/R 05-10 (see bin/).

process METADATA_MERGE {
    tag "metadata_merge"
    conda "${projectDir}/envs/r.yml"
    publishDir "${params.outdir}/population", mode: 'copy'

    input:
    path qc_rds
    path metadata

    output:
    path "genotype_metadata.rds", emit: geno_meta_rds

    script:
    """
    05_metadata_merge.R ${qc_rds} ${metadata} genotype_metadata.rds
    """
}

process ALLELE_FREQUENCY {
    tag "allele_frequency"
    conda "${projectDir}/envs/r.yml"
    publishDir "${params.outdir}/population/frequencies", mode: 'copy'

    input:
    path geno_meta_rds

    output:
    path "allele_frequencies.csv"
    path "allele_freq_by_infection.csv"

    script:
    """
    06_allele_frequency.R ${geno_meta_rds} allele_frequencies.csv allele_freq_by_infection.csv
    """
}

process GENOTYPE_FREQUENCY {
    tag "genotype_frequency"
    conda "${projectDir}/envs/r.yml"
    publishDir "${params.outdir}/population/frequencies", mode: 'copy'

    input:
    path geno_meta_rds

    output:
    path "genotype_frequencies.csv"
    path "genotype_freq_by_infection.csv"

    script:
    """
    07_genotype_frequency.R ${geno_meta_rds} genotype_frequencies.csv genotype_freq_by_infection.csv
    """
}

process ASSOCIATION_TESTS {
    tag "association_tests"
    conda "${projectDir}/envs/r.yml"
    publishDir "${params.outdir}/population/association", mode: 'copy'

    input:
    path geno_meta_rds

    output:
    path "fisher_infection_vs_allele.csv",   emit: allele_fisher_csv
    path "fisher_infection_vs_genotype.csv"
    path "effect_size_top_variants.csv"

    script:
    """
    08_association_tests.R ${geno_meta_rds} \\
        fisher_infection_vs_allele.csv \\
        fisher_infection_vs_genotype.csv \\
        effect_size_top_variants.csv \\
        ${params.sig_threshold} ${params.top_n}
    """
}

process BREED_STATISTICS {
    tag "breed_statistics"
    conda "${projectDir}/envs/r.yml"
    publishDir "${params.outdir}/population/association", mode: 'copy'

    input:
    path metadata
    path fastalist

    output:
    path "breed_table.csv"
    path "breed_statistics.txt"

    script:
    """
    09_breed_statistics.R ${metadata} ${fastalist} breed_table.csv breed_statistics.txt
    """
}

process VISUALIZATIONS {
    tag "visualizations"
    conda "${projectDir}/envs/r.yml"
    publishDir "${params.outdir}/plots", mode: 'copy'

    input:
    path catalogue_csv
    path allele_fisher_csv

    output:
    path "*.png"

    script:
    """
    10_visualizations.R ${catalogue_csv} ${allele_fisher_csv} .
    """
}
