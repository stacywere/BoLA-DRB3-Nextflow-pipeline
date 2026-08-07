// modules/population_analysis.nf
// Metadata merge -> consensus nucleotide frequencies -> association
// tests -> breed statistics -> plots. 

process METADATA_MERGE {
    tag "metadata_merge"
    conda "${projectDir}/envs/r.yml"
    publishDir "${params.outdir}/population", mode: 'copy'

    input:
    path qc_rds
    path metadata

    output:
    path "consensus_metadata.rds", emit: consensus_meta_rds

    script:
    """
    05_metadata_merge.R ${qc_rds} ${metadata} consensus_metadata.rds
    """
}

process NUCLEOTIDE_FREQUENCY {
    tag "nucleotide_frequency"
    conda "${projectDir}/envs/r.yml"
    publishDir "${params.outdir}/population/frequencies", mode: 'copy'

    input:
    path consensus_meta_rds

    output:
    path "nucleotide_frequencies.csv"
    path "nucleotide_freq_by_infection.csv"

    script:
    """
    07_nucleotide_frequency.R ${consensus_meta_rds} nucleotide_frequencies.csv nucleotide_freq_by_infection.csv
    """
}

process ASSOCIATION_TESTS {
    tag "association_tests"
    conda "${projectDir}/envs/r.yml"
    publishDir "${params.outdir}/population/association", mode: 'copy'

    input:
    path consensus_meta_rds

    output:
    path "fisher_infection_vs_nucleotide.csv", emit: nucleotide_fisher_csv
    path "effect_size_top_variants.csv"

    script:
    """
    08_nucleotide_association.R ${consensus_meta_rds} \\
        fisher_infection_vs_nucleotide.csv \\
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
    path nucleotide_fisher_csv

    output:
    path "*.png"

    script:
    """
    10_visualizations.R ${catalogue_csv} ${nucleotide_fisher_csv} .
    """
}
