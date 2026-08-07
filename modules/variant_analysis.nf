// modules/variant_analysis.nf
// Variable-site detection -> consensus nucleotide matrix -> QC -> SNP
// catalogue. 

process VARIABLE_SITES {
    tag "variable_sites"
    conda "${projectDir}/envs/r.yml"
    publishDir "${params.outdir}/variants", mode: 'copy'

    input:
    path aligned_trimmed

    output:
    path "variable_positions.csv", emit: variable_positions

    script:
    """
    01_variable_sites.R ${aligned_trimmed} variable_positions.csv
    """
}

process CONSENSUS_MATRIX {
    tag "consensus_matrix"
    conda "${projectDir}/envs/r.yml"
    publishDir "${params.outdir}/variants", mode: 'copy'

    input:
    path aligned_trimmed
    path variable_positions

    output:
    path "consensus_matrix.csv", emit: consensus_csv
    path "consensus_matrix.rds", emit: consensus_rds
    path "snp_matrix_raw.rds",   emit: snpmat_rds

    script:
    """
    02_consensus_matrix.R ${aligned_trimmed} ${variable_positions} \\
        consensus_matrix.csv consensus_matrix.rds snp_matrix_raw.rds
    """
}

process SNP_QC {
    tag "snp_qc"
    conda "${projectDir}/envs/r.yml"
    publishDir "${params.outdir}/variants", mode: 'copy'

    input:
    path consensus_rds

    output:
    path "consensus_matrix_qc.csv", emit: qc_csv
    path "consensus_matrix_qc.rds", emit: qc_rds
    path "site_qc.csv",             emit: site_qc_csv

    script:
    """
    03_snp_qc.R ${consensus_rds} consensus_matrix_qc.csv consensus_matrix_qc.rds site_qc.csv \\
        ${params.mnc_threshold} ${params.miss_threshold}
    """
}

process SNP_CATALOGUE {
    tag "snp_catalogue"
    conda "${projectDir}/envs/r.yml"
    publishDir "${params.outdir}/variants", mode: 'copy'

    input:
    path qc_rds
    path site_qc_csv
    path snpmat_rds

    output:
    path "snp_catalogue.csv", emit: catalogue_csv

    script:
    """
    04_snp_catalogue.R ${qc_rds} ${site_qc_csv} ${snpmat_rds} snp_catalogue.csv
    """
}
