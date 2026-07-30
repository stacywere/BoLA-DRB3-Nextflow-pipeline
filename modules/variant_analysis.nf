// modules/variant_analysis.nf
// Variable-site detection -> genotype matrix -> QC -> SNP catalogue.
// Wraps scripts/R 01-04 (see bin/).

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

process GENOTYPE_MATRIX {
    tag "genotype_matrix"
    conda "${projectDir}/envs/r.yml"
    publishDir "${params.outdir}/variants", mode: 'copy'

    input:
    path aligned_trimmed
    path variable_positions

    output:
    path "genotype_matrix.csv", emit: genotype_csv
    path "genotype_matrix.rds", emit: genotype_rds
    path "snp_matrix_raw.rds",  emit: snpmat_rds

    script:
    """
    02_genotype_matrix.R ${aligned_trimmed} ${variable_positions} \\
        genotype_matrix.csv genotype_matrix.rds snp_matrix_raw.rds
    """
}

process SNP_QC {
    tag "snp_qc"
    conda "${projectDir}/envs/r.yml"
    publishDir "${params.outdir}/variants", mode: 'copy'

    input:
    path genotype_rds

    output:
    path "genotype_matrix_qc.csv", emit: qc_csv
    path "genotype_matrix_qc.rds", emit: qc_rds
    path "site_qc.csv",            emit: site_qc_csv

    script:
    """
    03_snp_qc.R ${genotype_rds} genotype_matrix_qc.csv genotype_matrix_qc.rds site_qc.csv \\
        ${params.mac_threshold} ${params.miss_threshold}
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
