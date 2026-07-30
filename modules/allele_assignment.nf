// modules/allele_assignment.nf
// BLAST-based best-reference matching (see bin/best_match_allele.py's
// docstring for important interpretation caveats — this is NOT phased
// allele calling).

process BEST_MATCH_ALLELE {
    tag "best_match_allele"
    conda "${projectDir}/envs/tools.yml"
    publishDir "${params.outdir}/allele_assignment", mode: 'copy'

    input:
    path aligned_trimmed
    path metadata
    path reference

    output:
    path "results_bola_typing"

    script:
    """
    best_match_allele.py \\
        --alignment ${aligned_trimmed} \\
        --reference ${reference} \\
        --metadata ${metadata} \\
        --id-col ${params.id_col} \\
        --status-col ${params.status_col} \\
        --positive-label ${params.positive_label} \\
        --negative-label ${params.negative_label} \\
        --min-identity ${params.min_identity} \\
        --min-align-fraction ${params.min_align_fraction} \\
        --outdir results_bola_typing
    """
}
