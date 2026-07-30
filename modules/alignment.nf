// modules/alignment.nf
// MAFFT alignment + trimAl trimming + retained-ID list for downstream R scripts.

process MAFFT_ALIGN {
    tag "mafft_align"
    conda "${projectDir}/envs/tools.yml"
    publishDir "${params.outdir}/alignment", mode: 'copy'

    input:
    path primer_removed

    output:
    path "aligned_drb3.fasta",         emit: aligned
    path "aligned_drb3_trimmed.fasta", emit: aligned_trimmed
    path "fastalist.txt",              emit: fastalist

    script:
    """
    mafft_align.sh ${primer_removed} aligned_drb3.fasta aligned_drb3_trimmed.fasta fastalist.txt
    """
}
