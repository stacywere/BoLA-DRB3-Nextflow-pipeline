// modules/preprocessing.nf
// AB1 -> FASTQ -> QC -> quality trim -> orientation fix -> primer removal.
// Each process wraps exactly one existing script from bin/ (see README).

process AB1_TO_FASTQ {
    tag "ab1_to_fastq"
    conda "${projectDir}/envs/tools.yml"
    publishDir "${params.outdir}/preprocessing/ab1_to_fastq", mode: 'copy'

    input:
    path ab1_dir

    output:
    path "fastqs",           emit: fastq_dir
    path "raw_reads.fastq",  emit: combined_fastq
    path "raw_reads.fasta",  emit: combined_fasta

    script:
    """
    ab1_to_fastq.py \\
        --ab1-dir ${ab1_dir} \\
        --fastq-out raw_reads.fastq \\
        --fasta-out raw_reads.fasta \\
        --fastq-dir fastqs
    """
}

process FASTQC_MULTIQC {
    tag "fastqc_multiqc"
    conda "${projectDir}/envs/tools.yml"
    publishDir "${params.outdir}/preprocessing/qc", mode: 'copy'

    input:
    path fastq_dir

    output:
    path "fastqc_out"
    path "multiqc_out"

    script:
    """
    fast_multi_qc.sh ${fastq_dir} fastqc_out multiqc_out bola_drb3_multiqc_report
    """
}

process QUALITY_TRIM {
    tag "quality_trim"
    conda "${projectDir}/envs/tools.yml"
    publishDir "${params.outdir}/preprocessing/trimmed", mode: 'copy'

    input:
    path fastq_dir

    output:
    path "trimmed_fastas", emit: trimmed_dir

    script:
    """
    strict_trim.py \\
        --input-dir ${fastq_dir} \\
        --output-dir trimmed_fastas \\
        --phred-thresh ${params.phred_thresh} \\
        --min-len ${params.min_len}
    """
}

process CLEAN_REFERENCE {
    tag "clean_reference"
    conda "${projectDir}/envs/tools.yml"
    publishDir "${params.outdir}/preprocessing/reference", mode: 'copy'

    input:
    path raw_reference

    output:
    path "alleles_ref_clean.fasta", emit: clean_ref

    script:
    """
    clean_ref.py --input ${raw_reference} --output alleles_ref_clean.fasta
    """
}

process MAKE_BLAST_DB {
    tag "make_blast_db"
    conda "${projectDir}/envs/tools.yml"
    publishDir "${params.outdir}/preprocessing/blastdb", mode: 'copy'

    input:
    path clean_ref

    output:
    path "bola_allele_db*", emit: db_files
    val  "bola_allele_db",  emit: db_prefix

    script:
    """
    makeblastdb.sh ${clean_ref} bola_allele_db
    """
}

process ORIENTATION_CHECK {
    tag "orientation_check"
    conda "${projectDir}/envs/tools.yml"
    publishDir "${params.outdir}/preprocessing/orientation", mode: 'copy'

    input:
    path trimmed_dir
    path db_files
    val  db_prefix

    output:
    path "orientation_out",                              emit: orientation_dir
    path "orientation_out/orientation_results.tsv",       emit: results_tsv

    script:
    """
    orientation_check.sh ${trimmed_dir} ${db_prefix} orientation_out
    """
}

process FIX_ORIENTATION {
    tag "fix_orientation"
    conda "${projectDir}/envs/tools.yml"
    publishDir "${params.outdir}/preprocessing/oriented", mode: 'copy'

    input:
    path trimmed_dir
    path results_tsv

    output:
    path "trimmed_fastas_oriented", emit: oriented_dir

    script:
    """
    fix_orientation.sh ${trimmed_dir} ${results_tsv} trimmed_fastas_oriented
    """
}

process CONCAT_ORIENTED {
    tag "concat_oriented"
    conda "${projectDir}/envs/tools.yml"
    publishDir "${params.outdir}/preprocessing/concat", mode: 'copy'

    input:
    path oriented_dir

    output:
    path "all_oriented.fasta", emit: all_oriented

    script:
    """
    create_oriented_fasta.sh ${oriented_dir} all_oriented.fasta
    """
}

process REMOVE_PRIMERS {
    tag "remove_primers"
    conda "${projectDir}/envs/tools.yml"
    publishDir "${params.outdir}/preprocessing/primer_removed", mode: 'copy'

    input:
    path all_oriented

    output:
    path "primer_removed.fasta", emit: primer_removed

    script:
    """
    remove_primer.py \\
        --input ${all_oriented} \\
        --output primer_removed.fasta \\
        --forward-primer ${params.forward_primer} \\
        --reverse-primer ${params.reverse_primer}
    """
}
