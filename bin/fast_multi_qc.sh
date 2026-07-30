#!/usr/bin/env bash
# fast_multi_qc.sh — run FastQC on all FASTQ reads, then summarize with MultiQC.
#
# Usage:
#   fast_multi_qc.sh <fastq_dir> <fastqc_out_dir> <multiqc_out_dir> [report_name]

set -euo pipefail

FASTQ_DIR="${1:?Usage: fast_multi_qc.sh <fastq_dir> <fastqc_out_dir> <multiqc_out_dir> [report_name]}"
FASTQC_OUT="${2:?}"
MULTIQC_OUT="${3:?}"
REPORT_NAME="${4:-bola_drb3_multiqc_report}"

if [ ! -d "$FASTQ_DIR" ] || [ -z "$(ls -A "$FASTQ_DIR"/*.fastq 2>/dev/null)" ]; then
    echo "ERROR: no .fastq files found in $FASTQ_DIR" >&2
    exit 1
fi

mkdir -p "$FASTQC_OUT" "$MULTIQC_OUT"

n_reads=$(ls "$FASTQ_DIR"/*.fastq | wc -l)
echo "[fast_multi_qc] Running FastQC on $n_reads read(s) from $FASTQ_DIR ..."

fastqc "$FASTQ_DIR"/*.fastq \
    --outdir "$FASTQC_OUT" \
    --threads 4 \
    --quiet

echo "[fast_multi_qc] FastQC done -> $FASTQC_OUT"
echo "[fast_multi_qc] Running MultiQC ..."

multiqc "$FASTQC_OUT" \
    --outdir "$MULTIQC_OUT" \
    --filename "$REPORT_NAME" \
    --quiet

echo "[fast_multi_qc] MultiQC report -> $MULTIQC_OUT/${REPORT_NAME}.html"
