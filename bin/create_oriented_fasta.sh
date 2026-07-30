#!/usr/bin/env bash
# create_oriented_fasta.sh — concatenate all orientation-corrected FASTAs
# into a single multi-FASTA file.
#
# Usage:
#   create_oriented_fasta.sh <oriented_fastas_dir> <output.fasta>

set -euo pipefail

ORIENTED_DIR="${1:?Usage: create_oriented_fasta.sh <oriented_fastas_dir> <output.fasta>}"
OUTPUT="${2:?}"

if [ ! -d "$ORIENTED_DIR" ] || [ -z "$(ls -A "$ORIENTED_DIR"/*.fasta 2>/dev/null)" ]; then
    echo "ERROR: no .fasta files found in $ORIENTED_DIR" >&2
    exit 1
fi

out_dir="$(dirname "$OUTPUT")"
[ -n "$out_dir" ] && mkdir -p "$out_dir"

cat "$ORIENTED_DIR"/*.fasta > "$OUTPUT"

n_files=$(ls "$ORIENTED_DIR"/*.fasta | wc -l)
n_seqs=$(grep -c "^>" "$OUTPUT" || true)

echo "[create_oriented_fasta] Combined $n_files file(s) into $OUTPUT ($n_seqs sequences)"
