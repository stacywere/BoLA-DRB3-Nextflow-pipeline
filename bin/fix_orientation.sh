#!/usr/bin/env bash
# fix_orientation.sh — reverse-complement any trimmed FASTA that BLASTed to
# the minus strand, based on orientation_check.sh's results table.
#
# Usage:
#   fix_orientation.sh <trimmed_fastas_dir> <orientation_results.tsv> <outdir>

set -uo pipefail

INPUT="${1:?Usage: fix_orientation.sh <trimmed_fastas_dir> <orientation_results.tsv> <outdir>}"
RESULTS_TSV="${2:?}"
OUTPUT="${3:?}"

if ! command -v seqkit >/dev/null 2>&1; then
    echo "ERROR: 'seqkit' not found on PATH." >&2
    exit 1
fi
if [ ! -f "$RESULTS_TSV" ]; then
    echo "ERROR: orientation results file not found: $RESULTS_TSV" >&2
    exit 1
fi

mkdir -p "$OUTPUT"

n_plus=0
n_minus=0
n_skipped=0

echo "[fix_orientation] Applying orientation from $RESULTS_TSV ..."

# Skip header line. -t dna makes seqkit's molecule type explicit, which
# silences its "-t (--seq-type) is recommended" warning without changing
# the reverse-complement behavior.
tail -n +2 "$RESULTS_TSV" | while IFS=$'\t' read -r sample allele strand identity length qstart qend sstart send; do

    input_file="$INPUT/$sample"
    output_file="$OUTPUT/$sample"

    if [ ! -s "$input_file" ]; then
        echo "WARNING: skipping '$sample' — input FASTA not found or empty: $input_file" >&2
        echo "skip" >> "$OUTPUT/.fix_orientation_counts"
        continue
    fi

    if [ "$strand" = "plus" ]; then
        cp "$input_file" "$output_file"
        echo "plus" >> "$OUTPUT/.fix_orientation_counts"
    elif [ "$strand" = "minus" ]; then
        seqkit seq -r -p -t dna "$input_file" > "$output_file" 2>/dev/null
        echo "minus" >> "$OUTPUT/.fix_orientation_counts"
    else
        echo "WARNING: unrecognized strand '$strand' for sample '$sample' — skipping." >&2
        echo "skip" >> "$OUTPUT/.fix_orientation_counts"
    fi
done

if [ -f "$OUTPUT/.fix_orientation_counts" ]; then
    n_plus=$(grep -c "^plus$" "$OUTPUT/.fix_orientation_counts" || true)
    n_minus=$(grep -c "^minus$" "$OUTPUT/.fix_orientation_counts" || true)
    n_skipped=$(grep -c "^skip$" "$OUTPUT/.fix_orientation_counts" || true)
    rm -f "$OUTPUT/.fix_orientation_counts"
fi

echo "[fix_orientation] Done."
echo "  Already plus strand (copied)   : $n_plus"
echo "  Minus strand (reverse-complemented): $n_minus"
echo "  Skipped                        : $n_skipped"
echo "  Output                         : $OUTPUT"
