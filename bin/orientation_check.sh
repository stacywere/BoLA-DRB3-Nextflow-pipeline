#!/usr/bin/env bash
# orientation_check.sh — BLAST each trimmed FASTA against the reference
# allele database to determine its strand orientation.
#
# Usage:
#   orientation_check.sh <trimmed_fastas_dir> <blast_db_prefix> <outdir>
#
# Writes to <outdir>:
#   orientation_results.tsv   sample, sseqid, sstrand, pident, length, qstart, qend, sstart, send
#   no_blast_match.txt        samples with no BLAST hit
#   empty_sequences.txt       samples whose FASTA had no sequence at all

set -uo pipefail

TRIMMED_DIR="${1:?Usage: orientation_check.sh <trimmed_fastas_dir> <blast_db_prefix> <outdir>}"
DB_PREFIX="${2:?}"
OUTDIR="${3:?}"

if ! command -v blastn >/dev/null 2>&1; then
    echo "ERROR: 'blastn' not found on PATH. Install NCBI BLAST+ (e.g. 'sudo apt-get install -y ncbi-blast+')." >&2
    exit 1
fi

if [ ! -d "$TRIMMED_DIR" ]; then
    echo "ERROR: trimmed FASTA directory not found: $TRIMMED_DIR" >&2
    exit 1
fi

mkdir -p "$OUTDIR"
results="$OUTDIR/orientation_results.tsv"
nomatch="$OUTDIR/no_blast_match.txt"
empty="$OUTDIR/empty_sequences.txt"

: > "$results"
: > "$nomatch"
: > "$empty"
echo -e "sample\tsseqid\tsstrand\tpident\tlength\tqstart\tqend\tsstart\tsend" >> "$results"

# Known benign blastn warning we deliberately trigger by using
# -max_target_seqs 1 (we only want the single top hit per sample).
# Filtered out of stderr so it doesn't drown out real problems; any other
# stderr content is still surfaced with the sample name attached.
BENIGN_WARNING="Examining 5 or more matches is recommended"

n_total=0
n_matched=0
n_nomatch=0
n_empty=0

echo "[orientation_check] Scanning $TRIMMED_DIR ..."

for f in "$TRIMMED_DIR"/*.fasta; do
    [ -e "$f" ] || { echo "ERROR: no .fasta files found in $TRIMMED_DIR" >&2; exit 1; }

    sample=$(basename "$f")
    n_total=$((n_total + 1))

    seq=$(grep -v "^>" "$f" | tr -d '\n\r')
    if [ -z "$seq" ]; then
        echo "$sample" >> "$empty"
        n_empty=$((n_empty + 1))
        continue
    fi

    blast_stderr_file=$(mktemp)
    blast_output=$(blastn \
        -query "$f" \
        -db "$DB_PREFIX" \
        -outfmt "6 sseqid sstrand pident length qstart qend sstart send" \
        -max_target_seqs 1 \
        -max_hsps 1 \
        2>"$blast_stderr_file")
    blast_status=$?

    real_errors=$(grep -v "$BENIGN_WARNING" "$blast_stderr_file" | sed '/^\s*$/d')
    rm -f "$blast_stderr_file"

    if [ $blast_status -ne 0 ]; then
        echo "ERROR: blastn failed for sample '$sample' (exit $blast_status):" >&2
        [ -n "$real_errors" ] && echo "$real_errors" >&2
        continue
    fi
    if [ -n "$real_errors" ]; then
        echo "WARNING: blastn reported unexpected output for sample '$sample':" >&2
        echo "$real_errors" >&2
    fi

    if [ -z "$blast_output" ]; then
        echo "$sample" >> "$nomatch"
        n_nomatch=$((n_nomatch + 1))
        continue
    fi

    echo -e "$sample\t$blast_output" >> "$results"
    n_matched=$((n_matched + 1))
done

echo "[orientation_check] Done."
echo "  Samples processed : $n_total"
echo "  Matched           : $n_matched"
echo "  No BLAST match    : $n_nomatch"
echo "  Empty sequences   : $n_empty"
echo "  Results           : $results"
