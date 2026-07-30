#!/usr/bin/env bash
# makeblastdb.sh — build a nucleotide BLAST database from the cleaned
# reference allele FASTA, with clearer error reporting than raw makeblastdb.
#
# Usage:
#   makeblastdb.sh <reference.fasta> <db_out_prefix>

set -uo pipefail   # not -e: we handle the makeblastdb exit code ourselves

REFERENCE="${1:?Usage: makeblastdb.sh <reference.fasta> <db_out_prefix>}"
DB_OUT="${2:?}"

if ! command -v makeblastdb >/dev/null 2>&1; then
    echo "ERROR: 'makeblastdb' not found on PATH. Install NCBI BLAST+ (e.g. 'sudo apt-get install -y ncbi-blast+')." >&2
    exit 1
fi

if [ ! -s "$REFERENCE" ]; then
    echo "ERROR: reference FASTA is missing or empty: $REFERENCE" >&2
    exit 1
fi

db_dir="$(dirname "$DB_OUT")"
[ -n "$db_dir" ] && mkdir -p "$db_dir"

n_seqs=$(grep -c "^>" "$REFERENCE" || true)
echo "[makeblastdb] Building BLAST db from $n_seqs reference sequence(s) in $REFERENCE ..."

log_output=$(makeblastdb -in "$REFERENCE" -dbtype nucl -out "$DB_OUT" 2>&1)
status=$?

if [ $status -ne 0 ]; then
    echo "ERROR: makeblastdb failed while building '$DB_OUT' from '$REFERENCE'." >&2
    echo "---- makeblastdb output ----" >&2
    echo "$log_output" >&2
    echo "-----------------------------" >&2
    exit $status
fi

if [ ! -f "${DB_OUT}.nsq" ] && [ ! -f "${DB_OUT}.00.nsq" ]; then
    echo "ERROR: makeblastdb reported success but no .nsq index file was found at '${DB_OUT}'." >&2
    echo "This usually means the input FASTA had no valid nucleotide sequences." >&2
    exit 1
fi

echo "[makeblastdb] Done. BLAST database ready: $DB_OUT (${n_seqs} sequences indexed)"
