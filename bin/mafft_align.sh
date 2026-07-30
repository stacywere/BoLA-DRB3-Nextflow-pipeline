#!/usr/bin/env bash
# mafft_align.sh — align with MAFFT, trim gappy columns with trimAl, and
# emit the retained-sequence ID list used by the downstream R scripts.
#
# Usage:
#   mafft_align.sh <primer_removed.fasta> <aligned.fasta> <aligned_trimmed.fasta> <fastalist.txt>

set -euo pipefail

INPUT="${1:?Usage: mafft_align.sh <primer_removed.fasta> <aligned.fasta> <aligned_trimmed.fasta> <fastalist.txt>}"
ALIGNED="${2:?}"
ALIGNED_TRIMMED="${3:?}"
FASTALIST="${4:?}"

for out in "$ALIGNED" "$ALIGNED_TRIMMED" "$FASTALIST"; do
    d="$(dirname "$out")"
    [ -n "$d" ] && mkdir -p "$d"
done

echo "[mafft_align] Checking for N-heavy sequences before alignment..."
python3 - "$INPUT" <<'PYCHECK'
import sys
from Bio import SeqIO
input_fasta = sys.argv[1]
bad = []
for r in SeqIO.parse(input_fasta, "fasta"):
    s = str(r.seq).upper()
    n_frac = s.count("N") / len(s) if len(s) > 0 else 1
    if n_frac > 0.1:
        bad.append((r.id, f"{n_frac:.1%} N"))
if bad:
    print("WARNING — these reads have >10% N and may still cause problems:")
    for b in bad:
        print(" ", b[0], b[1])
else:
    print("All reads look clean (<=10% N). Proceeding.")
PYCHECK

echo "[mafft_align] Running MAFFT ..."
mafft \
    --auto \
    --thread 4 \
    --reorder \
    "$INPUT" > "$ALIGNED"
echo "[mafft_align] MAFFT done: $ALIGNED"

echo "[mafft_align] Running trimAl ..."
# -gt 0.8  -> remove columns where >80% of sequences have a gap
# -st 0.001 -> remove sequences that are mostly gaps
trimal \
    -in  "$ALIGNED" \
    -out "$ALIGNED_TRIMMED" \
    -gt 0.8 \
    -st 0.001
echo "[mafft_align] trimAl done: $ALIGNED_TRIMMED"

# Retained-sequence ID list, used later by 09_breed_statistics.R (and any
# other R script that needs to know which samples survived alignment/trimming).
grep ">" "$ALIGNED_TRIMMED" > "$FASTALIST"
echo "[mafft_align] Wrote retained-sequence ID list: $FASTALIST"

echo "[mafft_align] Verifying trimmed alignment..."
python3 - "$ALIGNED_TRIMMED" <<'PYCHECK'
import sys
from Bio import SeqIO
trimmed = sys.argv[1]
recs = list(SeqIO.parse(trimmed, "fasta"))
width = len(recs[0].seq) if recs else 0
print(f"Trimmed alignment: {len(recs)} sequences, width {width} bp")
if not recs:
    sys.exit("ERROR: trimmed alignment is empty.")
PYCHECK
