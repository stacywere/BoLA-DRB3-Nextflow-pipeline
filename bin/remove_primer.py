#!/usr/bin/env python3
"""remove_primer.py — trim forward/reverse primers (and their reverse
complements) from near the ends of each sequence.

Usage:
    remove_primer.py --input all_oriented.fasta --output primer_removed.fasta \\
        --forward-primer ATCCTCTCTCTGCAGCACATTTCC \\
        --reverse-primer TCGCCGCTGCACAGTGAAACTCTC
"""

import argparse
import os
from Bio import SeqIO
from Bio.Seq import Seq

DEFAULT_FORWARD = "ATCCTCTCTCTGCAGCACATTTCC"
DEFAULT_REVERSE = "TCGCCGCTGCACAGTGAAACTCTC"


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input", default="all_oriented.fasta")
    p.add_argument("--output", default="primer_removed.fasta")
    p.add_argument("--forward-primer", default=DEFAULT_FORWARD)
    p.add_argument("--reverse-primer", default=DEFAULT_REVERSE)
    return p.parse_args()


def build_primer_variants(forward_primer, reverse_primer):
    return {
        "forward": forward_primer,
        "forward_rc": str(Seq(forward_primer).reverse_complement()),
        "reverse": reverse_primer,
        "reverse_rc": str(Seq(reverse_primer).reverse_complement()),
    }


def remove_primer(seq, primers):
    seq = str(seq).upper()
    removed = []
    for name, primer in primers.items():
        if primer in seq:
            pos = seq.find(primer)
            if pos < 30:
                seq = seq[pos + len(primer):]
                removed.append(name)
            elif pos > len(seq) - 50:
                seq = seq[:pos]
                removed.append(name)
    return seq, removed


def main():
    args = parse_args()

    if not os.path.isfile(args.input):
        raise SystemExit(f"ERROR: input FASTA not found: {args.input}")

    out_dir = os.path.dirname(args.output)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)

    primers = build_primer_variants(args.forward_primer, args.reverse_primer)

    kept = []
    count = 0
    for record in SeqIO.parse(args.input, "fasta"):
        cleaned, removed = remove_primer(record.seq, primers)
        if removed:
            count += 1
            print(f"{record.id} removed: {removed}")
        record.seq = Seq(cleaned)
        kept.append(record)

    SeqIO.write(kept, args.output, "fasta")

    print("\n======================")
    print(f"Sequences processed: {len(kept)}")
    print(f"Sequences with primers removed: {count}")
    print(f"Output: {args.output}")


if __name__ == "__main__":
    main()
