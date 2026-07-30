#!/usr/bin/env python3
"""ab1_to_fastq.py — extract reads from AB1 chromatograms.

Read ID = filename stem (e.g. '1', '2', '3'). Writes one FASTQ per read
into --fastq-dir, plus combined FASTQ/FASTA files.

Usage:
    ab1_to_fastq.py --ab1-dir seqs --fastq-out raw_reads.fastq \
        --fasta-out raw_reads.fasta --fastq-dir fastqs
"""

import argparse
import os
import sys
from Bio import SeqIO


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--ab1-dir", default="seqs", help="Directory of .ab1/.abi chromatogram files")
    p.add_argument("--fastq-out", default="raw_reads.fastq", help="Combined FASTQ output")
    p.add_argument("--fasta-out", default="raw_reads.fasta", help="Combined FASTA output")
    p.add_argument("--fastq-dir", default="fastqs", help="Directory for one FASTQ file per read")
    return p.parse_args()


def main():
    args = parse_args()

    if not os.path.isdir(args.ab1_dir):
        sys.exit(f"ERROR: AB1 directory not found: {args.ab1_dir}")

    os.makedirs(args.fastq_dir, exist_ok=True)
    for out_path in (args.fastq_out, args.fasta_out):
        parent = os.path.dirname(out_path)
        if parent:
            os.makedirs(parent, exist_ok=True)

    def sort_key(fname):
        stem = os.path.splitext(fname)[0]
        return int(stem) if stem.isdigit() else 0

    records = []
    skipped = []
    ab1_files = [f for f in sorted(os.listdir(args.ab1_dir), key=sort_key)
                 if f.lower().endswith((".ab1", ".abi"))]

    if not ab1_files:
        sys.exit(f"ERROR: no .ab1/.abi files found in {args.ab1_dir}")

    for fname in ab1_files:
        fpath = os.path.join(args.ab1_dir, fname)
        try:
            rec = SeqIO.read(fpath, "abi")
        except Exception as exc:
            print(f"WARNING: skipping unreadable/corrupted AB1 file "
                  f"'{fname}': {exc}", file=sys.stderr)
            skipped.append(fname)
            continue

        rec.id = os.path.splitext(fname)[0]
        rec.name = rec.id
        rec.description = ""
        records.append(rec)

        out_path = os.path.join(args.fastq_dir, f"{rec.id}.fastq")
        SeqIO.write(rec, out_path, "fastq")

    if not records:
        sys.exit(f"ERROR: no readable AB1 records found in {args.ab1_dir} "
                  f"({len(skipped)} file(s) skipped as unreadable)")

    SeqIO.write(records, args.fastq_out, "fastq")
    SeqIO.write(records, args.fasta_out, "fasta")

    print(f"AB1 files found      : {len(ab1_files)}")
    print(f"Records extracted    : {len(records)}")
    print(f"Skipped (corrupted)  : {len(skipped)}{' -> ' + ', '.join(skipped) if skipped else ''}")
    print(f"Read IDs             : {[r.id for r in records]}")
    print(f"Individual FASTQ dir : {args.fastq_dir}")
    print(f"Combined FASTQ       : {args.fastq_out}")
    print(f"Combined FASTA       : {args.fasta_out}")


if __name__ == "__main__":
    main()
