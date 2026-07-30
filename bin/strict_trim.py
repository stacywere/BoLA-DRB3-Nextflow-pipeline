#!/usr/bin/env python3
"""
strict_trim.py

Remove individual low-quality bases from FASTQ reads, then trim ends
and save cleaned FASTA files.

Usage:
    strict_trim.py --input-dir fastqs --output-dir trimmed_fastas \\
        --phred-thresh 20 --min-len 150
"""

import argparse
import os
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input-dir", default="fastqs")
    p.add_argument("--output-dir", default="trimmed_fastas")
    p.add_argument("--phred-thresh", type=int, default=20)
    p.add_argument("--min-len", type=int, default=150)
    return p.parse_args()


def remove_low_quality_bases(record, threshold):
    """Remove bases with PHRED score below threshold."""
    seq = str(record.seq)
    quals = record.letter_annotations["phred_quality"]

    new_seq, new_quals, removed = [], [], 0
    for base, q in zip(seq, quals):
        if q >= threshold:
            new_seq.append(base)
            new_quals.append(q)
        else:
            removed += 1

    new_record = SeqRecord(Seq("".join(new_seq)), id=record.id, description=record.description)
    new_record.letter_annotations["phred_quality"] = new_quals
    return new_record, removed


def trim_low_quality_ends(record, threshold):
    """Remove remaining low-quality bases from both ends."""
    quals = record.letter_annotations["phred_quality"]
    start, end = 0, len(quals)
    while start < end and quals[start] < threshold:
        start += 1
    while end > start and quals[end - 1] < threshold:
        end -= 1
    return record[start:end]


def main():
    args = parse_args()
    os.makedirs(args.output_dir, exist_ok=True)

    fastq_files = sorted(f for f in os.listdir(args.input_dir) if f.endswith(".fastq"))
    if not fastq_files:
        raise SystemExit(f"ERROR: no .fastq files found in {args.input_dir}")

    total_reads = kept_reads = dropped_reads = bases_removed = 0

    for fname in fastq_files:
        infile = os.path.join(args.input_dir, fname)
        outfile = os.path.join(args.output_dir, fname.replace(".fastq", ".fasta"))

        cleaned = []
        for rec in SeqIO.parse(infile, "fastq"):
            total_reads += 1
            rec, removed = remove_low_quality_bases(rec, args.phred_thresh)
            bases_removed += removed
            rec = trim_low_quality_ends(rec, args.phred_thresh)

            if len(rec) >= args.min_len:
                cleaned.append(rec)
                kept_reads += 1
            else:
                dropped_reads += 1

        SeqIO.write(cleaned, outfile, "fasta")

    print("\n============= QUALITY FILTER REPORT =============")
    print(f"Reads processed:           {total_reads}")
    print(f"Reads retained:            {kept_reads}")
    print(f"Reads discarded (<{args.min_len}bp): {dropped_reads}")
    print(f"Low-quality bases removed: {bases_removed}")
    print(f"\nOutput: {args.output_dir}")


if __name__ == "__main__":
    main()
