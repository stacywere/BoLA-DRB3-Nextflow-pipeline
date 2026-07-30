#!/usr/bin/env python3
"""clean_ref.py — strip IPD-MHC-style pipe-delimited headers down to the
allele name field (2nd '|'-separated field), leaving other headers as-is.

Usage:
    clean_ref.py --input alleles.txt --output alleles_ref_clean.fasta
"""

import argparse
import os


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input", default="alleles.txt")
    p.add_argument("--output", default="alleles_ref_clean.fasta")
    return p.parse_args()


def main():
    args = parse_args()

    if not os.path.isfile(args.input):
        raise SystemExit(f"ERROR: input reference file not found: {args.input}")

    out_dir = os.path.dirname(args.output)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)

    n_headers = n_renamed = 0
    with open(args.input) as infile, open(args.output, "w") as outfile:
        for line in infile:
            if line.startswith(">"):
                n_headers += 1
                header = line.strip()[1:]
                fields = header.split("|")
                if len(fields) >= 2:
                    outfile.write(f">{fields[1]}\n")
                    n_renamed += 1
                else:
                    outfile.write(line)
            else:
                outfile.write(line)

    print(f"Headers processed : {n_headers}")
    print(f"Headers renamed   : {n_renamed}")
    print(f"Cleaned reference : {args.output}")


if __name__ == "__main__":
    main()
