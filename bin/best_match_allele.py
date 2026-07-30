#!/usr/bin/env python3
"""
04_bola_drb3_best_match_assignment.py
======================================
Ungaps your aligned sequences, BLASTs each against a reference database of
named BoLA-DRB3 alleles, and reports the best-matching reference allele for
each sample's consensus sequence. Also tabulates best-match frequencies and
compares MAP-positive vs MAP-negative.

IMPORTANT INTERPRETATION NOTE
------------------------------
This script performs BLAST-based best-reference matching of a (likely
diploid) consensus sequence. It does NOT perform true allele calling.

A diploid animal can carry two BoLA-DRB3 alleles (e.g. DRB3*001:01 and
DRB3*012:01). A Sanger consensus built from both haplotypes will contain
IUPAC ambiguity codes at heterozygous sites, and BLAST will report the
single reference sequence the consensus is most similar to overall. That
is NOT the same as saying the animal is homozygous for that allele, and it
is not the same as resolving both alleles present.

Correct framing for your thesis/methods section:
    "BLAST-based best-reference matching of BoLA-DRB3 exon 2 consensus
    sequences against the IPD-MHC BoLA-DRB3 reference panel."

Framing to avoid:
    "BoLA-DRB3 allele assignment" / "allele frequencies" as if these were
    resolved, phased alleles.

True allele/haplotype resolution requires phasing heterozygous sites
(e.g. with PHASE or a comparable haplotype-reconstruction tool) before
BLAST, or generating candidate haplotypes from IUPAC ambiguity codes and
BLASTing each candidate separately. This script does not do that; treat
its output as exploratory best-match characterization, and discuss
haplotype resolution as a limitation / future improvement.

REQUIREMENTS
------------
1. NCBI BLAST+ installed (`makeblastdb`, `blastn` on PATH).
   Install with:  sudo apt-get install -y ncbi-blast+
2. A reference FASTA of named BoLA-DRB3 alleles, e.g. exon 2 sequences
   pulled from the IPD-MHC database (https://www.ebi.ac.uk/ipd/mhc/group/BoLA/)
   or ImMunoGeneT / published allele panels. Each record's header/ID must be
   the allele name, e.g.:
       >BoLA-DRB3*01:01
       ATGGCTGCAG...
       >BoLA-DRB3*02:01
       ...
   Document in your methods: IPD-MHC release/version, number of reference
   alleles used, and the region covered (e.g. "exon 2 only").

USAGE
-----
python 04_bola_drb3_best_match_assignment.py \
    --alignment aligned_sequences.fasta \
    --reference bola_drb3_reference_alleles.fasta \
    --metadata metadata.csv \
    --id-col sample_id \
    --status-col status \
    --positive-label positive --negative-label negative \
    --min-identity 90 \
    --outdir results_bola_typing

OUTPUT (written to --outdir)
-----------------------------
- query_sequences_ungapped.fasta     : your sequences with alignment gaps removed
- blast_raw_hits.tsv                 : all BLAST hits (outfmt 6) above --min-identity
- best_match_reference_assignment.csv: sample_id, best_matching_reference,
                                        pct_identity, alignment_length,
                                        align_fraction, evalue, bitscore,
                                        n_best_hits, ambiguous_assignment,
                                        second_best_reference,
                                        identity_difference_to_second_best,
                                        assignment_confidence
- best_match_frequencies.csv         : best_matching_reference, n_positive,
                                        n_negative, freq_positive,
                                        freq_negative, odds_ratio,
                                        p_value_fisher, p_value_adj_BH
- unassigned_samples.txt             : samples with no BLAST hit above threshold
                                        (report/discuss these as novel or
                                        divergent sequences)
"""

import argparse
import os
import subprocess
import shutil
import sys
import pandas as pd
import numpy as np
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bola_utils import load_alignment, load_metadata, merge_with_metadata


BLAST_COLUMNS = [
    "qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
    "qstart", "qend", "sstart", "send", "evalue", "bitscore",
]


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--alignment", required=True, help="Your MAFFT-aligned query FASTA")
    p.add_argument("--reference", required=True,
                    help="FASTA of named reference BoLA-DRB3 alleles")
    p.add_argument("--metadata", required=True)
    p.add_argument("--id-col", default="sample_id")
    p.add_argument("--status-col", default="status")
    p.add_argument("--positive-label", default="positive")
    p.add_argument("--negative-label", default="negative")
    p.add_argument("--min-identity", type=float, default=90.0,
                    help="Minimum %% identity for a BLAST hit to be accepted "
                         "as a best-match reference call")
    p.add_argument("--min-align-fraction", type=float, default=0.7,
                    help="Minimum fraction of query length that must be "
                         "covered by the alignment for a hit to count. "
                         "NOTE: a trimmed/gappy query alignment against a "
                         "reference of different length can fail a high "
                         "threshold here even when identity is excellent. "
                         "If most samples end up unassigned, check this "
                         "before lowering --min-identity.")
    p.add_argument("--outdir", default="results_bola_typing")
    return p.parse_args()


def check_blast_installed():
    for tool in ("makeblastdb", "blastn"):
        if shutil.which(tool) is None:
            sys.exit(
                f"ERROR: '{tool}' not found on PATH.\n"
                "Install NCBI BLAST+ first, e.g.:\n"
                "    sudo apt-get update && sudo apt-get install -y ncbi-blast+\n"
            )


def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    check_blast_installed()

    aln = load_alignment(args.alignment)
    meta = load_metadata(args.metadata, id_col=args.id_col)

    if args.status_col not in meta.columns:
        sys.exit(f"ERROR: status column '{args.status_col}' not in metadata: {list(meta.columns)}")

    # 1. Export ungapped query sequences
    query_fasta = os.path.join(args.outdir, "query_sequences_ungapped.fasta")
    query_lengths = {}
    with open(query_fasta, "w") as f:
        for rec in aln:
            seq_ungapped = str(rec.seq).upper().replace("-", "")
            query_lengths[rec.id] = len(seq_ungapped)
            f.write(f">{rec.id}\n{seq_ungapped}\n")

    # 2. Build BLAST db from reference alleles
    db_dir = os.path.join(args.outdir, "blastdb")
    os.makedirs(db_dir, exist_ok=True)
    db_path = os.path.join(db_dir, "bola_drb3_ref")
    subprocess.run(
        ["makeblastdb", "-in", args.reference, "-dbtype", "nucl", "-out", db_path],
        check=True, capture_output=True, text=True,
    )

    # 3. Run blastn
    raw_out = os.path.join(args.outdir, "blast_raw_hits.tsv")
    result = subprocess.run(
        [
            "blastn", "-query", query_fasta, "-db", db_path,
            "-outfmt", "6 " + " ".join(BLAST_COLUMNS),
            "-perc_identity", str(args.min_identity),
            "-max_target_seqs", "5",
        ],
        capture_output=True, text=True,
    )
    if result.returncode != 0:
        sys.exit(f"ERROR running blastn:\n{result.stderr}")

    with open(raw_out, "w") as f:
        f.write("\t".join(BLAST_COLUMNS) + "\n")
        f.write(result.stdout)

    if not result.stdout.strip():
        print("WARNING: BLAST returned zero hits above the identity threshold. "
              "Check that --reference is the right database and --min-identity "
              "isn't too strict.", file=sys.stderr)
        hits_df = pd.DataFrame(columns=BLAST_COLUMNS)
    else:
        hits_df = pd.read_csv(
    raw_out,
    sep="\t",
    dtype={"qseqid": str, "sseqid": str}
)

    # 4. Keep best hit per query, applying coverage filter.
    #    Rank by identity first (biologically the primary criterion for
    #    "closest matching allele"), then coverage, then bitscore as a
    #    tiebreaker -- rather than bitscore alone, which can favor a longer
    #    but slightly less identical hit over a shorter, more identical one.
    assignments = []
    unassigned = []
    ambiguous_ids = []
    for sample_id in query_lengths:
        sub = hits_df[hits_df["qseqid"] == sample_id].copy()
        if len(sub):
            sub["align_fraction"] = sub["length"] / query_lengths[sample_id]
            sub = sub[sub["align_fraction"] >= args.min_align_fraction]
        if len(sub) == 0:
            unassigned.append(sample_id)
            continue

        sub = sub.sort_values(
            ["pident", "align_fraction", "bitscore"], ascending=False
        ).reset_index(drop=True)
        best = sub.iloc[0]

        # Flag ties: multiple hits tied on the top identity value.
        best_hits = sub[sub["pident"] == best["pident"]]
        n_best_hits = len(best_hits)
        is_ambiguous = n_best_hits > 1
        if is_ambiguous:
            ambiguous_ids.append(sample_id)
            print(f"WARNING: Ambiguous best-match for sample '{sample_id}': "
                  f"{n_best_hits} reference alleles tied at {best['pident']:.2f}% identity "
                  f"({', '.join(best_hits['sseqid'].tolist())}).", file=sys.stderr)

        # Report the runner-up hit (different sseqid from the best one, if any)
        # so a small identity gap between #1 and #2 is visible and not hidden.
        others = sub[sub["sseqid"] != best["sseqid"]]
        if len(others):
            second = others.iloc[0]
            second_best_reference = second["sseqid"]
            identity_diff = round(best["pident"] - second["pident"], 3)
        else:
            second_best_reference = np.nan
            identity_diff = np.nan

        if is_ambiguous:
            confidence = "low (tied best hits)"
        elif pd.isna(identity_diff):
            confidence = "unknown (no second hit to compare)"
        elif identity_diff < 0.5:
            confidence = "low (<0.5% from next-best reference)"
        elif identity_diff < 1.0:
            confidence = "moderate (<1% from next-best reference)"
        else:
            confidence = "high (>=1% from next-best reference)"

        assignments.append({
            "sample_id": sample_id,
            "best_matching_reference": best["sseqid"],
            "pct_identity": best["pident"],
            "alignment_length": best["length"],
            "align_fraction": round(best["align_fraction"], 3),
            "evalue": best["evalue"],
            "bitscore": best["bitscore"],
            "n_best_hits": n_best_hits,
            "ambiguous_assignment": is_ambiguous,
            "second_best_reference": second_best_reference,
            "identity_difference_to_second_best": identity_diff,
            "assignment_confidence": confidence,
        })

    assign_cols = ["best_matching_reference", "pct_identity", "alignment_length",
                    "align_fraction", "evalue", "bitscore", "n_best_hits",
                    "ambiguous_assignment", "second_best_reference",
                    "identity_difference_to_second_best", "assignment_confidence"]
    assign_df = pd.DataFrame(assignments).set_index("sample_id") if assignments else \
        pd.DataFrame(columns=assign_cols).rename_axis("sample_id")
    assign_df.to_csv(os.path.join(args.outdir, "best_match_reference_assignment.csv"))

    # Diagnostic: report counts at this stage BEFORE the metadata merge, so
    # any drop in sample numbers is clearly traceable to BLAST filtering
    # (identity / coverage thresholds) rather than mistaken for an ID
    # mismatch between the FASTA and the metadata file.
    print(f"BLAST assignments: {len(assign_df)}")
    print(f"Metadata samples: {len(meta)}")
    print(f"Unassigned: {len(unassigned)}")

    with open(os.path.join(args.outdir, "unassigned_samples.txt"), "w") as f:
        f.write(f"{len(unassigned)} sample(s) had no BLAST hit meeting "
                f"min-identity={args.min_identity}% and min-align-fraction="
                f"{args.min_align_fraction}. These may represent novel or "
                f"highly divergent BoLA-DRB3 variants worth Sanger-confirming "
                f"and/or submitting as new alleles.\n\n")
        f.write("\n".join(unassigned))

    # 5. Merge with metadata and compare positive vs negative
    merged = merge_with_metadata(assign_df, meta, required_cols=[args.status_col])
    status = merged[args.status_col].str.lower()
    pos_mask = status == args.positive_label.lower()
    neg_mask = status == args.negative_label.lower()
    merged = merged[pos_mask | neg_mask].copy()
    merged["status_bin"] = np.where(
        status[pos_mask | neg_mask] == args.positive_label.lower(), "positive", "negative"
    )

    n_pos_total = (merged["status_bin"] == "positive").sum()
    n_neg_total = (merged["status_bin"] == "negative").sum()

    ct = pd.crosstab(merged["best_matching_reference"], merged["status_bin"])
    rows = []
    for ref_allele in ct.index:
        a = ct.loc[ref_allele, "positive"] if "positive" in ct.columns else 0
        b = ct.loc[ref_allele, "negative"] if "negative" in ct.columns else 0
        c, d = n_pos_total - a, n_neg_total - b
        odds_ratio, p_val = fisher_exact([[a, b], [c, d]])
        rows.append({
            "best_matching_reference": ref_allele, "n_positive": a, "n_negative": b,
            "freq_positive": a / n_pos_total if n_pos_total else np.nan,
            "freq_negative": b / n_neg_total if n_neg_total else np.nan,
            "odds_ratio": odds_ratio, "p_value_fisher": p_val,
        })
  
    freq_df = pd.DataFrame(rows)

    if not freq_df.empty:
        freq_df = freq_df.sort_values("n_positive", ascending=False)

        _, p_adj, _, _ = multipletests(
            freq_df["p_value_fisher"],
            method="fdr_bh"
        )

        freq_df["p_value_adj_BH"] = p_adj

    else:
        freq_df = pd.DataFrame(columns=[
            "best_matching_reference",
            "n_positive",
            "n_negative",
            "freq_positive",
            "freq_negative",
            "odds_ratio",
            "p_value_fisher",
            "p_value_adj_BH",
        ])

    freq_df.to_csv(
        os.path.join(args.outdir, "best_match_frequencies.csv"),
        index=False
    )

    print(f"Total query sequences: {len(query_lengths)}")
    print(f"Best-match reference found: {len(assign_df)}")
    print(f"  of which ambiguous (tied top hits): {len(ambiguous_ids)}")
    print(f"Unassigned (novel/divergent candidates): {len(unassigned)}")
    print(f"\nDone. Results written to: {args.outdir}/")
    print(" - best_match_reference_assignment.csv")
    print(" - best_match_frequencies.csv")
    print(" - unassigned_samples.txt")
    print(
        "\nReminder: report results as BLAST-based best-reference matching "
        "of consensus sequences, not as resolved diploid allele calls unless "
        "haplotypes have been phased."
    )


if __name__ == "__main__":
    main()