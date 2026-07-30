"""
bola_utils.py
=============
helper functions used by bola_drb3_allele_assignment.py



Expected inputs
---------------
1. Alignment FASTA (aligned, same length for every sequence), e.g.:
       >Sample01
       ATG-CTGATCG...
       >Sample02
       ATGGCTGATCG...

2. Metadata CSV/TSV with at minimum a sample ID column and a status column,
   optionally breed/herd/location columns. Example:

   sample_id,status,breed,herd,location
   Sample01,positive,Holstein,HerdA,DistrictX
   Sample02,negative,Jersey,HerdB,DistrictY

   Column names are configurable via function arguments / CLI flags in each
   script (--id-col, --status-col, --group-col).
"""

import sys
import pandas as pd
from Bio import AlignIO
from collections import Counter


def load_alignment(fasta_path):
    """Load a MAFFT (or any aligned FASTA) alignment.

    Returns a Bio.Align.MultipleSeqAlignment object.
    Exits with a clear error if sequences are not equal length (i.e. not
    actually aligned).
    """
    try:
        aln = AlignIO.read(fasta_path, "fasta")
    except ValueError as e:
        sys.exit(
            f"ERROR reading alignment '{fasta_path}': {e}\n"
            "Make sure this is an ALIGNED fasta (all sequences same length, "
            "as produced by MAFFT), not raw unaligned reads."
        )
    lengths = {len(rec.seq) for rec in aln}
    if len(lengths) != 1:
        sys.exit(
            f"ERROR: sequences in '{fasta_path}' are not all the same length "
            f"({lengths}). This does not look like an alignment."
        )
    return aln


def load_metadata(meta_path, id_col="sample_id"):
    """Load metadata table (CSV or TSV, auto-detected by extension/sep sniff)."""
    sep = "\t" if meta_path.lower().endswith((".tsv", ".txt")) else ","
    df = pd.read_csv(meta_path, sep=sep, dtype=str)
    df.columns = [c.strip() for c in df.columns]
    if id_col not in df.columns:
        sys.exit(
            f"ERROR: id column '{id_col}' not found in metadata columns: "
            f"{list(df.columns)}"
        )
    df[id_col] = df[id_col].astype(str).str.strip()
    df = df.set_index(id_col)
    return df

# In bola_utils.py

# Keep the existing imports at the top
from collections import Counter

# Add the IUPAC map and decoder



IUPAC_MAP = {
    "R": "AG", "Y": "CT", "S": "GC", "W": "AT",
    "K": "GT", "M": "AC",
    "B": None, "D": None, "H": None, "V": None  # treat as missing
}




def merge_with_metadata(data_df, meta_df, required_cols=None):
    """Inner-join a best-match/allele table with metadata on sample_id index.
    Warns (to stderr) about samples present in one but not the other.

    IMPORTANT: `data_df` here is the post-BLAST assignment table (e.g.
    assign_df), NOT the raw FASTA. A sample can be present in your FASTA and
    still be missing from `data_df` if it failed the --min-identity or
    --min-align-fraction filters upstream. So a large metadata sample(s)
    have no matching sequence" count below usually means those samples were
    filtered out by BLAST thresholds, not that their IDs fail to match the
    FASTA. Check the caller's "Unassigned" count first before assuming an
    ID-matching problem.
    """
    missing_in_meta = set(data_df.index) - set(meta_df.index)
    missing_in_data = set(meta_df.index) - set(data_df.index)
    if missing_in_meta:
        print(
            f"WARNING: {len(missing_in_meta)} BLAST-assigned sample(s) have no "
            f"metadata row and will be dropped: {sorted(missing_in_meta)[:10]}"
            + (" ..." if len(missing_in_meta) > 10 else ""),
            file=sys.stderr,
        )
    if missing_in_data:
        print(
            f"WARNING: {len(missing_in_data)} metadata sample(s) have no "
            f"BLAST assignment (either no BLAST hit, or filtered out by "
            f"--min-identity / --min-align-fraction) and will be dropped "
            f"from the positive/negative comparison: "
            f"{sorted(missing_in_data)[:10]}"
            + (" ..." if len(missing_in_data) > 10 else ""),
            file=sys.stderr,
        )
    merged = data_df.join(meta_df, how="inner")
    if required_cols:
        for c in required_cols:
            if c not in merged.columns:
                sys.exit(f"ERROR: required column '{c}' not found after merge.")
    return merged
