#!/usr/bin/env Rscript
# 02_consensus_matrix.R
#
# Purpose : Subset the alignment to variable sites and resolve each IUPAC
#           call to a SINGLE consensus nucleotide per individual per site.
#           
#           No QC filtering happens here (happens in 03_snp_qc.R).
# Inputs  : args[1] = aligned FASTA
#           args[2] = variable_positions.csv (from 01_variable_sites.R)
# Outputs : args[3] = consensus_matrix.csv
#           args[4] = consensus_matrix.rds
#           args[5] = snp_matrix_raw.rds   (raw IUPAC calls at variable
#                     sites only, kept so 04_snp_catalogue.R can report
#                     any residual ambiguity codes as a diagnostic,
#                     without re-reading the alignment)
#
# Usage:
#   Rscript 02_consensus_matrix.R aligned.fasta variable_positions.csv \
#       consensus_matrix.csv consensus_matrix.rds snp_matrix_raw.rds

suppressPackageStartupMessages({
  library(Biostrings)
  library(dplyr)
})
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "helpers.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5) stop("Usage: Rscript 02_consensus_matrix.R <alignment.fasta> <variable_positions.csv> <out_csv> <out_rds> <out_snpmat_rds>")

alignment_file <- args[1]
var_pos_file   <- args[2]
out_csv        <- args[3]
out_rds        <- args[4]
out_snpmat_rds <- args[5]

aln     <- readDNAMultipleAlignment(alignment_file, format = "fasta")
aln_mat <- as.matrix(aln)
var_pos <- read.csv(var_pos_file)$position

snp_mat <- aln_mat[, var_pos, drop = FALSE]
colnames(snp_mat) <- paste0("pos_", var_pos)
rownames(snp_mat) <- rownames(aln_mat)

n_ind <- nrow(snp_mat)
n_snp <- ncol(snp_mat)

# ── One resolved nucleotide per individual per site (no allele pairs).
# A cell keeps its call if it's an unambiguous A/C/G/T; gaps, N, and any
# residual ambiguity code become NA. See helpers.R for details/rationale.
n_ambiguous <- sum(snp_mat %in% HET_CODES)
if (n_ambiguous > 0) {
  log_step("WARNING:", n_ambiguous, "residual ambiguity-code call(s) found in variable sites;",
           "these are treated as missing in the consensus matrix (see snp_matrix_raw.rds for the raw calls).")
}

consensus_mat <- apply(snp_mat, c(1, 2), resolve_consensus_base)

consensus_df <- as.data.frame(consensus_mat, stringsAsFactors = FALSE)
colnames(consensus_df) <- colnames(snp_mat)
consensus_df$individual <- rownames(snp_mat)
consensus_df <- consensus_df %>% select(individual, everything())

dir.create(dirname(out_csv), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(out_rds), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(out_snpmat_rds), recursive = TRUE, showWarnings = FALSE)

saveRDS(consensus_df, out_rds)
write.csv(consensus_df, out_csv, row.names = FALSE)
saveRDS(snp_mat, out_snpmat_rds)

log_step("Individuals:", n_ind, " | SNP sites:", n_snp)
log_step("Output:", out_csv, "/", out_rds, "/", out_snpmat_rds)
