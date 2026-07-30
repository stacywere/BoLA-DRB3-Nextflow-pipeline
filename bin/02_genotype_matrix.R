#!/usr/bin/env Rscript
# 02_genotype_matrix.R
#
# Purpose : Subset the alignment to variable sites and decode IUPAC calls
#           into a per-individual genotype matrix (allele pairs _a1/_a2).
#           No QC filtering happens here — that's 03_snp_qc.R's job.
# Inputs  : args[1] = aligned FASTA
#           args[2] = variable_positions.csv (from 01_variable_sites.R)
# Outputs : args[3] = genotype_matrix.csv
#           args[4] = genotype_matrix.rds
#           args[5] = snp_matrix_raw.rds   (raw IUPAC calls at variable
#                     sites only — kept so 04_snp_catalogue.R can compute
#                     ambiguity counts without re-reading the alignment)
#
# Usage:
#   Rscript 02_genotype_matrix.R aligned.fasta variable_positions.csv \
#       genotype_matrix.csv genotype_matrix.rds snp_matrix_raw.rds

suppressPackageStartupMessages({
  library(Biostrings)
  library(dplyr)
})
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "helpers.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5) stop("Usage: Rscript 02_genotype_matrix.R <alignment.fasta> <variable_positions.csv> <out_csv> <out_rds> <out_snpmat_rds>")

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

geno_df <- as.data.frame(t(apply(snp_mat, 1, function(ind_row) {
  pairs <- sapply(ind_row, decode_iupac)   # 2 x n_snp
  as.vector(pairs)                         # interleave a1, a2, a1, a2 ...
})))

allele_cols <- as.vector(outer(colnames(snp_mat), c("_a1", "_a2"), paste0))
colnames(geno_df) <- allele_cols
geno_df$individual <- rownames(snp_mat)
geno_df <- geno_df %>% select(individual, everything())

dir.create(dirname(out_csv), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(out_rds), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(out_snpmat_rds), recursive = TRUE, showWarnings = FALSE)

saveRDS(geno_df, out_rds)
write.csv(geno_df, out_csv, row.names = FALSE)
saveRDS(snp_mat, out_snpmat_rds)

log_step("Individuals:", n_ind, " | SNP sites:", n_snp)
log_step("Output:", out_csv, "/", out_rds, "/", out_snpmat_rds)
