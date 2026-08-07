#!/usr/bin/env Rscript
# 03_snp_qc.R
#
# Purpose : Site-level quality filtering: missingness and minor
#           nucleotide count (MNC), computed on the single consensus
#           nucleotide observed per individual per site Sites failing either threshold are dropped.
# Input   : args[1] = consensus_matrix.rds (from 02_consensus_matrix.R)
# Outputs : args[2] = consensus_matrix_qc.csv
#           args[3] = consensus_matrix_qc.rds
#           args[4] = site_qc.csv
# Optional: args[5] = MNC threshold          (default 2)
#           args[6] = missingness threshold  (default 0.2)
#
# Usage:
#   Rscript 03_snp_qc.R consensus_matrix.rds consensus_matrix_qc.csv \
#       consensus_matrix_qc.rds site_qc.csv [mnc_threshold] [miss_threshold]

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(tibble)
})
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "helpers.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) stop("Usage: Rscript 03_snp_qc.R <consensus_matrix.rds> <out_qc_csv> <out_qc_rds> <out_site_qc_csv> [mnc_threshold] [miss_threshold]")

consensus_rds <- args[1]
out_csv       <- args[2]
out_rds       <- args[3]
site_qc_out   <- args[4]
MNC_THRESHOLD  <- if (length(args) >= 5) as.numeric(args[5]) else 2
MISS_THRESHOLD <- if (length(args) >= 6) as.numeric(args[6]) else 0.2

consensus_df <- readRDS(consensus_rds)
n_ind <- nrow(consensus_df)

sites <- grep("^pos_", colnames(consensus_df), value = TRUE)

site_qc <- tibble(site = sites) %>%
  mutate(
    n_missing   = map_int(site, ~ sum(is.na(consensus_df[[.x]]))),
    miss_rate   = n_missing / n_ind,
    n_observed  = n_ind - n_missing,
    nucleotides = map(site, ~ consensus_df[[.x]][!is.na(consensus_df[[.x]])]),
    mnc = map_int(nucleotides, function(nt) {
      tbl <- sort(table(nt))
      if (length(tbl) == 0) return(0L)
      as.integer(tbl[1])
    }),
    keep = miss_rate <= MISS_THRESHOLD & mnc >= MNC_THRESHOLD
  )

n_kept    <- sum(site_qc$keep)
n_removed <- sum(!site_qc$keep)
log_step("Sites kept:", n_kept, " | Removed:", n_removed)

kept_sites <- site_qc$site[site_qc$keep]
kept_cols  <- c("individual", kept_sites)
consensus_qc <- consensus_df[, kept_cols]

dir.create(dirname(out_csv), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(site_qc_out), recursive = TRUE, showWarnings = FALSE)

saveRDS(consensus_qc, out_rds)
write.csv(consensus_qc, out_csv, row.names = FALSE)

write.csv(site_qc %>% select(-nucleotides), site_qc_out, row.names = FALSE)

log_step("Output:", out_csv, "/", out_rds, "/", site_qc_out)
