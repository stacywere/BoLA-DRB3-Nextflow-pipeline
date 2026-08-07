#!/usr/bin/env Rscript
# 04_snp_catalogue.R
#
# Purpose : Build the descriptive consensus-nucleotide catalogue. One row
#           per candidate site with A/C/G/T counts, missingness, minor
#           nucleotide count (MNC), minor nucleotide frequency (MNF, the
#           rarer-state analogue of MAF but computed on single consensus
#           calls, not doubled allele counts), residual ambiguity-code
#           count (diagnostic only), and retained status. Purely
#           descriptive, no statistical testing here.
# Inputs  : args[1] = consensus_matrix_qc.rds (from 03_snp_qc.R)
#           args[2] = site_qc.csv              (from 03_snp_qc.R)
#           args[3] = snp_matrix_raw.rds       (from 02_consensus_matrix.R)
# Output  : args[4] = snp_catalogue.csv
#
# Usage:
#   Rscript 04_snp_catalogue.R consensus_matrix_qc.rds site_qc.csv \
#       snp_matrix_raw.rds snp_catalogue.csv

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(tibble)
})
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "helpers.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) stop("Usage: Rscript 04_snp_catalogue.R <consensus_qc.rds> <site_qc.csv> <snp_mat_raw.rds> <out_csv>")

consensus_qc_rds <- args[1]
site_qc_file     <- args[2]
snp_mat_file     <- args[3]
out_csv          <- args[4]

consensus_qc <- readRDS(consensus_qc_rds)
site_qc      <- read.csv(site_qc_file, stringsAsFactors = FALSE)
snp_mat      <- readRDS(snp_mat_file)

NT_STATES <- c("A", "C", "G", "T")

# ── Nucleotide-count summary for each site, computed from the QC'd
# consensus matrix. Each individual contributes exactly ONE nucleotide.
nucleotide_summary <- map_dfr(site_qc$site, function(s) {
  if (!s %in% colnames(consensus_qc)) {
    return(tibble(site = s, A = 0L, C = 0L, G = 0L, `T` = 0L, samples_typed = 0L))
  }
  nt <- consensus_qc[[s]]
  nt <- nt[!is.na(nt)]
  counts <- setNames(as.integer(table(factor(nt, levels = NT_STATES))), NT_STATES)
  tibble(
    site = s,
    A = counts["A"], C = counts["C"], G = counts["G"], `T` = counts["T"],
    samples_typed = length(nt)
  )
})

# ── Residual ambiguity-code count per site, from the raw (pre-resolution)
# calls. This is a diagnostic only: these positions are treated as
# missing in the consensus matrix, not as heterozygous genotypes.
ambiguity_summary <- map_dfr(site_qc$site, function(s) {
  if (!s %in% colnames(snp_mat)) return(tibble(site = s, ambiguous_calls = NA_integer_))
  tibble(site = s, ambiguous_calls = sum(snp_mat[, s] %in% HET_CODES))
})

snp_catalogue <- site_qc %>%
  mutate(position = as.integer(sub("^pos_", "", site))) %>%
  left_join(nucleotide_summary, by = "site") %>%
  left_join(ambiguity_summary, by = "site") %>%
  mutate(
    minor_nucleotide_freq = ifelse(samples_typed > 0, mnc / samples_typed, NA_real_),
    retained = keep
  ) %>%
  select(position, A, C, G, `T`, n_missing, samples_typed, miss_rate,
         mnc, minor_nucleotide_freq, ambiguous_calls, retained) %>%
  arrange(position)

dir.create(dirname(out_csv), recursive = TRUE, showWarnings = FALSE)
write.csv(snp_catalogue, out_csv, row.names = FALSE)

log_step("Sites in catalogue:", nrow(snp_catalogue), " | Retained:", sum(snp_catalogue$retained, na.rm = TRUE))
log_step("Output:", out_csv)
