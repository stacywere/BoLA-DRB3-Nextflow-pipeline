#!/usr/bin/env Rscript
# 04_snp_catalogue.R
#
# Purpose : Build the descriptive SNP catalogue — one row per candidate
#           site with alleles observed, counts, MAF, missingness, MAC,
#           ambiguity count, and retained y/n. Purely descriptive, no
#           statistical testing here.
# Inputs  : args[1] = genotype_matrix_qc.rds (from 03_snp_qc.R)
#           args[2] = site_qc.csv            (from 03_snp_qc.R)
#           args[3] = snp_matrix_raw.rds     (from 02_genotype_matrix.R)
# Output  : args[4] = snp_catalogue.csv
#
# Usage:
#   Rscript 04_snp_catalogue.R genotype_matrix_qc.rds site_qc.csv \
#       snp_matrix_raw.rds snp_catalogue.csv

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(tibble)
})
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "helpers.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) stop("Usage: Rscript 04_snp_catalogue.R <geno_qc.rds> <site_qc.csv> <snp_mat_raw.rds> <out_csv>")

geno_qc_rds  <- args[1]
site_qc_file <- args[2]
snp_mat_file <- args[3]
out_csv      <- args[4]

geno_qc <- readRDS(geno_qc_rds)
site_qc <- read.csv(site_qc_file, stringsAsFactors = FALSE)
snp_mat <- readRDS(snp_mat_file)

# ── Allele-level summary for each site, computed from the QC'd genotype matrix
allele_summary <- map_dfr(site_qc$site, function(s) {
  cols_present <- all(paste0(s, c("_a1", "_a2")) %in% colnames(geno_qc))
  if (!cols_present) {
    return(tibble(site = s, alleles_observed = NA_character_,
                  allele_counts = NA_character_, total_alleles_typed = 0L))
  }
  al <- c(geno_qc[[paste0(s, "_a1")]], geno_qc[[paste0(s, "_a2")]])
  al <- al[!is.na(al)]
  if (length(al) == 0) {
    return(tibble(site = s, alleles_observed = NA_character_,
                  allele_counts = NA_character_, total_alleles_typed = 0L))
  }
  tbl <- sort(table(al), decreasing = TRUE)
  tibble(
    site = s,
    alleles_observed = paste(sort(unique(al)), collapse = "/"),
    allele_counts = paste(paste0(names(tbl), ":", as.integer(tbl)), collapse = ", "),
    total_alleles_typed = length(al)
  )
})

# ── Ambiguity (heterozygous IUPAC call) count per site, from the raw calls
ambiguity_summary <- map_dfr(site_qc$site, function(s) {
  if (!s %in% colnames(snp_mat)) return(tibble(site = s, ambiguity_count = NA_integer_))
  tibble(site = s, ambiguity_count = sum(snp_mat[, s] %in% HET_CODES))
})

snp_catalogue <- site_qc %>%
  mutate(position = as.integer(sub("^pos_", "", site))) %>%
  left_join(allele_summary, by = "site") %>%
  left_join(ambiguity_summary, by = "site") %>%
  mutate(
    maf = ifelse(total_alleles_typed > 0, mac / total_alleles_typed, NA_real_),
    retained = keep
  ) %>%
  select(position, alleles_observed, allele_counts, total_alleles_typed,
         maf, n_missing, miss_rate, mac, ambiguity_count, retained) %>%
  arrange(position)

dir.create(dirname(out_csv), recursive = TRUE, showWarnings = FALSE)
write.csv(snp_catalogue, out_csv, row.names = FALSE)

log_step("Sites in catalogue:", nrow(snp_catalogue), " | Retained:", sum(snp_catalogue$retained, na.rm = TRUE))
log_step("Output:", out_csv)
