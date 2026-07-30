#!/usr/bin/env Rscript
# 06_allele_frequency.R
#
# Purpose : Overall and infection-status-stratified allele frequencies.
#           Frequencies only — no statistical testing here (see 08).
# Input   : args[1] = genotype_metadata.rds (from 05_metadata_merge.R)
# Outputs : args[2] = allele_frequencies.csv
#           args[3] = allele_freq_by_infection.csv
#
# Usage:
#   Rscript 06_allele_frequency.R genotype_metadata.rds \
#       allele_frequencies.csv allele_freq_by_infection.csv

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(tibble)
})
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "helpers.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("Usage: Rscript 06_allele_frequency.R <genotype_metadata.rds> <out_overall_csv> <out_stratified_csv>")

geno_meta_file <- args[1]
out_overall    <- args[2]
out_stratified <- args[3]

geno_meta <- readRDS(geno_meta_file)

a1_cols <- grep("_a1$", colnames(geno_meta), value = TRUE)
sites   <- sub("_a1$", "", a1_cols)

# ── Overall allele frequencies
freq_results <- map_dfr(sites, function(s) {
  a1 <- geno_meta[[paste0(s, "_a1")]]
  a2 <- geno_meta[[paste0(s, "_a2")]]
  n_typed <- sum(!is.na(a1))
  total_alleles <- 2 * n_typed
  all_alleles <- c(a1, a2)
  all_alleles <- all_alleles[!is.na(all_alleles)]
  allele_tbl  <- table(all_alleles)
  allele_freq <- allele_tbl / total_alleles

  tibble(
    site         = s,
    n_typed      = n_typed,
    allele       = names(allele_freq),
    allele_count = as.integer(allele_tbl),
    allele_freq  = as.numeric(allele_freq)
  )
})

dir.create(dirname(out_overall), recursive = TRUE, showWarnings = FALSE)
write.csv(freq_results, out_overall, row.names = FALSE)

# ── Stratified by infection status
strat_freq <- map_dfr(sites, function(s) {
  df <- geno_meta %>%
    select(individual, infection_status,
           a1 = all_of(paste0(s, "_a1")),
           a2 = all_of(paste0(s, "_a2"))) %>%
    filter(!is.na(infection_status))

  map_dfr(levels(df$infection_status), function(grp) {
    sub_df <- filter(df, infection_status == grp)
    all_alleles <- c(sub_df$a1, sub_df$a2)
    all_alleles <- all_alleles[!is.na(all_alleles)]
    n_typed <- sum(!is.na(sub_df$a1))
    if (n_typed == 0) return(NULL)
    tbl <- table(all_alleles)
    tibble(
      site = s, infection_status = grp, n_typed = n_typed,
      allele = names(tbl), allele_count = as.integer(tbl),
      allele_freq = as.numeric(tbl) / (2 * n_typed)
    )
  })
})

dir.create(dirname(out_stratified), recursive = TRUE, showWarnings = FALSE)
write.csv(strat_freq, out_stratified, row.names = FALSE)

log_step("Sites processed:", length(sites))
log_step("Output:", out_overall, "/", out_stratified)
