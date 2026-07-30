#!/usr/bin/env Rscript
# 07_genotype_frequency.R
#
# Purpose : Overall and infection-status-stratified genotype frequencies
#           (genotype = sorted allele pair, e.g. "A/G"). Frequencies only.
# Input   : args[1] = genotype_metadata.rds (from 05_metadata_merge.R)
# Outputs : args[2] = genotype_frequencies.csv
#           args[3] = genotype_freq_by_infection.csv
#
# Usage:
#   Rscript 07_genotype_frequency.R genotype_metadata.rds \
#       genotype_frequencies.csv genotype_freq_by_infection.csv

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(tibble)
})
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "helpers.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("Usage: Rscript 07_genotype_frequency.R <genotype_metadata.rds> <out_overall_csv> <out_stratified_csv>")

geno_meta_file <- args[1]
out_overall    <- args[2]
out_stratified <- args[3]

geno_meta <- readRDS(geno_meta_file)

a1_cols <- grep("_a1$", colnames(geno_meta), value = TRUE)
sites   <- sub("_a1$", "", a1_cols)

# ── Overall genotype frequencies
genotype_freq <- map_dfr(sites, function(s) {
  a1 <- geno_meta[[paste0(s, "_a1")]]
  a2 <- geno_meta[[paste0(s, "_a2")]]

  keep <- !(is.na(a1) | is.na(a2))
  a1 <- a1[keep]; a2 <- a2[keep]
  n_typed <- length(a1)
  if (n_typed == 0) return(NULL)

  genotype <- mapply(function(x, y) paste(sort(c(x, y)), collapse = "/"), a1, a2)
  geno_table <- table(genotype)

  tibble(
    site = s,
    genotype = names(geno_table),
    genotype_count = as.integer(geno_table),
    genotype_frequency = as.numeric(geno_table) / n_typed
  )
})

dir.create(dirname(out_overall), recursive = TRUE, showWarnings = FALSE)
write.csv(genotype_freq, out_overall, row.names = FALSE)

# ── Stratified by infection status
genotype_freq_by_infection <- map_dfr(sites, function(s) {
  a1 <- geno_meta[[paste0(s, "_a1")]]
  a2 <- geno_meta[[paste0(s, "_a2")]]
  group <- geno_meta$infection_status

  keep <- !is.na(a1) & !is.na(a2) & !is.na(group)
  a1 <- a1[keep]; a2 <- a2[keep]; group <- group[keep]
  if (length(a1) == 0) return(NULL)

  genotype <- mapply(function(x, y) paste(sort(c(x, y)), collapse = "/"), a1, a2)

  df <- data.frame(site = s, infection_status = group, genotype = genotype)

  df %>%
    group_by(site, infection_status, genotype) %>%
    summarise(genotype_count = n(), .groups = "drop") %>%
    group_by(site, infection_status) %>%
    mutate(genotype_frequency = genotype_count / sum(genotype_count)) %>%
    ungroup()
})

dir.create(dirname(out_stratified), recursive = TRUE, showWarnings = FALSE)
write.csv(genotype_freq_by_infection, out_stratified, row.names = FALSE)

log_step("Sites processed:", length(sites))
log_step("Output:", out_overall, "/", out_stratified)
