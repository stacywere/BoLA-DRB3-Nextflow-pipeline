#!/usr/bin/env Rscript
# 07_nucleotide_frequency.R
#
# Purpose : Overall and infection-status-stratified CONSENSUS NUCLEOTIDE
#           frequencies.  Frequencies only,
#           no statistical testing (see 08_nucleotide_association.R).
# Input   : args[1] = consensus_metadata.rds (from 05_metadata_merge.R)
# Outputs : args[2] = nucleotide_frequencies.csv
#           args[3] = nucleotide_freq_by_infection.csv
#
# Usage:
#   Rscript 07_nucleotide_frequency.R consensus_metadata.rds \
#       nucleotide_frequencies.csv nucleotide_freq_by_infection.csv

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(tibble)
})
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "helpers.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("Usage: Rscript 07_nucleotide_frequency.R <consensus_metadata.rds> <out_overall_csv> <out_stratified_csv>")

consensus_meta_file <- args[1]
out_overall         <- args[2]
out_stratified      <- args[3]

consensus_meta <- readRDS(consensus_meta_file)

sites <- grep("^pos_", colnames(consensus_meta), value = TRUE)


freq_results <- map_dfr(sites, function(s) {
  nt <- consensus_meta[[s]]
  n_typed <- sum(!is.na(nt))
  nt <- nt[!is.na(nt)]
  if (n_typed == 0) return(NULL)
  tbl  <- table(nt)
  freq <- tbl / n_typed

  tibble(
    position    = as.integer(sub("^pos_", "", s)),
    site        = s,
    n_typed     = n_typed,
    nucleotide  = names(freq),
    count       = as.integer(tbl),
    frequency   = as.numeric(freq)
  )
})

dir.create(dirname(out_overall), recursive = TRUE, showWarnings = FALSE)
write.csv(freq_results, out_overall, row.names = FALSE)

# ── Stratified by infection status
strat_freq <- map_dfr(sites, function(s) {
  df <- consensus_meta %>%
    select(individual, infection_status, nucleotide = all_of(s)) %>%
    filter(!is.na(infection_status))

  map_dfr(levels(df$infection_status), function(grp) {
    sub_df  <- filter(df, infection_status == grp)
    nt      <- sub_df$nucleotide
    n_typed <- sum(!is.na(nt))
    nt      <- nt[!is.na(nt)]
    if (n_typed == 0) return(NULL)
    tbl <- table(nt)
    tibble(
      position = as.integer(sub("^pos_", "", s)),
      site = s, infection_status = grp, n_typed = n_typed,
      nucleotide = names(tbl), count = as.integer(tbl),
      frequency = as.numeric(tbl) / n_typed
    )
  })
})

dir.create(dirname(out_stratified), recursive = TRUE, showWarnings = FALSE)
write.csv(strat_freq, out_stratified, row.names = FALSE)

log_step("Sites processed:", length(sites))
log_step("Output:", out_overall, "/", out_stratified)
