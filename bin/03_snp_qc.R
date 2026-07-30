#!/usr/bin/env Rscript
# 03_snp_qc.R
#
# Purpose : Site-level quality filtering — missingness, minor allele count
#           (MAC), coverage. Sites failing either threshold are dropped.
# Input   : args[1] = genotype_matrix.rds (from 02_genotype_matrix.R)
# Outputs : args[2] = genotype_matrix_qc.csv
#           args[3] = genotype_matrix_qc.rds
#           args[4] = site_qc.csv
# Optional: args[5] = MAC threshold        (default 2)
#           args[6] = missingness threshold (default 0.2)
#
# Usage:
#   Rscript 03_snp_qc.R genotype_matrix.rds genotype_matrix_qc.csv \
#       genotype_matrix_qc.rds site_qc.csv [mac_threshold] [miss_threshold]

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(tibble)
})
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "helpers.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) stop("Usage: Rscript 03_snp_qc.R <genotype_matrix.rds> <out_qc_csv> <out_qc_rds> <out_site_qc_csv> [mac_threshold] [miss_threshold]")

geno_rds    <- args[1]
out_csv     <- args[2]
out_rds     <- args[3]
site_qc_out <- args[4]
MAC_THRESHOLD  <- if (length(args) >= 5) as.numeric(args[5]) else 2
MISS_THRESHOLD <- if (length(args) >= 6) as.numeric(args[6]) else 0.2

geno_df <- readRDS(geno_rds)
n_ind <- nrow(geno_df)

a1_cols <- grep("_a1$", colnames(geno_df), value = TRUE)
sites   <- sub("_a1$", "", a1_cols)

site_qc <- tibble(site = sites) %>%
  mutate(
    n_missing = map_int(site, ~ sum(is.na(geno_df[[paste0(.x, "_a1")]]))),
    miss_rate = n_missing / n_ind,
    coverage  = n_ind - n_missing,
    alleles_all = map(site, ~ c(geno_df[[paste0(.x, "_a1")]], geno_df[[paste0(.x, "_a2")]])),
    mac = map_int(alleles_all, function(al) {
      tbl <- sort(table(al[!is.na(al)]))
      if (length(tbl) == 0) return(0L)
      as.integer(tbl[1])
    }),
    keep = miss_rate <= MISS_THRESHOLD & mac >= MAC_THRESHOLD
  )

n_kept    <- sum(site_qc$keep)
n_removed <- sum(!site_qc$keep)
log_step("Sites kept:", n_kept, " | Removed:", n_removed)

kept_sites <- site_qc$site[site_qc$keep]
kept_cols  <- c("individual", as.vector(outer(kept_sites, c("_a1", "_a2"), paste0)))
geno_qc    <- geno_df[, kept_cols]

dir.create(dirname(out_csv), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(site_qc_out), recursive = TRUE, showWarnings = FALSE)

saveRDS(geno_qc, out_rds)
write.csv(geno_qc, out_csv, row.names = FALSE)

# alleles_all is a list-column (needed only transiently for MAC) — drop it
# before writing to CSV; 04_snp_catalogue.R recomputes allele detail itself
# from genotype_matrix_qc.rds so nothing is lost.
write.csv(site_qc %>% select(-alleles_all), site_qc_out, row.names = FALSE)

log_step("Output:", out_csv, "/", out_rds, "/", site_qc_out)
