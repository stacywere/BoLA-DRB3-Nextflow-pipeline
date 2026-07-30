#!/usr/bin/env Rscript
# 05_metadata_merge.R
#
# Purpose : Merge the QC'd genotype matrix with sample metadata. Every
#           later analysis script reads genotype_metadata.rds — no
#           script downstream of this one should join metadata again.
# Inputs  : args[1] = genotype_matrix_qc.rds (from 03_snp_qc.R)
#           args[2] = metadata file (.txt or metadata_filtered.csv)
# Output  : args[3] = genotype_metadata.rds
#
# Usage:
#   Rscript 05_metadata_merge.R genotype_matrix_qc.rds metadata_filtered.csv genotype_metadata.rds

suppressPackageStartupMessages(library(dplyr))
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "helpers.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("Usage: Rscript 05_metadata_merge.R <geno_qc.rds> <metadata_file> <out_rds>")

geno_rds      <- args[1]
metadata_file <- args[2]
out_rds       <- args[3]

geno_qc <- readRDS(geno_rds)
meta    <- load_metadata(metadata_file)

ids_geno  <- geno_qc$individual
ids_meta  <- meta$individual
in_both   <- intersect(ids_geno, ids_meta)
only_geno <- setdiff(ids_geno, ids_meta)
only_meta <- setdiff(ids_meta, ids_geno)

log_step("Matched individuals:", length(in_both))
if (length(only_geno) > 0) log_step("In genotype but NOT metadata:", paste(only_geno, collapse = ", "))
if (length(only_meta) > 0) log_step("In metadata but NOT genotype:", paste(only_meta, collapse = ", "))

geno_meta <- geno_qc %>% left_join(meta, by = "individual")

dir.create(dirname(out_rds), recursive = TRUE, showWarnings = FALSE)
saveRDS(geno_meta, out_rds)

log_step("infection_status breakdown:")
print(table(geno_meta$infection_status, useNA = "ifany"))
log_step("Output:", out_rds)
