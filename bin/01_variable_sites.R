#!/usr/bin/env Rscript
# 01_variable_sites.R
#
# Purpose : Identify variable (polymorphic) positions in the alignment.
# Input   : args[1] = aligned FASTA (e.g. aligned_drb3_trimmed.fasta)
# Output  : args[2] = variable_positions.csv  (columns: position, n_alleles)
#
# Usage:
#   Rscript 01_variable_sites.R data/aligned_drb3_trimmed.fasta results/qc/variable_positions.csv

suppressPackageStartupMessages(library(Biostrings))
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "helpers.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("Usage: Rscript 01_variable_sites.R <alignment.fasta> <output_csv>")

alignment_file <- args[1]
output_file    <- args[2]

log_step("Reading alignment:", alignment_file)
aln <- readDNAMultipleAlignment(alignment_file, format = "fasta")
mat <- as.matrix(aln)

is_variable <- apply(mat, 2, function(col) {
  bases <- col[!col %in% GAP_CODES]
  length(unique(bases)) >= 2
})

var_pos <- which(is_variable)

df <- data.frame(
  position  = var_pos,
  n_alleles = apply(mat[, var_pos, drop = FALSE], 2, function(col) {
    length(unique(col[!col %in% GAP_CODES]))
  })
)

dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
write.csv(df, output_file, row.names = FALSE)

log_step("Alignment width    :", ncol(mat))
log_step("Variable positions :", length(var_pos))
log_step("Output             :", output_file)
