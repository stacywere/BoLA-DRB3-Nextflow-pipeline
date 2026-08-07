#!/usr/bin/env Rscript
# helpers.R
#
# Shared functions used across every script in the pipeline.
# Every other script sources this file at the top.
#


suppressPackageStartupMessages({
  library(Biostrings)
})

# ── Resolve the directory of the currently running Rscript.
# Works for `Rscript path/to/script.R ...` invocations (including from
# Nextflow, which stages the script and helpers.R side by side).
get_script_dir <- function() {
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg))))
  }
  "."
}

# ── IUPAC ambiguity / gap codes shared by QC and consensus-resolution logic
HET_CODES <- c("R", "Y", "S", "W", "K", "M")   # 2-base ambiguity codes
GAP_CODES <- c("-", "N", ".")                  # treated as missing

# ── Resolve a single IUPAC base call to ONE consensus nucleotide.
# Unambiguous ACGT -> the base itself. Gaps, N, and any ambiguity code
# (2-base HET_CODES or 3-base B/D/H/V) -> NA, because this project's
# retained dataset is unphased Sanger consensus data: there is no
# second allele to report, and a residual ambiguity code at this stage
# should be treated as an unresolved (missing) call rather than
# silently split into two alleles.
resolve_consensus_base <- function(base) {
  if (is.na(base) || base %in% GAP_CODES) {
    return(NA_character_)
  }
  if (base %in% c("A", "C", "G", "T")) {
    return(base)
  }
  # Any remaining IUPAC ambiguity code (heterozygous 2-base code or a
  # 3-base code) cannot be represented as a single consensus nucleotide.
  NA_character_
}

# ── Load metadata from either source format used in this project and
# standardize column names so every downstream script can rely on the
# same schema (`individual`, `infection_status`, plus whatever else the
# richer CSV carries, e.g. `Breed`).
#
#   metadata.txt            -> no header, tab-delimited: individual, infection_status
#   metadata_filtered.csv   -> header, comma-delimited: sample_id, status, Breed, ...
#

load_metadata <- function(file) {
  if (grepl("\\.csv$", file, ignore.case = TRUE)) {
    df <- read.csv(file, stringsAsFactors = FALSE)
    names(df)[names(df) == "sample_id"] <- "individual"
    names(df)[names(df) == "status"]    <- "infection_status"
  } else {
    df <- read.table(
      file,
      header = FALSE,
      sep = "\t",
      col.names = c("individual", "infection_status"),
      colClasses = c("character", "character")
    )
  }

  df$individual <- trimws(as.character(df$individual))

  if ("infection_status" %in% names(df)) {
    df$infection_status <- trimws(as.character(df$infection_status))
    df$infection_status <- factor(
      tolower(df$infection_status),
      levels = c("negative", "positive"),
      labels = c("Negative", "Positive")
    )
  }

  df
}

# ── Consistent ggplot theme for every figure the pipeline produces
plot_theme <- function() {
  ggplot2::theme_classic(base_size = 12)
}

# ── Timestamped logging so Nextflow logs are easy to read
log_step <- function(...) {
  cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
}
