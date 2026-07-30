#!/usr/bin/env Rscript
# helpers.R
#
# Shared functions used across every script in the pipeline.
# Every other script sources this file at the top, e.g.:
#
#   source(file.path(get_script_dir(), "helpers.R"))
#
# where get_script_dir() (defined below) resolves the directory the
# currently-running script lives in, so this works whether the pipeline
# is run from the project root, from scripts/, or staged into a Nextflow
# work directory.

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

# ── IUPAC ambiguity / gap codes shared by QC and decoding logic
HET_CODES <- c("R", "Y", "S", "W", "K", "M")   # 2-base heterozygous codes
GAP_CODES <- c("-", "N", ".")                  # treated as missing

# ── Decode a single IUPAC base call into its two constituent alleles.
# Homozygous ACGT -> c(base, base). Heterozygous 2-base codes -> the pair.
# Gaps, N, and 3-base ambiguity codes (B/D/H/V) -> c(NA, NA).
iupac_map <- as.list(IUPAC_CODE_MAP)

decode_iupac <- function(base) {
  if (is.na(base) || base %in% GAP_CODES) {
    return(c(NA_character_, NA_character_))
  }
  if (base %in% c("A", "C", "G", "T")) {
    return(c(base, base))
  }
  alleles <- iupac_map[[base]]
  if (!is.null(alleles) && nchar(alleles) == 2) {
    return(c(substr(alleles, 1, 1), substr(alleles, 2, 2)))
  }
  c(NA_character_, NA_character_)
}

# ── Load metadata from either source format used in this project and
# standardize column names so every downstream script can rely on the
# same schema (`individual`, `infection_status`, plus whatever else the
# richer CSV carries, e.g. `Breed`).
#
#   metadata.txt            -> no header, tab-delimited: individual, infection_status
#   metadata_filtered.csv   -> header, comma-delimited: sample_id, status, Breed, ...
#
# NOTE: per the reorganization plan, prefer standardizing the whole
# pipeline on metadata_filtered.csv going forward; both are supported
# here only so existing scripts keep working during the transition.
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
