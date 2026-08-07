#!/usr/bin/env Rscript
# 08_nucleotide_association.R
#
# Purpose : Statistical association between infection status and
#           consensus nucleotide state, per site, plus BH-corrected
#           p-values and effect sizes for biallelic (two nucleotide
#           states observed) sites. 
# Input   : args[1] = consensus_metadata.rds (from 05_metadata_merge.R)
# Outputs : args[2] = fisher_infection_vs_nucleotide.csv
#           args[3] = effect_size_top_variants.csv
# Optional: args[4] = significance threshold on p_adj_BH (default 0.10)
#           args[5] = "top N" fallback count for effect sizes (default 10)
#
# Usage:
#   Rscript 08_nucleotide_association.R consensus_metadata.rds \
#       fisher_infection_vs_nucleotide.csv effect_size_top_variants.csv \
#       [sig_threshold] [top_n]

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(tidyr)
  library(tibble)
})
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "helpers.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("Usage: Rscript 08_nucleotide_association.R <consensus_metadata.rds> <out_nucleotide_csv> <out_effect_csv> [sig_threshold] [top_n]")

consensus_meta_file <- args[1]
out_nucleotide_csv  <- args[2]
out_effect_csv      <- args[3]
sig_threshold <- if (length(args) >= 4) as.numeric(args[4]) else 0.10
top_n         <- if (length(args) >= 5) as.integer(args[5]) else 10

consensus_meta <- readRDS(consensus_meta_file)

sites <- grep("^pos_", colnames(consensus_meta), value = TRUE)

# ══════════════════════════════════════════════════════════════════
# Nucleotide-level Fisher's exact test (MAP-positive vs MAP-negative
# nucleotide-state counts, one nucleotide per individual) + BH
# correction. Odds ratio / 95% CI are only meaningful for a strict 2x2
# table (biallelic site, two infection groups), so sites with more than
# two observed nucleotide states are left NA rather than a misleading
# pooled OR.
# ══════════════════════════════════════════════════════════════════
fisher_res <- map_dfr(sites, function(s) {
  df <- consensus_meta %>%
    select(infection_status, nucleotide = all_of(s)) %>%
    filter(!is.na(infection_status), !is.na(nucleotide))

  if (nrow(df) == 0) {
    return(tibble(site = s, biallelic = NA, p_value = NA_real_,
                  odds_ratio = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_))
  }

  ct <- tryCatch(table(df$infection_status, df$nucleotide), error = function(e) NULL)
  if (is.null(ct) || nrow(ct) < 2 || ncol(ct) < 2) {
    return(tibble(site = s, biallelic = NA, p_value = NA_real_,
                  odds_ratio = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_))
  }

  is_2x2 <- nrow(ct) == 2 && ncol(ct) == 2
  ft <- fisher.test(ct, simulate.p.value = !is_2x2)

  tibble(
    site       = s,
    biallelic  = is_2x2,
    p_value    = ft$p.value,
    odds_ratio = if (is_2x2 && !is.null(ft$estimate)) as.numeric(ft$estimate) else NA_real_,
    ci_lower   = if (is_2x2 && !is.null(ft$conf.int)) ft$conf.int[1] else NA_real_,
    ci_upper   = if (is_2x2 && !is.null(ft$conf.int)) ft$conf.int[2] else NA_real_
  )
})

fisher_res <- fisher_res %>%
  mutate(p_adj_BH = p.adjust(p_value, method = "BH")) %>%
  arrange(p_value)

dir.create(dirname(out_nucleotide_csv), recursive = TRUE, showWarnings = FALSE)
write.csv(fisher_res, out_nucleotide_csv, row.names = FALSE)
log_step("Nucleotide-level Fisher results:", out_nucleotide_csv)

# ══════════════════════════════════════════════════════════════════
# Effect sizes (OR + 95% CI) for top/significant biallelic sites.
# "Significant/top" = p_adj_BH < sig_threshold OR the top_n lowest
# raw p-values, whichever set is larger.
# ══════════════════════════════════════════════════════════════════
candidate_sites <- fisher_res %>%
  filter(biallelic, !is.na(p_value)) %>%
  arrange(p_value)

effect_size_res <- candidate_sites %>%
  filter(p_adj_BH < sig_threshold | row_number() <= top_n) %>%
  select(site, p_value, p_adj_BH, odds_ratio, ci_lower, ci_upper)

dir.create(dirname(out_effect_csv), recursive = TRUE, showWarnings = FALSE)
write.csv(effect_size_res, out_effect_csv, row.names = FALSE)

log_step("Effect sizes (biallelic sites only):", nrow(effect_size_res), "->", out_effect_csv)
log_step("Note: sites with >2 observed nucleotide states are excluded from effect-size")
log_step("reporting - see the 'biallelic' column in", out_nucleotide_csv, "for the full picture.")
