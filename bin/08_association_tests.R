#!/usr/bin/env Rscript
# 08_association_tests.R
#
# Purpose : Statistical association between infection status and
#           genotype, at both the allele level and genotype level, plus
#           BH-corrected p-values and effect sizes for biallelic sites.
# Input   : args[1] = genotype_metadata.rds (from 05_metadata_merge.R)
# Outputs : args[2] = fisher_infection_vs_allele.csv
#           args[3] = fisher_infection_vs_genotype.csv
#           args[4] = effect_size_top_variants.csv
# Optional: args[5] = significance threshold on p_adj_BH (default 0.10)
#           args[6] = "top N" fallback count for effect sizes (default 10)
#
# Usage:
#   Rscript 08_association_tests.R genotype_metadata.rds \
#       fisher_infection_vs_allele.csv fisher_infection_vs_genotype.csv \
#       effect_size_top_variants.csv [sig_threshold] [top_n]

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(tidyr)
  library(tibble)
})
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "helpers.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) stop("Usage: Rscript 08_association_tests.R <genotype_metadata.rds> <out_allele_csv> <out_genotype_csv> <out_effect_csv> [sig_threshold] [top_n]")

geno_meta_file  <- args[1]
out_allele_csv  <- args[2]
out_genotype_csv <- args[3]
out_effect_csv  <- args[4]
sig_threshold <- if (length(args) >= 5) as.numeric(args[5]) else 0.10
top_n         <- if (length(args) >= 6) as.integer(args[6]) else 10

geno_meta <- readRDS(geno_meta_file)

a1_cols <- grep("_a1$", colnames(geno_meta), value = TRUE)
sites   <- sub("_a1$", "", a1_cols)

# ══════════════════════════════════════════════════════════════════
# Allele-level Fisher's exact test (MAP-positive vs MAP-negative
# allele counts) + BH correction. Odds ratio / 95% CI are only
# meaningful for a strict 2x2 table (biallelic site, two infection
# groups), so multi-allelic sites are left NA rather than a
# misleading pooled OR.
# ══════════════════════════════════════════════════════════════════
fisher_res <- map_dfr(sites, function(s) {
  df <- geno_meta %>%
    select(infection_status,
           a1 = all_of(paste0(s, "_a1")),
           a2 = all_of(paste0(s, "_a2"))) %>%
    filter(!is.na(infection_status))

  counts <- df %>%
    pivot_longer(c(a1, a2), values_to = "allele") %>%
    filter(!is.na(allele)) %>%
    count(infection_status, allele)

  ct <- tryCatch(xtabs(n ~ infection_status + allele, data = counts), error = function(e) NULL)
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

dir.create(dirname(out_allele_csv), recursive = TRUE, showWarnings = FALSE)
write.csv(fisher_res, out_allele_csv, row.names = FALSE)
log_step("Allele-level Fisher results:", out_allele_csv)

# ══════════════════════════════════════════════════════════════════
# Genotype-level Fisher's exact test. Counts are one row per
# individual (not per-allele), so this tests a different hypothesis
# than the allele-level test above and both are reported.
# ══════════════════════════════════════════════════════════════════
genotype_fisher_res <- map_dfr(sites, function(s) {
  a1 <- geno_meta[[paste0(s, "_a1")]]
  a2 <- geno_meta[[paste0(s, "_a2")]]
  group <- geno_meta$infection_status

  keep <- !is.na(a1) & !is.na(a2) & !is.na(group)
  a1 <- a1[keep]; a2 <- a2[keep]; group <- group[keep]
  if (length(a1) == 0) return(tibble(site = s, biallelic = NA, p_value = NA_real_))

  genotype <- mapply(function(x, y) paste(sort(c(x, y)), collapse = "/"), a1, a2)

  ct <- tryCatch(table(group, genotype), error = function(e) NULL)
  if (is.null(ct) || nrow(ct) < 2 || ncol(ct) < 2) {
    return(tibble(site = s, biallelic = NA, p_value = NA_real_))
  }

  is_2x2 <- nrow(ct) == 2 && ncol(ct) == 2
  ft <- fisher.test(ct, simulate.p.value = !is_2x2)

  tibble(site = s, biallelic = is_2x2, p_value = ft$p.value)
})

genotype_fisher_res <- genotype_fisher_res %>%
  mutate(p_adj_BH = p.adjust(p_value, method = "BH")) %>%
  arrange(p_value)

dir.create(dirname(out_genotype_csv), recursive = TRUE, showWarnings = FALSE)
write.csv(genotype_fisher_res, out_genotype_csv, row.names = FALSE)
log_step("Genotype-level Fisher results:", out_genotype_csv)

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
log_step("Note: non-biallelic sites are excluded from effect-size reporting -")
log_step("see the 'biallelic' column in", out_allele_csv, "for the full picture.")
