#!/usr/bin/env Rscript
# 10_visualizations.R
#
# Purpose : Plots only — no calculations. Reads the CSVs produced by
#           earlier scripts and renders figures from them.
# Inputs  : args[1] = snp_catalogue.csv               (from 04)
#           args[2] = fisher_infection_vs_allele.csv  (from 08)
# Outputs : args[3] = output directory for plots (created if missing)
#           Writes: maf_distribution.png, manhattan_retained.png,
#                   coverage.png, missingness.png
#
# NOTE: coverage/missingness are plotted per *variable site* (from the
# SNP catalogue), not per raw alignment column. If a whole-alignment
# coverage/missingness plot is needed, add that computation to
# 01_variable_sites.R as an additional output rather than re-reading
# the alignment here — this script only plots.
#
# Usage:
#   Rscript 10_visualizations.R snp_catalogue.csv \
#       fisher_infection_vs_allele.csv results/plots/

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "helpers.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("Usage: Rscript 10_visualizations.R <snp_catalogue.csv> <fisher_infection_vs_allele.csv> <out_dir>")

catalogue_file <- args[1]
fisher_file    <- args[2]
out_dir        <- args[3]

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

snp_catalogue <- read.csv(catalogue_file)
fisher_res    <- read.csv(fisher_file)

# ── MAF distribution (retained sites only)
p_maf <- ggplot(snp_catalogue %>% filter(retained), aes(x = maf)) +
  geom_histogram(binwidth = 0.02, colour = "black") +
  labs(title = "Distribution of Minor Allele Frequencies",
       x = "Minor allele frequency", y = "Number of SNPs") +
  plot_theme()
ggsave(file.path(out_dir, "maf_distribution.png"), p_maf, width = 6, height = 4, dpi = 300)

# ── Manhattan-style plot of association p-values, coloured by retained status
plot_df <- fisher_res %>%
  mutate(position = as.numeric(gsub("pos_", "", site))) %>%
  left_join(snp_catalogue %>% select(position, retained), by = "position") %>%
  mutate(logP = -log10(p_value))

p_manhattan <- ggplot(plot_df, aes(position, logP, colour = retained)) +
  geom_point(size = 2) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  scale_colour_manual(values = c("grey70", "steelblue")) +
  labs(x = "Alignment Position", y = expression(-log[10](italic(p))), colour = "Retained") +
  plot_theme()
ggsave(file.path(out_dir, "manhattan_retained.png"), p_manhattan, width = 8, height = 5, dpi = 300)

# ── Coverage by (variable) position
p_coverage <- ggplot(snp_catalogue, aes(x = position, y = total_alleles_typed)) +
  geom_line() +
  geom_point() +
  labs(x = "Alignment position", y = "Alleles typed (coverage)") +
  plot_theme()
ggsave(file.path(out_dir, "coverage.png"), p_coverage, width = 8, height = 4, dpi = 300)

# ── Missingness by (variable) position
p_missing <- ggplot(snp_catalogue, aes(x = position, y = miss_rate)) +
  geom_line() +
  geom_point() +
  labs(x = "Alignment position", y = "Missingness rate") +
  plot_theme()
ggsave(file.path(out_dir, "missingness.png"), p_missing, width = 8, height = 4, dpi = 300)

log_step("Plots written to:", out_dir)
