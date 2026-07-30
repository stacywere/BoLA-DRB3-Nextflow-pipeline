#!/usr/bin/env Rscript
# 09_breed_statistics.R
#
# Purpose : All breed-related analysis in one place... breed x infection
#           status table, chi-square test, expected counts, Fisher's
#           exact test.
# Inputs  : args[1] = metadata_filtered.csv (sample_id, status, Breed, ...)
#           args[2] = fastalist.txt (retained sequence IDs, ">"-prefixed)
# Outputs : args[3] = breed_table.csv
#           args[4] = breed_statistics.txt
#
# Usage:
#   Rscript 09_breed_statistics.R metadata_filtered.csv fastalist.txt \
#       breed_table.csv breed_statistics.txt

suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
})
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "helpers.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) stop("Usage: Rscript 09_breed_statistics.R <metadata_filtered.csv> <fastalist.txt> <out_breed_table_csv> <out_stats_txt>")

metadata_file <- args[1]
fastalist_file <- args[2]
out_table <- args[3]
out_stats <- args[4]

metadata_full <- load_metadata(metadata_file)

retained_ids <- readLines(fastalist_file) %>%
  str_remove("^>") %>%
  as.character()

metadata_retained <- metadata_full %>%
  filter(individual %in% retained_ids)

missing_meta <- setdiff(retained_ids, metadata_retained$individual)

log_step("Retained individuals with metadata:", nrow(metadata_retained))
if (length(missing_meta) > 0) {
  log_step("Retained sequences missing metadata:", paste(missing_meta, collapse = ", "))
}

breed_table <- table(metadata_retained$Breed, metadata_retained$infection_status)

dir.create(dirname(out_table), recursive = TRUE, showWarnings = FALSE)
write.csv(as.data.frame.matrix(breed_table), out_table, row.names = TRUE)

chisq_result <- chisq.test(breed_table)
n_low <- sum(chisq_result$expected < 5)
total_cells <- length(chisq_result$expected)
percent_low <- 100 * n_low / total_cells

fisher_result <- tryCatch(fisher.test(breed_table), error = function(e) NULL)

dir.create(dirname(out_stats), recursive = TRUE, showWarnings = FALSE)
sink(out_stats)
cat("===== Breed x Infection Status =====\n")
print(breed_table)

cat("\n===== Chi-square test =====\n")
print(chisq_result)
cat("\nExpected counts:\n")
print(chisq_result$expected)
cat(sprintf("\nCells with expected count < 5: %d of %d (%.1f%%)\n", n_low, total_cells, percent_low))
cat("Minimum expected count:", min(chisq_result$expected), "\n")

cat("\n===== Fisher's exact test =====\n")
if (!is.null(fisher_result)) {
  print(fisher_result)
} else {
  cat("Fisher's exact test could not be computed for this table (check dimensions/counts).\n")
}
sink()

log_step("Output:", out_table, "/", out_stats)
