# combine-scores.R
#
# The classifier scores of all RNA libraries in one table. 01-apply-classifier.py
# writes one file per library, <expression file>_classifier_scores.tsv; this script
# writes combined_scores.tsv, which 03-tp53-cnv-loss-domain.Rmd and
# 05-tp53-altered-annotation.Rmd read (tp53_score of tp53_altered_status.tsv).
#
# Usage: Rscript --vanilla util/combine-scores.R <results folder>

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

results_dir <- commandArgs(trailingOnly = TRUE)[1]
files <- list.files(results_dir, pattern = "_classifier_scores\\.tsv$", full.names = TRUE)
if (length(files) < 2) stop("Fewer than two classifier score files in ", results_dir)

scores <- lapply(files, function(f) {
  read_tsv(f, col_select = c(sample_id, tp53_score, tp53_shuffle), show_col_types = FALSE)
}) %>%
  bind_rows()
# a biospecimen has one RNA library
stopifnot(!anyDuplicated(scores$sample_id))

write_tsv(scores, file.path(results_dir, "combined_scores.tsv"))
message("combined_scores.tsv: ", nrow(scores), " samples from ", length(files), " files")
