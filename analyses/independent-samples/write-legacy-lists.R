# write-legacy-lists.R
#
# Writes the per-list files of releases up to v15
# (independent-specimens.<data_type>.<timepoint>[.eachcohort][.prefer.<x>].tsv
# and independent-specimens.rnaseq.<timepoint>-pre-release.tsv) from
# results/independent-specimens.tsv.gz, for releases that ship them next to the
# table (v15a), so that outside code that reads them by name keeps working. The
# RNA-first lists are in the table only.
#
# Usage: Rscript write-legacy-lists.R <output folder> [--pre-release-only]
################################################################################

suppressPackageStartupMessages(library(dplyr))

args <- commandArgs(trailingOnly = TRUE)
stopifnot("Give the output folder" = length(args) >= 1)
out_dir <- args[1]
pre_release_only <- "--pre-release-only" %in% args

root_dir <- rprojroot::find_root(rprojroot::has_dir(".git"))
source(file.path(root_dir, "scripts", "utils", "opc-independent.R"))
table <- readr::read_tsv(
  file.path(root_dir, "analyses", "independent-samples", "results",
            "independent-specimens.tsv.gz"),
  show_col_types = FALSE, col_types = readr::cols(.default = "c"))

lists <- table %>%
  dplyr::distinct(data_type, timepoint, scope, preference, pre_release) %>%
  dplyr::mutate(pre_release = as.logical(pre_release)) %>%
  dplyr::filter(preference != "rna", !pre_release_only | pre_release)

for (i in seq_len(nrow(lists))) {
  l <- lists[i, ]
  file <- independent_list_file(l$data_type, l$timepoint, l$scope, l$preference,
                                l$pre_release)
  out <- table %>%
    dplyr::semi_join(dplyr::mutate(l, pre_release = toupper(pre_release)),
                     by = c("data_type", "timepoint", "scope", "preference", "pre_release")) %>%
    dplyr::select(dplyr::all_of(independent_list_columns)) %>%
    dplyr::arrange(Kids_First_Biospecimen_ID)
  if (l$pre_release) out <- dplyr::select(out, -cancer_group)
  readr::write_tsv(out, file.path(out_dir, file))
}
message(nrow(lists), " list files written to ", out_dir)
