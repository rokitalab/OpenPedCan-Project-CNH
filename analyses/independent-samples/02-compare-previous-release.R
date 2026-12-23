# 02-compare-previous-release.R
#
# Compares the independent specimen lists in results/ with those of a previous
# release, per list and participant, with the reason a pick changed:
#   participant added / removed   the participant has no pick in one release
#   experimental_strategy         the picks differ in data type (WGS, WXS, panel)
#   timepoint                     one pick is a primary tumor, the other is not
#   same event as DNA/RNA pick    the new pick is of the event of the DNA (RNA
#                                 lists) or RNA (methylation lists) pick
#   event with RNA                DNA lists: the new pick's event has RNA, the
#                                 old one's has not
#   RNA library                   the picks differ in RNA library (#171)
#   methylation score             the new pick has the higher DKFZ v12 score (#176)
#   tie-break                     none of the above: the order of the histology
#                                 rows decided before (#202)
# A pick can change for the first of these reasons that applies.
#
# Usage: Rscript 02-compare-previous-release.R <previous release folder>
#   e.g. ../../data/v15. Writes results/independent-specimens-changes.tsv (one
#   row per list and changed participant) and prints a summary per list.
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
})

args <- commandArgs(trailingOnly = TRUE)
stopifnot("Give the previous release folder" = length(args) == 1)
prev_dir <- args[1]

root_dir <- rprojroot::find_root(rprojroot::has_dir(".git"))
analysis_dir <- file.path(root_dir, "analyses", "independent-samples")
out_dir <- file.path(analysis_dir, "results")
source(file.path(analysis_dir, "util", "independent-specimens.R"))
source(file.path(root_dir, "scripts", "utils", "opc-independent.R"))

# attributes of every biospecimen, from both histologies (a specimen may be in
# only one of them)
attributes <- c("histologies.tsv", "histologies-base.tsv") %>%
  lapply(function(f) readr::read_tsv(file.path(root_dir, "data", f),
                                     guess_max = 100000, show_col_types = FALSE)) %>%
  dplyr::bind_rows() %>%
  dplyr::distinct(Kids_First_Biospecimen_ID, .keep_all = TRUE) %>%
  dplyr::select(Kids_First_Biospecimen_ID, experimental_strategy, tumor_descriptor,
                match_id, RNA_library, dkfz_v12_methylation_subclass_score)
rna_events <- readr::read_tsv(file.path(root_dir, "data", "histologies.tsv"),
                              guess_max = 100000, show_col_types = FALSE) %>%
  dplyr::filter(sample_type == "Tumor", RNA_library %in% names(rna_library_rank)) %>%
  dplyr::pull(match_id) %>%
  unique()

# the lists of a release, named by their file name in releases up to v15 (RNA-first
# lists: *.prefer.rna.tsv): from the table, or from the per-list files
release_lists <- function(dir) {
  table_file <- file.path(dir, "independent-specimens.tsv.gz")
  if (file.exists(table_file)) {
    table <- readr::read_tsv(table_file, col_types = readr::cols(.default = "c"))
    keys <- dplyr::distinct(table, data_type, timepoint, scope, preference, pre_release)
    out <- lapply(seq_len(nrow(keys)), function(i) {
      dplyr::semi_join(table, keys[i, ], by = names(keys))
    })
    names(out) <- vapply(seq_len(nrow(keys)), function(i) {
      independent_list_file(keys$data_type[i], keys$timepoint[i], keys$scope[i],
                            keys$preference[i], as.logical(keys$pre_release[i]))
    }, character(1))
    return(out)
  }
  files <- list.files(dir, pattern = "^independent-specimens\\..*\\.tsv$")
  out <- lapply(file.path(dir, files), readr::read_tsv,
                col_types = readr::cols(.default = "c"))
  names(out) <- files
  out
}
current <- release_lists(out_dir)
previous <- release_lists(prev_dir)
files <- names(current)
read_list <- function(lists, file) {
  df <- lists[[file]]
  if (is.null(df)) return(NULL)
  dplyr::mutate(df, cohort = if ("cohort" %in% names(df)) cohort else NA_character_)
}

# the pick each list is matched to, for the "same event" reason
matched_to <- function(file) {
  if (grepl("^independent-specimens\\.rnaseqpanel.*prefer\\.rna", file)) return(NA_character_)
  if (grepl("^independent-specimens\\.rnaseqpanel", file))
    return(sub("rnaseqpanel\\.[a-z-]+", "wgswxspanel.primary-plus",
               sub("\\.tsv$", ".prefer.wgs.tsv", file)))
  if (grepl("^independent-specimens\\.methyl", file))
    return(sub("methyl\\.[a-z-]+", "rnaseqpanel.primary-plus", file))
  NA_character_
}

compare_list <- function(file) {
  new <- read_list(current, file)
  old <- read_list(previous, file)
  if (is.null(old)) return(NULL)
  # all-cohorts lists: one pick per participant (it may move to another cohort);
  # each-cohort lists: per participant and cohort (up to v15 they can have one
  # per cancer group too; compare the set of picks of the participant in the cohort)
  key <- c("Kids_First_Participant_ID", "cohort")
  if (!grepl("eachcohort", file)) {
    old <- dplyr::mutate(old, cohort = NA_character_)
    new <- dplyr::mutate(new, cohort = NA_character_)
  }
  collapse <- function(df, suffix) {
    df %>%
      dplyr::summarise(bs = paste(sort(Kids_First_Biospecimen_ID), collapse = ","),
                       .by = dplyr::all_of(key)) %>%
      dplyr::rename_with(~ paste0(.x, suffix), "bs")
  }
  pair <- dplyr::full_join(collapse(old, "_old"), collapse(new, "_new"), by = key) %>%
    dplyr::filter(dplyr::coalesce(bs_old, "") != dplyr::coalesce(bs_new, ""))
  if (nrow(pair) == 0) return(NULL)

  ref_file <- matched_to(file)
  ref <- if (!is.na(ref_file)) {
    read_list(current, ref_file) %>%
      dplyr::left_join(attributes, by = "Kids_First_Biospecimen_ID") %>%
      dplyr::distinct(Kids_First_Participant_ID, ref_match_id = match_id)
  }
  # attributes of the first pick of each side (one pick in almost every case)
  first_of <- function(bs) sub(",.*", "", bs)
  pair <- pair %>%
    dplyr::mutate(old_bs1 = first_of(bs_old), new_bs1 = first_of(bs_new)) %>%
    dplyr::left_join(dplyr::rename_with(attributes, ~ paste0(.x, "_old")),
                     by = c("old_bs1" = "Kids_First_Biospecimen_ID_old")) %>%
    dplyr::left_join(dplyr::rename_with(attributes, ~ paste0(.x, "_new")),
                     by = c("new_bs1" = "Kids_First_Biospecimen_ID_new"))
  if (!is.null(ref)) {
    pair <- pair %>%
      dplyr::left_join(
        dplyr::summarise(ref, ref_match_ids = list(ref_match_id),
                         .by = Kids_First_Participant_ID),
        by = "Kids_First_Participant_ID") %>%
      dplyr::mutate(
        new_same = purrr::map2_lgl(match_id_new, ref_match_ids, ~ .x %in% .y),
        old_same = purrr::map2_lgl(match_id_old, ref_match_ids, ~ .x %in% .y))
  } else {
    pair <- dplyr::mutate(pair, new_same = FALSE, old_same = FALSE)
  }
  pair %>%
    dplyr::mutate(
      list = file,
      reason = dplyr::case_when(
        is.na(bs_old) ~ "participant added",
        is.na(bs_new) ~ "participant removed",
        experimental_strategy_old != experimental_strategy_new ~ "experimental_strategy",
        (tumor_descriptor_old %in% primary_descs) != (tumor_descriptor_new %in% primary_descs) ~ "timepoint",
        new_same & !old_same ~ if (grepl("methyl", file)) "same event as RNA pick" else "same event as DNA pick",
        grepl("\\.(wgs|wgswxspanel)\\.", file) & match_id_new %in% rna_events &
          !match_id_old %in% rna_events ~ "event with RNA",
        dplyr::coalesce(RNA_library_old, "") != dplyr::coalesce(RNA_library_new, "") ~ "RNA library",
        dplyr::coalesce(dkfz_v12_methylation_subclass_score_old, -1) !=
          dplyr::coalesce(dkfz_v12_methylation_subclass_score_new, -1) ~ "methylation score",
        .default = "tie-break")) %>%
    dplyr::select(list, Kids_First_Participant_ID, cohort, bs_old, bs_new, reason)
}

changes <- dplyr::bind_rows(lapply(files, compare_list))
readr::write_tsv(changes, file.path(out_dir, "independent-specimens-changes.tsv"))

summary <- changes %>%
  dplyr::count(list, reason) %>%
  tidyr::pivot_wider(names_from = reason, values_from = n, values_fill = 0)
sizes <- tibble::tibble(list = files) %>%
  dplyr::mutate(rows = vapply(list, function(f) nrow(current[[f]]), integer(1)))
summary <- dplyr::left_join(sizes, summary, by = "list") %>%
  dplyr::mutate(dplyr::across(-c(list, rows), ~ dplyr::coalesce(.x, 0L)))
readr::write_tsv(summary, file.path(out_dir, "independent-specimens-changes-summary.tsv"))
print(as.data.frame(summary), row.names = FALSE)
