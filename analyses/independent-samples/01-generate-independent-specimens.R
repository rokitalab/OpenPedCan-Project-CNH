# 01-generate-independent-specimens.R
#
# Writes the independent specimen lists: one long table,
# results/independent-specimens.tsv (one row per biospecimen and list), and the
# 33 list files of earlier releases, each a filter on that table, with the same
# names and columns, so modules that read them keep working.
#
# Picks (opc-histologies-qc#72):
# - no dependence on row order (#202): candidates are sorted by the preferences
#   below, then by a hash of the biospecimen ID (util/independent-specimens.R)
# - DNA: wgs lists take WGS only; wgswxspanel lists take WGS > WXS > targeted
#   panel (prefer.wgs) or WXS > WGS > panel (prefer.wxs). Then a tumor event
#   (match_id) that has RNA, so that the RNA pick can be of the same event
# Two variants of the RNA, matched DNA and methylation lists (preference column):
#   dna (DNA first; the v15 file names): DNA is picked first, RNA follows it
#   rna (RNA first; files *.prefer.rna.tsv): RNA is picked on its own (primary,
#     then stranded > poly-A stranded > poly-A > exome capture), and DNA
#     (wgswxspanel ... prefer.rna) follows it: the same event as the RNA pick >
#     primary > WGS > WXS > panel > an event with RNA
#   methylation follows the RNA picks of each variant
# - RNA (rnaseqpanel, DNA first): matched to the wgswxspanel primary-plus prefer.wgs picks.
#   A specimen of the same event (match_id) as the DNA pick first, then a primary
#   tumor, then stranded > poly-A stranded > poly-A > exome capture (#171)
# - methylation: matched to the rnaseqpanel primary-plus picks. The same event as
#   the RNA pick first, then a primary tumor, then a tumor class over a control
#   or inflammatory class (CTRL_*, INFLAM_*: normal tissue, often in
#   multi-region autopsy cases; picked only when the participant has nothing
#   else), then the higher DKFZ v12 subclass score (#176)
# - pre-release RNA-Seq lists (from histologies-base.tsv, for the subtyping
#   run): RNA-Seq only, not matched, stranded first
#
# Methylation arrays of one event with high-confidence (score >= 0.8) DKFZ v12
# calls of different tumor subclasses are written to
# results/methyl-subclass-conflicts.tsv for review (#176); the pick still takes
# the higher score.
#
# Usage: Rscript 01-generate-independent-specimens.R [--pre-release-only]
#   --pre-release-only: only the pre-release RNA-Seq lists (RUN_FOR_SUBTYPING=1,
#   before histologies.tsv exists)
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

root_dir <- rprojroot::find_root(rprojroot::has_dir(".git"))
analysis_dir <- file.path(root_dir, "analyses", "independent-samples")
out_dir <- file.path(analysis_dir, "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
source(file.path(analysis_dir, "util", "independent-specimens.R"))

pre_release_only <- "--pre-release-only" %in% commandArgs(trailingOnly = TRUE)
timepoints <- c("primary", "relapse", "primary-plus")
scopes <- c("all-cohorts", "each-cohort")

read_histologies <- function(file) {
  readr::read_tsv(file.path(root_dir, "data", file), guess_max = 100000,
                  show_col_types = FALSE)
}

lists <- list()
add_list <- function(picks, data_type, timepoint, scope,
                     preference = "none", pre_release = FALSE) {
  stopifnot(!anyDuplicated(picks$Kids_First_Biospecimen_ID))
  # histologies-base.tsv has no cancer_group (the pre-release lists)
  if (!"cancer_group" %in% names(picks)) picks$cancer_group <- NA_character_
  lists[[length(lists) + 1]] <<- picks %>%
    dplyr::select(dplyr::all_of(list_columns)) %>%
    dplyr::mutate(data_type = data_type, timepoint = timepoint, scope = scope,
                  preference = preference, pre_release = pre_release)
  invisible(picks)
}

#### Pre-release RNA-Seq lists (histologies-base.tsv) --------------------------
rnaseq_base <- read_histologies("histologies-base.tsv") %>%
  eligible_tumors() %>%
  dplyr::filter(experimental_strategy == "RNA-Seq")
for (tp in timepoints) {
  rnaseq_base %>%
    timepoint_candidates(tp) %>%
    pick_one("Kids_First_Participant_ID",
             dplyr::coalesce(rna_library_rank[RNA_library], 5)) %>%
    add_list("rnaseq", tp, "all-cohorts", pre_release = TRUE)
}

if (!pre_release_only) {
  tumors <- read_histologies("histologies.tsv") %>% eligible_tumors()

  #### DNA ---------------------------------------------------------------------
  rna <- tumors %>%
    dplyr::filter(experimental_strategy %in% c("RNA-Seq", "Targeted Sequencing"),
                  RNA_library %in% names(rna_library_rank))
  dna <- tumors %>%
    dplyr::filter(experimental_strategy %in% c("WGS", "WXS", "Targeted Sequencing"),
                  is.na(RNA_library)) %>%
    # events with RNA are preferred, so that DNA and RNA picks can be of one event
    dplyr::mutate(event_has_rna = match_id %in% rna$match_id)
  strategy_rank <- list(
    wgs = c("WGS" = 1, "WXS" = 2, "Targeted Sequencing" = 3),
    wxs = c("WXS" = 1, "WGS" = 2, "Targeted Sequencing" = 3))

  for (tp in timepoints) {
    # primary-plus falls back to other timepoints per data type, as before
    by_strategy <- dna %>%
      dplyr::group_split(experimental_strategy) %>%
      lapply(timepoint_candidates, timepoint = tp) %>%
      dplyr::bind_rows()
    for (sc in scopes) {
      by_strategy %>%
        dplyr::filter(experimental_strategy == "WGS") %>%
        pick_one(unit_of(sc, "wgs"), !event_has_rna) %>%
        add_list("wgs", tp, sc)
      for (pref in names(strategy_rank)) {
        by_strategy %>%
          pick_one(unit_of(sc, "wgswxspanel"),
                   strategy_rank[[pref]][experimental_strategy], !event_has_rna) %>%
          add_list("wgswxspanel", tp, sc, preference = pref)
      }
    }
  }
  dna_picks <- dplyr::bind_rows(lists) %>%
    dplyr::filter(data_type == "wgswxspanel", timepoint == "primary-plus",
                  preference == "wgs") %>%
    dplyr::left_join(dplyr::select(tumors, Kids_First_Biospecimen_ID, match_id),
                     by = "Kids_First_Biospecimen_ID")

  with_match_id <- function(picks) {
    dplyr::left_join(picks, dplyr::select(tumors, Kids_First_Biospecimen_ID, match_id),
                     by = "Kids_First_Biospecimen_ID")
  }
  picks_of <- function(type, pref) {
    dplyr::bind_rows(lists) %>%
      dplyr::filter(data_type == type, timepoint == "primary-plus", preference == pref) %>%
      with_match_id()
  }

  #### DNA first: RNA matched to the DNA picks ----------------------------------
  for (sc in scopes) {
    for (tp in timepoints) {
      rna %>%
        matched_candidates(dplyr::filter(dna_picks, scope == sc), tp) %>%
        pick_one(unit_of(sc, "rnaseqpanel"),
                 !same_event, !is_primary, rna_library_rank[RNA_library]) %>%
        add_list("rnaseqpanel", tp, sc, preference = "dna")
    }
  }

  #### RNA first: RNA on its own, DNA matched to the RNA picks --------------------
  for (tp in timepoints) {
    rna_tp <- timepoint_candidates(rna, tp)
    for (sc in scopes) {
      rna_tp %>%
        pick_one(unit_of(sc, "rnaseqpanel"), !is_primary, rna_library_rank[RNA_library]) %>%
        add_list("rnaseqpanel", tp, sc, preference = "rna")
    }
  }
  rna_first <- picks_of("rnaseqpanel", "rna")
  for (sc in scopes) {
    for (tp in timepoints) {
      dna %>%
        matched_candidates(dplyr::filter(rna_first, scope == sc), tp) %>%
        pick_one(unit_of(sc, "wgswxspanel"), !same_event, !is_primary,
                 strategy_rank$wgs[experimental_strategy], !event_has_rna) %>%
        add_list("wgswxspanel", tp, sc, preference = "rna")
    }
  }

  #### Methylation, matched to the RNA picks of either variant --------------------
  methyl <- tumors %>%
    dplyr::filter(experimental_strategy == "Methylation") %>%
    dplyr::mutate(
      control = is_control_class(dkfz_v12_methylation_subclass),
      high_confidence = dplyr::coalesce(
        dkfz_v12_methylation_subclass_score >= methyl_high_confidence, FALSE))
  for (pref in c("dna", "rna")) {
    rna_picks <- picks_of("rnaseqpanel", pref)
    for (sc in scopes) {
      for (tp in timepoints) {
        methyl %>%
          matched_candidates(dplyr::filter(rna_picks, scope == sc), tp) %>%
          pick_one(unit_of(sc, "methyl"), !same_event, !is_primary, control,
                   dplyr::desc(dplyr::coalesce(dkfz_v12_methylation_subclass_score, -1))) %>%
          add_list("methyl", tp, sc, preference = pref)
      }
    }
  }

  # arrays of one event with high-confidence calls of different subclasses
  conflicts <- methyl %>%
    dplyr::filter(high_confidence, !control) %>%
    dplyr::filter(dplyr::n_distinct(dkfz_v12_methylation_subclass) > 1,
                  .by = c(Kids_First_Participant_ID, match_id)) %>%
    dplyr::mutate(picked = Kids_First_Biospecimen_ID %in%
                    dplyr::bind_rows(lists)$Kids_First_Biospecimen_ID) %>%
    dplyr::select(Kids_First_Participant_ID, match_id, Kids_First_Biospecimen_ID,
                  cohort, cancer_group, tumor_descriptor,
                  dkfz_v12_methylation_subclass,
                  dkfz_v12_methylation_subclass_score, picked) %>%
    dplyr::arrange(Kids_First_Participant_ID, match_id,
                   dplyr::desc(dkfz_v12_methylation_subclass_score))
  readr::write_tsv(conflicts, file.path(out_dir, "methyl-subclass-conflicts.tsv"))
  message(dplyr::n_distinct(conflicts$Kids_First_Participant_ID, conflicts$match_id),
          " methylation events with high-confidence calls of different subclasses",
          " (results/methyl-subclass-conflicts.tsv)")
}

#### Write the table and the list files -----------------------------------------
table <- dplyr::bind_rows(lists) %>%
  dplyr::arrange(data_type, timepoint, scope, preference, Kids_First_Biospecimen_ID)
readr::write_tsv(table, file.path(
  out_dir,
  if (pre_release_only) "independent-specimens-pre-release.tsv" else "independent-specimens.tsv"))

list_file <- function(data_type, timepoint, scope, preference, pre_release) {
  if (pre_release) return(paste0("independent-specimens.rnaseq.", timepoint, "-pre-release.tsv"))
  paste0("independent-specimens.", data_type, ".", timepoint,
         if (scope == "each-cohort") ".eachcohort",
         # DNA-first RNA and methylation lists keep their v15 names
         if (!preference %in% c("none", "dna")) paste0(".prefer.", preference), ".tsv")
}
table %>%
  dplyr::group_by(data_type, timepoint, scope, preference, pre_release) %>%
  dplyr::group_walk(function(df, key) {
    file <- do.call(list_file, as.list(key))
    out <- dplyr::select(df, dplyr::all_of(list_columns))
    # the pre-release lists have no cancer_group column, as before
    if (key$pre_release) out <- dplyr::select(out, -cancer_group)
    readr::write_tsv(out, file.path(out_dir, file))
    message(sprintf("%6d  %s", nrow(out), file))
  })
