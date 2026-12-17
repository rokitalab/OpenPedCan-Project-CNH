# independent-specimens.R
#
# Functions to pick one specimen per participant (or per participant and
# cohort, or participant, cohort and cancer group) for each independent
# specimen list. The picks do not depend on the row order of the histologies
# (#202): candidates are sorted by explicit preferences, and remaining ties are
# broken by a hash of the biospecimen ID, so a pick only changes when the
# participant's own specimens change. The design follows
# rokitalab/opc-histologies-qc#72, where this code moves from v16.

primary_descs <- c("Initial CNS Tumor", "Primary Tumor")
relapse_descs <- c("Recurrence", "Relapse", "Progressive",
                   "Progressive Disease Post-Mortem", "Deceased")

# RNA library preference (#171): total RNA stranded first. The names of
# opc-histologies-qc (from v15a: total RNA stranded, exome capture) and of v15 and
# earlier (stranded, exome_capture; v15 also has 10 rows spelled exome capture)
rna_library_rank <- c("total RNA stranded" = 1, "stranded" = 1, "poly-A stranded" = 2,
                      "poly-A" = 3, "exome capture" = 4, "exome_capture" = 4)

# DKFZ v12 subclass score from which a methylation call is high confidence (#176)
methyl_high_confidence <- 0.8

# DKFZ v12 classes of non-tumor tissue (control tissue, inflammatory
# environment, often normal tissue in multi-region autopsy cases). An array with
# one of these calls is picked only when the participant has no array with a
# tumor call among the candidates
is_control_class <- function(subclass) {
  grepl("^(CTRL|INFLAM)_", subclass)
}

# A rank for ties that does not depend on row order: md5 of the biospecimen ID
# with a fixed salt (changing the salt reshuffles every tie)
tie_break <- function(biospecimen_id, salt = "opc-independent-specimens") {
  vapply(paste0(salt, biospecimen_id), digest::digest, character(1),
         algo = "md5", serialize = FALSE, USE.NAMES = FALSE)
}

# Tumor specimens that can be picked: no cell lines or patient-derived xenografts, no metastatic
# secondary tumors
eligible_tumors <- function(histology_df) {
  histology_df %>%
    dplyr::filter(sample_type == "Tumor",
                  !composition %in% c("Derived Cell Line", "PDX", "Patient Derived Xenograft"),
                  !grepl("Metastatic secondary tumors", pathology_diagnosis,
                         fixed = TRUE)) %>%
    dplyr::mutate(tie = tie_break(Kids_First_Biospecimen_ID))
}

# Candidates of one timepoint. primary-plus: primary tumors, and every tumor of
# a participant with no primary tumor among df (the specimens of the data type
# being picked, as before)
timepoint_candidates <- function(df, timepoint = c("primary", "relapse", "primary-plus")) {
  timepoint <- match.arg(timepoint)
  df <- dplyr::mutate(df, is_primary = tumor_descriptor %in% primary_descs)
  switch(timepoint,
         primary = dplyr::filter(df, is_primary),
         relapse = dplyr::filter(df, tumor_descriptor %in% relapse_descs),
         `primary-plus` = df %>%
           dplyr::filter(is_primary | !any(is_primary),
                         .by = Kids_First_Participant_ID))
}

# One specimen per unit: sort by the preference columns (smaller first; FALSE
# before TRUE for logicals, so pass preferences as "is not preferred"), then by
# the tie-break, and keep the first row of each unit
pick_one <- function(df, unit, ...) {
  df %>%
    dplyr::arrange(..., tie) %>%
    dplyr::distinct(dplyr::across(dplyr::all_of(unit)), .keep_all = TRUE)
}

# The units of the lists (as in v15): one per participant for the all-cohorts
# lists; each-cohort lists are one per participant, cohort and cancer group,
# except the wgswxspanel lists, which are one per participant and cohort
unit_of <- function(scope, data_type) {
  if (scope == "all-cohorts") return("Kids_First_Participant_ID")
  if (data_type == "wgswxspanel") return(c("Kids_First_Participant_ID", "cohort"))
  c("Kids_First_Participant_ID", "cohort", "cancer_group")
}

# Matched picks: the specimens of participants in the list `matched_to` (the
# DNA picks for RNA, the RNA picks for methylation), any of their tumors, plus,
# for participants not in it, the candidates of the timepoint. A specimen of the
# same event (match_id) as the participant's pick in `matched_to` is preferred,
# then a primary tumor.
matched_candidates <- function(df, matched_to, timepoint) {
  in_list <- df$Kids_First_Participant_ID %in% matched_to$Kids_First_Participant_ID
  matched <- df[in_list, ] %>%
    dplyr::mutate(is_primary = tumor_descriptor %in% primary_descs)
  # primary and relapse lists keep only that timepoint, as before
  if (timepoint == "primary") matched <- dplyr::filter(matched, is_primary)
  if (timepoint == "relapse") matched <- dplyr::filter(matched, tumor_descriptor %in% relapse_descs)
  only <- timepoint_candidates(df[!in_list, ], timepoint)
  same_event <- matched_to %>%
    dplyr::distinct(Kids_First_Participant_ID, pick_match_id = match_id)
  dplyr::bind_rows(matched, only) %>%
    dplyr::left_join(
      same_event %>% dplyr::mutate(same_event = TRUE),
      by = c("Kids_First_Participant_ID", "match_id" = "pick_match_id")) %>%
    dplyr::mutate(same_event = dplyr::coalesce(same_event, FALSE))
}

list_columns <- c("Kids_First_Participant_ID", "Kids_First_Biospecimen_ID",
                  "cohort", "cancer_group", "experimental_strategy",
                  "tumor_descriptor")
