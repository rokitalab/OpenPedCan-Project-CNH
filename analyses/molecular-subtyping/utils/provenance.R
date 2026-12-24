#' Provenance helpers shared by the subtyping scripts
#'
#' Notes use a vocabulary of their own (the legacy Notes strings are not
#' reused); `subtype_source` is the coded origin of the subtype.

#' Read the manual review table
#'
#' input/manual_subtype_review.tsv holds subtypes set by a pathology report or a
#' clinical review, keyed on sample_id. A TARGET or GMKF neuroblastoma sample_id
#' (such as 01) is shared by many participants: Kids_First_Participant_ID limits the
#' row to one of them, and is empty otherwise. Reviews have the highest precedence;
#' the automated call is kept in `automated_subtype`.
#'
#' @param module_dir The module directory.
#' @return sample_id, manual_participant, manual_subtype, manual_source and manual_note.
read_manual_review <- function(module_dir) {
  manual_review <- read_tsv(file.path(module_dir, "input", "manual_subtype_review.tsv"),
                            col_types = cols(.default = "c")) %>%
    transmute(sample_id, manual_participant = Kids_First_Participant_ID,
              manual_subtype = molecular_subtype,
              manual_source = source, manual_note = note)
  stopifnot(!anyDuplicated(manual_review[c("sample_id", "manual_participant")]))
  manual_review
}

#' Add the manual review of each tumor
#'
#' Joined by sample_id, and by participant for the reviews that name one.
#'
#' @param df A table with match_id (it starts with the participant) and sample_id.
#' @param manual_review The table of read_manual_review().
attach_manual_review <- function(df, manual_review) {
  by_participant <- manual_review %>% filter(!is.na(manual_participant))
  key <- paste(by_participant$manual_participant, by_participant$sample_id, sep = "_")
  if (any(by_participant$sample_id %in%
          manual_review$sample_id[is.na(manual_review$manual_participant)])) {
    stop("a sample_id is reviewed both with and without a participant")
  }
  review <- manual_review %>%
    mutate(review_key = if_else(is.na(manual_participant), sample_id,
                                paste(manual_participant, sample_id, sep = "_"))) %>%
    select(-sample_id, -manual_participant)
  df$review_key <- df$sample_id
  for (k in key) df$review_key[startsWith(df$match_id, paste0(k, "_"))] <- k
  df %>%
    left_join(review, by = "review_key") %>%
    select(-review_key)
}

#' match_id for each manually reviewed sample (tumor rows of histologies-base)
reviewed_tumor_ids <- function(manual_review, root_dir) {
  read_tsv(file.path(root_dir, "data", "histologies-base.tsv"),
           guess_max = 100000, show_col_types = FALSE) %>%
    filter(sample_type == "Tumor", !is.na(match_id),
           sample_id %in% manual_review$sample_id) %>%
    left_join(distinct(manual_review, sample_id, manual_participant), by = "sample_id",
              relationship = "many-to-many") %>%
    filter(is.na(manual_participant) | manual_participant == Kids_First_Participant_ID) %>%
    distinct(sample_id, manual_participant, match_id, Kids_First_Participant_ID) %>%
    # one tumor per review (a sample_id can have a review for each of its participants)
    group_by(sample_id, manual_participant) %>%
    slice(1) %>%
    ungroup()
}

#' Notes text from the source of a subtype
#'
#' @param subtype_source The coded source.
#' @param molecular_subtype The subtype label (used to tell ETMR from the other
#'   embryonal rules).
#' @param manual_source The source of a manual review (the free-text review has its
#'   own wording).
subtype_notes <- function(subtype_source, molecular_subtype, manual_source = NA_character_) {
  case_when(
    subtype_source == "manual review" & manual_source %in% "pathology free text" ~
      "Subtype from manual review of pathology free text diagnosis",
    subtype_source == "manual review" ~
      "Subtype from manual review of pathology report",
    subtype_source == "methylation" ~ "Subtype from methylation",
    subtype_source == "lesion overrides methylation" ~
      "Subtype from lesion, overriding methylation",
    subtype_source %in% c("lesion fallback", "LGG lesion", "SMARCB1 focal loss") ~
      "Subtype from lesion",
    subtype_source == "lesion negative" ~
      "Subtype by exclusion, no H3 or IDH variant",
    subtype_source == "expression classifier" ~
      "Subtype from expression classifier",
    subtype_source == "pathology free text" ~
      "Subtype from pathology free text diagnosis",
    subtype_source == "pathology diagnosis" ~
      "Subtype from pathology diagnosis and primary site",
    subtype_source == "EWSR1 fusion" ~ "Subtype from EWSR1 fusion",
    subtype_source == "MYCN copy number" ~ "Subtype from MYCN copy number",
    subtype_source == "MYCN expression" ~ "Subtype from MYCN expression",
    subtype_source == "clinical MYCN status" ~ "Subtype from clinical MYCN status",
    subtype_source == "embryonal rules" &
      str_detect(replace_na(molecular_subtype, ""), "^ETMR") ~
      "Subtype from fusion, copy number and expression",
    subtype_source == "embryonal rules" ~
      "Subtype by exclusion, embryonal diagnosis",
    TRUE ~ NA_character_
  )
}
