# The sex used for the chrX and chrY calls of each tumor
#
# Tumors without a germline sex estimate (NA or "Unknown", any sequencing
# strategy) take the germline_sex_estimate of a WGS tumor of the same
# participant or, if there is none, reported_gender (ticket-tracker #177;
# #191). Tumors with neither keep NA. Other rows are unchanged.
#
# The same rule is in merged_to_individual_files.py of copy_number_consensus_call
# (the male WGS tumors of the consensus); change both together.
#
# histologies_df needs Kids_First_Participant_ID, Kids_First_Biospecimen_ID,
# sample_type, experimental_strategy, germline_sex_estimate and reported_gender.
fill_germline_sex <- function(histologies_df) {
  no_estimate <- histologies_df$sample_type == "Tumor" &
    (is.na(histologies_df$germline_sex_estimate) |
       histologies_df$germline_sex_estimate == "Unknown")

  # the participant's WGS estimate, for the participants that need one
  wgs_sex <- histologies_df %>%
    dplyr::filter(
      Kids_First_Participant_ID %in% histologies_df$Kids_First_Participant_ID[no_estimate],
      experimental_strategy == "WGS", sample_type == "Tumor",
      germline_sex_estimate %in% c("Male", "Female")
    ) %>%
    dplyr::distinct(Kids_First_Participant_ID, wgs_sex = germline_sex_estimate)
  # one estimate per participant (several WGS tumors must agree), or the join
  # below would duplicate the participant's rows
  stopifnot(!anyDuplicated(wgs_sex$Kids_First_Participant_ID))

  histologies_df %>%
    dplyr::mutate(.no_estimate = no_estimate) %>%
    dplyr::left_join(wgs_sex, by = "Kids_First_Participant_ID") %>%
    dplyr::mutate(
      germline_sex_estimate = dplyr::case_when(
        !.no_estimate ~ as.character(germline_sex_estimate),
        !is.na(wgs_sex) ~ wgs_sex,
        reported_gender %in% c("Male", "Female") ~ reported_gender,
        .default = NA_character_
      )
    ) %>%
    dplyr::select(-.no_estimate, -wgs_sex)
}
