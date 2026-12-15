# The sex used for the chrX and chrY calls of each tumor
#
# Only a germline_sex_estimate made from WGS is used: a tumor (any sequencing
# strategy) takes the estimate of a WGS sample (tumor or normal) of the same
# participant. A participant without one (WXS or panel only, or no WGS
# estimate) takes reported_gender; their WXS or panel estimate is not used
# (ticket-tracker #177; #191). Tumors with neither keep NA. Normal rows are
# unchanged.
#
# The same rule is in merged_to_individual_files.py of copy_number_consensus_call
# (the male WGS tumors of the consensus); change both together.
#
# histologies_df needs Kids_First_Participant_ID, sample_type,
# experimental_strategy, germline_sex_estimate and reported_gender.
fill_germline_sex <- function(histologies_df) {
  wgs_sex <- histologies_df %>%
    dplyr::filter(experimental_strategy == "WGS",
                  germline_sex_estimate %in% c("Male", "Female")) %>%
    dplyr::distinct(Kids_First_Participant_ID, wgs_sex = germline_sex_estimate)
  # one estimate per participant (the WGS samples must agree), or the join
  # below would duplicate the participant's rows
  stopifnot(!anyDuplicated(wgs_sex$Kids_First_Participant_ID))

  histologies_df %>%
    dplyr::left_join(wgs_sex, by = "Kids_First_Participant_ID") %>%
    dplyr::mutate(
      germline_sex_estimate = dplyr::case_when(
        sample_type != "Tumor" ~ as.character(germline_sex_estimate),
        !is.na(wgs_sex) ~ wgs_sex,
        reported_gender %in% c("Male", "Female") ~ reported_gender,
        .default = NA_character_
      )
    ) %>%
    dplyr::select(-wgs_sex)
}
