#' The arrays of the beta value matrix with their biospecimen IDs
#'
#' data/parquet/methyl-beta-values.parquet names most arrays by Kids_First_Biospecimen_ID
#' and some by their Sentrix ID (barcode_position, for example 207211180067_R01C01).
#' input/bti_methylation_classifications.tsv has both (Bioassay_ID, sentrix_id), so the
#' Sentrix columns are given their biospecimen ID. Select the columns with
#' `beta_select_columns()` to read the arrays under one ID.
#'
#' @param con duckdb connection
#' @param src the table expression, for example "read_parquet('<file>')"
#' @param bti_file input/bti_methylation_classifications.tsv
#' @return tibble with `column` (name in the matrix) and `array_id` (biospecimen ID)
beta_array_columns <- function(con, src, bti_file) {
  columns <- setdiff(DBI::dbGetQuery(con, sprintf("DESCRIBE SELECT * FROM %s", src))$column_name,
                     "Probe_ID")
  sentrix <- readr::read_tsv(bti_file, col_select = c(Bioassay_ID, sentrix_id),
                             show_col_types = FALSE)
  arrays <- dplyr::tibble(column = columns) %>%
    dplyr::left_join(sentrix, by = c("column" = "sentrix_id")) %>%
    dplyr::transmute(column, array_id = dplyr::coalesce(Bioassay_ID, column))
  stopifnot(!anyDuplicated(arrays$array_id))
  arrays
}

#' SQL select list of the arrays of `arrays` (from beta_array_columns), each named by
#' its biospecimen ID; `prefix` is a table alias such as "s."
beta_select_columns <- function(arrays, prefix = "") {
  paste(sprintf('%s"%s" AS "%s"', prefix, arrays$column, arrays$array_id), collapse = ", ")
}
