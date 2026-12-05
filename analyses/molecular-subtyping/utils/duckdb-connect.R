#' Open an in-memory duckdb connection
#'
#' duckdb >= 1.5.6 prints a note about its temporary extension directory unless
#' `shared_home` is set; older versions do not have that argument, so it is only
#' passed when it exists. The httpfs extension (for the parquet tables of the release
#' bucket, see utils/release-tables.R) is installed on first use of an https path,
#' unless OPENPEDCAN_REMOTE=false.
connect_duckdb <- function() {
  args <- list()
  if ("shared_home" %in% names(formals(duckdb::duckdb))) {
    args$shared_home <- FALSE
  }
  con <- DBI::dbConnect(do.call(duckdb::duckdb, args))
  if (tolower(Sys.getenv("OPENPEDCAN_REMOTE", "true")) %in% c("true", "1", "yes")) {
    try(DBI::dbExecute(con, "SET autoinstall_known_extensions = true"), silent = TRUE)
  }
  con
}
