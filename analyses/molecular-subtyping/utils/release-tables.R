#' SQL sources for the release tables
#'
#' The release tables are parquet files (written by scripts/make-parquet.R, listed in
#' <release>/parquet/md5sum-parquet.txt of the data release bucket). A table is read
#' from, in this order:
#'   1. data/parquet/<name>.parquet, when it was downloaded (scripts/download-parquet.sh);
#'   2. the same file in the release bucket, read over HTTPS by duckdb (httpfs): only the
#'      row groups and columns a query needs are fetched, so nothing is downloaded and the
#'      disk space of the tables is saved. Set OPENPEDCAN_REMOTE=false to turn this off;
#'      OPENPEDCAN_URL (default: the OpenPedCan bucket) and OPENPEDCAN_PARQUET_RELEASE
#'      (default v15) pick the files;
#'   3. the release TSV (or RDS) in data/, read as text.
#' The columns have the same names in all three. The beta values
#' (methyl-beta-values, 15 GB) are not read remotely: steps 00, 08, 10 and 11 need most
#' of the file, so they use data/parquet/ (the CI jobs use the small testing copy).

.release_cache <- new.env()

remote_enabled <- function() {
  tolower(Sys.getenv("OPENPEDCAN_REMOTE", "true")) %in% c("true", "1", "yes")
}

remote_parquet_url <- function(name) {
  sprintf("%s/%s/parquet/%s.parquet",
          sub("/+$", "", Sys.getenv("OPENPEDCAN_URL",
                                    "https://s3.amazonaws.com/bti-openaccess-us-east-1-prd-opc")),
          Sys.getenv("OPENPEDCAN_PARQUET_RELEASE", "v15"), name)
}

# whether duckdb can read the bucket (httpfs installs, the bucket answers); asked once
remote_available <- function() {
  if (!is.null(.release_cache$remote_ok)) return(.release_cache$remote_ok)
  ok <- FALSE
  if (remote_enabled()) {
    con <- connect_duckdb()
    ok <- tryCatch({
      DBI::dbGetQuery(con, sprintf("SELECT count(*) AS n FROM read_parquet('%s')",
                                   remote_parquet_url("fusion-dgd")))$n > 0
    }, error = function(e) {
      message("Remote parquet is not available (", conditionMessage(e), ")")
      FALSE
    })
    DBI::dbDisconnect(con, shutdown = TRUE)
  }
  .release_cache$remote_ok <- ok
  ok
}

#' Parquet source of a release table, or NULL when there is none
#'
#' @param name Parquet table name (file name without .parquet).
#' @param root_dir Repository root.
#' @return `read_parquet('<file or URL>')`, or NULL.
release_parquet <- function(name, root_dir) {
  parquet <- file.path(root_dir, "data", "parquet", paste0(name, ".parquet"))
  if (file.exists(parquet)) {
    message("Reading ", name, " from parquet")
    return(sprintf("read_parquet('%s')", normalizePath(parquet)))
  }
  if (remote_available()) {
    message("Reading ", name, " from the release bucket (no local parquet copy)")
    return(sprintf("read_parquet('%s')", remote_parquet_url(name)))
  }
  NULL
}

#' SQL source for a release table
#'
#' Returns the FROM source of a duckdb query: the parquet copy of the table (local, or
#' in the release bucket), otherwise the release TSV read as text.
#'
#' @param name Parquet table name (file name without .parquet).
#' @param tsv_file Release file name in data/ to fall back on.
#' @param root_dir Repository root.
release_source <- function(name, tsv_file, root_dir) {
  src <- release_parquet(name, root_dir)
  if (!is.null(src)) return(src)
  message("Reading ", tsv_file, " (no parquet copy; run scripts/download-parquet.sh)")
  sprintf(paste0("read_csv('%s', delim = '\t', header = true, all_varchar = true,",
                 " sample_size = 100, ignore_errors = true)"),
          file.path(root_dir, "data", tsv_file))
}
