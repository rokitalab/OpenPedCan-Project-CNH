#' SQL sources for the release tables
#'
#' The module's names for the shared reader in scripts/utils/opc-data.R: a table is
#' read from data/parquet/<name>.parquet when downloaded, else on demand from the
#' release bucket (OPENPEDCAN_PARQUET_RELEASE, default v15a; OPENPEDCAN_REMOTE=false
#' turns this off), else from the release TSV in data/. The beta values
#' (methyl-beta-values, 15 GB) are not read remotely: steps 00, 08, 10 and 11 need most
#' of the file, so they use data/parquet/ (the CI jobs use the small testing copy).
source(file.path(rprojroot::find_root(rprojroot::has_dir(".git")), "scripts", "utils", "opc-data.R"))
remote_enabled <- opc_remote_enabled
remote_parquet_url <- function(name) opc_url(name)
remote_available <- opc_remote_available
release_parquet <- opc_parquet
release_source <- opc_source
