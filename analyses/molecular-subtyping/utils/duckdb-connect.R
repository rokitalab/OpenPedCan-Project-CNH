#' Open an in-memory duckdb connection
#'
#' Kept for the module's scripts; the shared reader is scripts/utils/opc-data.R.
#' The path comes from the repository root, not `module_dir`: this file is also
#' sourced inside functions (utils/mb-methylation-plots.R), where `source()`
#' evaluates in the global environment and a local `module_dir` is not visible.
source(file.path(rprojroot::find_root(rprojroot::has_dir(".git")), "scripts", "utils", "opc-data.R"))
connect_duckdb <- opc_connect
