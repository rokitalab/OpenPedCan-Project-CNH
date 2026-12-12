#' Open an in-memory duckdb connection
#'
#' Kept for the module's scripts; the shared reader is scripts/utils/opc-data.R
#' (sourced here, it needs `module_dir`).
source(file.path(module_dir, "..", "..", "scripts", "utils", "opc-data.R"))
connect_duckdb <- opc_connect
