#' Read OpenPedCan release tables on demand
#'
#' Shared reader for the analysis modules (and the seed of the OpenPedCanData
#' package, #201). Source it from a module with
#'   source(file.path(root_dir, "scripts", "utils", "opc-data.R"))
#'
#' Release tables are parquet files in the data release bucket, in the release folder
#' with the other release files and listed in its md5sum.txt (written by
#' scripts/make-parquet.R; v15 and the testing release: <release>/parquet/).
#' Nothing has to be downloaded before a module runs:
#'
#'   * opc_source(name, tsv_file) gives the FROM source of a duckdb query. It uses
#'     data/parquet/<name>.parquet when it is there, else reads the file in the bucket
#'     over HTTPS (duckdb httpfs fetches only the row groups and columns a query needs),
#'     else the release TSV in data/.
#'   * read_table(name) reads a release table (a MAF, the fusion, SV, copy number status
#'     and proteomics tables) into a tibble, as read_tsv() did with the release TSV. From
#'     v15a a release lists these tables as parquet only: data/parquet/<name>.parquet
#'     (downloaded by download-data.sh), else the release TSV in data/ (older releases),
#'     else the parquet file in the bucket. read_table_file(path) does the same for a
#'     module option that names a release TSV (--maf data/<table>.maf.tsv.gz).
#'   * read_matrix(name) reads a genes (or transcripts) x biospecimens matrix into the
#'     data.frame the release RDS used to hold. With `rows` or `cols` it reads only those,
#'     remotely if there is no local copy. Without them it needs the whole file, so the
#'     file is downloaded once into data/<release>/ with its md5 checked
#'     (scripts/download-parquet.sh) and linked in data/parquet/; later runs read the
#'     local copy. A release RDS in data/ (the CI testing release, or older releases) is
#'     used when there is no local parquet copy.
#'
#' Environment:
#'   OPENPEDCAN_URL               bucket URL (default: the OpenPedCan bucket)
#'   OPENPEDCAN_PARQUET_RELEASE   release of the parquet files (default v15a)
#'   OPENPEDCAN_REMOTE=false      never read or download from the bucket

opc_default_url <- "https://s3.amazonaws.com/bti-openaccess-us-east-1-prd-opc"

.opc_cache <- new.env()

opc_release <- function() {
  Sys.getenv("OPENPEDCAN_PARQUET_RELEASE", "v15a")
}

opc_remote_enabled <- function() {
  tolower(Sys.getenv("OPENPEDCAN_REMOTE", "true")) %in% c("true", "1", "yes")
}

# From v15a the parquet files are in the release folder with the other release files;
# v15 and the testing release keep them in <release>/parquet/
opc_url <- function(name, release = opc_release()) {
  sub_dir <- if (release %in% c("v15", "testing")) "parquet/" else ""
  sprintf("%s/%s/%s%s.parquet",
          sub("/+$", "", Sys.getenv("OPENPEDCAN_URL", opc_default_url)), release,
          sub_dir, opc_table_name(name))
}

#' In-memory duckdb connection
#'
#' duckdb >= 1.5.6 prints a note about its temporary extension directory unless
#' `shared_home` is set; older versions do not have that argument. httpfs is installed
#' on the first https path unless OPENPEDCAN_REMOTE=false.
opc_connect <- function() {
  args <- list()
  if ("shared_home" %in% names(formals(duckdb::duckdb))) {
    args$shared_home <- FALSE
  }
  con <- DBI::dbConnect(do.call(duckdb::duckdb, args))
  if (opc_remote_enabled()) {
    try(DBI::dbExecute(con, "SET autoinstall_known_extensions = true"), silent = TRUE)
  }
  con
}

# whether duckdb can read the bucket (httpfs installs, the release is there); asked once
opc_remote_available <- function() {
  key <- paste0("remote_ok_", opc_release())
  if (!is.null(.opc_cache[[key]])) return(.opc_cache[[key]])
  ok <- FALSE
  if (opc_remote_enabled()) {
    con <- opc_connect()
    ok <- tryCatch({
      DBI::dbGetQuery(con, sprintf("SELECT count(*) AS n FROM read_parquet('%s')",
                                   opc_url("fusion-dgd")))$n > 0
    }, error = function(e) {
      message("Remote parquet (", opc_release(), ") is not available: ",
              conditionMessage(e))
      FALSE
    })
    DBI::dbDisconnect(con, shutdown = TRUE)
  }
  .opc_cache[[key]] <- ok
  ok
}

# release RDS names of the TCGA and GTEx matrices start with "tcga_" / "gtex_"; their
# parquet tables with "tcga-" / "gtex-"
opc_table_name <- function(name) sub("^(tcga|gtex)_", "\\1-", name)

# release RDS of a table in data/ (either spelling), or NULL
opc_rds <- function(name, root_dir) {
  names <- unique(c(name, sub("^(tcga|gtex)-", "\\1_", name)))
  paths <- file.path(root_dir, "data", paste0(names, ".rds"))
  paths <- paths[file.exists(paths)]
  if (length(paths)) paths[1] else NULL
}

opc_local_parquet <- function(name, root_dir) {
  name <- opc_table_name(name)
  path <- file.path(root_dir, "data", "parquet", paste0(name, ".parquet"))
  if (file.exists(path)) normalizePath(path) else NULL
}

#' `read_parquet('<local file or URL>')` for a release table, or NULL when there is none
opc_parquet <- function(name, root_dir) {
  local <- opc_local_parquet(name, root_dir)
  if (!is.null(local)) {
    message("Reading ", name, " from data/parquet")
    return(sprintf("read_parquet('%s')", local))
  }
  if (opc_remote_available()) {
    message("Reading ", name, " from the ", opc_release(), " release bucket (on demand)")
    return(sprintf("read_parquet('%s')", opc_url(name)))
  }
  NULL
}

#' FROM source of a duckdb query for a release table: parquet (local or remote), else
#' the release TSV in data/ read as text
opc_source <- function(name, tsv_file, root_dir) {
  src <- opc_parquet(name, root_dir)
  if (!is.null(src)) return(src)
  message("Reading ", tsv_file, " (no parquet copy)")
  sprintf(paste0("read_csv('%s', delim = '\t', header = true, all_varchar = true,",
                 " sample_size = 100, ignore_errors = true)"),
          file.path(root_dir, "data", tsv_file))
}

#' Download one parquet table into data/<release>/ (md5 checked) and link it in
#' data/parquet; returns the local path
opc_fetch <- function(name, root_dir) {
  local <- opc_local_parquet(name, root_dir)
  if (!is.null(local)) return(local)
  if (!opc_remote_enabled()) {
    stop(name, ".parquet is not in data/parquet and OPENPEDCAN_REMOTE=false; run ",
         "OPENPEDCAN_RELEASE=", opc_release(), " bash scripts/download-parquet.sh ", name)
  }
  message("Downloading ", name, ".parquet (", opc_release(), ") once into data/",
          opc_release())
  status <- system2("bash", c(file.path(root_dir, "scripts", "download-parquet.sh"), name),
                    env = c(paste0("OPENPEDCAN_RELEASE=", opc_release()),
                            paste0("OPENPEDCAN_URL=",
                                   Sys.getenv("OPENPEDCAN_URL", opc_default_url))))
  local <- opc_local_parquet(name, root_dir)
  if (status != 0 || is.null(local)) stop("Download of ", name, ".parquet failed")
  local
}

#' Table name of a release file name: snv-consensus-plus-hotspots.maf.tsv.gz ->
#' snv-consensus-plus-hotspots, fusion-putative-oncogenic.tsv -> fusion-putative-oncogenic
opc_file_table <- function(file) {
  sub("(\\.maf)?\\.(tsv|txt)(\\.gz)?$|\\.parquet$", "", basename(file))
}

#' Read a release table into a tibble
#'
#' @param name Table name, e.g. "snv-consensus-plus-hotspots" (a file name such as
#'   "snv-consensus-plus-hotspots.maf.tsv.gz" works too).
#' @param root_dir Repository root.
#' @param columns Optional columns to read (all by default).
#' @param where Optional SQL condition, e.g. "Hugo_Symbol IN ('TP53', 'NF1')".
#' @return A tibble. Columns have the parquet types (detected over the whole file, NA
#'   and empty fields are missing values); with the TSV fallback, read_tsv()'s guesses.
read_table <- function(name, root_dir, columns = NULL, where = NULL) {
  name <- opc_file_table(name)
  local <- opc_local_parquet(name, root_dir)
  src <- if (!is.null(local)) {
    message("Reading ", name, " from data/parquet")
    sprintf("read_parquet('%s')", local)
  } else {
    tsv <- list.files(file.path(root_dir, "data"),
                      pattern = paste0("^", gsub("([.+])", "\\\\\\1", name),
                                       "(\\.maf)?\\.tsv(\\.gz)?$"))
    if (length(tsv)) return(read_table_tsv(file.path(root_dir, "data", tsv[1]), columns,
                                           where))
    p <- opc_parquet(name, root_dir)
    if (is.null(p)) stop("No local or remote copy of ", name, ".parquet; run ",
                         "bash download-data.sh")
    p
  }
  query_table(src, columns, where)
}

#' Read a table given as a file path (a module option such as --maf)
#'
#' An existing file is read as it is: a .parquet file with duckdb, a TSV with read_tsv()
#' (a module's own results, or a release TSV of an older release). A missing release
#' TSV, for example data/snv-consensus-plus-hotspots.maf.tsv.gz in v15a, which lists the
#' table as parquet only, is read with read_table() under its table name. Only a path in
#' data/ gets this: any other missing file is an error.
read_table_file <- function(path, root_dir, columns = NULL, where = NULL) {
  if (file.exists(path) && grepl("\\.parquet$", path)) {
    message("Reading ", path)
    return(query_table(sprintf("read_parquet('%s')", normalizePath(path)), columns, where))
  }
  if (file.exists(path)) return(read_table_tsv(path, columns, where))
  # normalize the folder, not the file, which does not exist
  data_dir <- normalizePath(file.path(root_dir, "data"), mustWork = FALSE)
  path_dir <- normalizePath(dirname(path), mustWork = FALSE)
  if (path_dir != data_dir && !startsWith(path_dir, paste0(data_dir, "/"))) {
    stop("File not found: ", path)
  }
  read_table(opc_file_table(path), root_dir, columns = columns, where = where)
}

# a TSV with read_tsv() (where: applied with duckdb on the read rows)
read_table_tsv <- function(path, columns = NULL, where = NULL) {
  message("Reading ", path)
  df <- readr::read_tsv(path, col_select = if (is.null(columns)) dplyr::everything()
                                           else dplyr::all_of(columns),
                        guess_max = 100000, show_col_types = FALSE, progress = FALSE)
  if (is.null(where)) return(df)
  con <- opc_connect()
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)
  duckdb::duckdb_register(con, "tsv_rows", df)
  tibble::as_tibble(DBI::dbGetQuery(con, paste("SELECT * FROM tsv_rows WHERE", where)))
}

# SELECT columns FROM src WHERE where, as a tibble
query_table <- function(src, columns = NULL, where = NULL) {
  con <- opc_connect()
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)
  select <- if (is.null(columns)) "*" else paste(sql_ident(columns), collapse = ", ")
  sql <- sprintf("SELECT %s FROM %s%s", select, src,
                 if (is.null(where)) "" else paste(" WHERE", where))
  tibble::as_tibble(DBI::dbGetQuery(con, sql))
}

sql_quote <- function(x) paste0("'", gsub("'", "''", x), "'")
sql_ident <- function(x) paste0('"', gsub('"', '""', x), '"')

#' Read a release matrix
#'
#' @param name Table name, e.g. "gene-expression-rsem-tpm-collapsed".
#' @param root_dir Repository root.
#' @param rows Optional row IDs to keep: gene symbols. In the isoform table,
#'   gene_symbol holds transcript names (DHRSX-201); a gene symbol (DHRSX) keeps all
#'   of its transcripts, a transcript name keeps that one.
#' @param cols Optional biospecimen IDs to keep; IDs not in the table are dropped.
#' @return As the release RDS: for genes x biospecimens matrices a data.frame with gene
#'   symbols as row names and one column per biospecimen; for the isoform table
#'   transcript_id and gene_symbol columns, then one per biospecimen. Rows are in the
#'   parquet order (sorted by gene symbol), not the RDS order; index by name.
read_matrix <- function(name, root_dir, rows = NULL, cols = NULL) {
  name <- opc_table_name(name)
  local <- opc_local_parquet(name, root_dir)
  rds <- opc_rds(name, root_dir)
  if (is.null(local) && !is.null(rds)) {
    message("Reading ", basename(rds), " (no parquet copy in data/parquet)")
    return(filter_matrix(as.data.frame(readRDS(rds), check.names = FALSE), rows, cols))
  }
  src <- if (!is.null(local)) {
    sprintf("read_parquet('%s')", local)
  } else if (is.null(rows) && is.null(cols)) {
    sprintf("read_parquet('%s')", opc_fetch(name, root_dir))
  } else {
    p <- opc_parquet(name, root_dir)
    if (is.null(p)) stop("No local or remote copy of ", name, ".parquet")
    p
  }
  query_matrix(src, rows, cols)
}

# rows and columns of an in-memory matrix, as query_matrix() selects them
filter_matrix <- function(mat, rows = NULL, cols = NULL) {
  key <- intersect(c("transcript_id", "gene_symbol"), colnames(mat))
  if (!is.null(rows)) {
    # the isoform table's gene_symbol holds transcript names (DHRSX-201): match the
    # name or its gene part
    keep <- if ("gene_symbol" %in% key) {
      mat$gene_symbol %in% rows | sub("-[0-9]+$", "", mat$gene_symbol) %in% rows
    } else rownames(mat) %in% rows
    mat <- mat[keep, , drop = FALSE]
  }
  if (!is.null(cols)) {
    mat <- mat[, c(key, intersect(cols, setdiff(colnames(mat), key))), drop = FALSE]
  }
  mat
}

# read a parquet matrix (FROM source `src`) into the release RDS layout
query_matrix <- function(src, rows = NULL, cols = NULL) {
  con <- opc_connect()
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)
  all_cols <- DBI::dbGetQuery(con, sprintf("DESCRIBE SELECT * FROM %s", src))$column_name
  key <- intersect(c("transcript_id", "gene_symbol"), all_cols)
  if (length(key) == 0) stop(src, " has no gene_symbol column; not a release matrix")
  select <- if (is.null(cols)) "*" else
    paste(sql_ident(c(key, intersect(cols, setdiff(all_cols, key)))), collapse = ", ")
  in_rows <- paste(sql_quote(unique(rows)), collapse = ", ")
  where <- if (is.null(rows)) "" else if ("transcript_id" %in% key) {
    # transcript names (DHRSX-201) in gene_symbol: match the name or its gene part
    sprintf(" WHERE gene_symbol IN (%s) OR regexp_replace(gene_symbol, '-[0-9]+$', '') IN (%s)",
            in_rows, in_rows)
  } else sprintf(" WHERE gene_symbol IN (%s)", in_rows)
  mat <- DBI::dbGetQuery(con, sprintf("SELECT %s FROM %s%s", select, src, where))
  if (identical(key, "gene_symbol")) {
    rownames(mat) <- mat$gene_symbol
    mat$gene_symbol <- NULL
  }
  mat
}

#' Biospecimen columns of a release matrix (reads the parquet footer only)
matrix_samples <- function(name, root_dir) {
  ids <- matrix_ids(name, root_dir, rows = FALSE)
  ids$samples
}

#' Row IDs of a release matrix (gene symbols, or Probe_ID for methylation; one column
#' is read)
matrix_genes <- function(name, root_dir) {
  matrix_ids(name, root_dir, rows = TRUE)$rows
}

matrix_ids <- function(name, root_dir, rows = TRUE) {
  name <- opc_table_name(name)
  keys <- c("transcript_id", "gene_symbol", "Probe_ID")
  rds <- opc_rds(name, root_dir)
  if (is.null(opc_local_parquet(name, root_dir)) && !is.null(rds)) {
    mat <- readRDS(rds)
    key <- intersect(c("gene_symbol", "Probe_ID"), colnames(mat))
    return(list(samples = setdiff(colnames(mat), keys),
                rows = if (!rows) NULL else if (length(key)) unique(mat[[key[1]]])
                       else unique(rownames(mat))))
  }
  src <- opc_parquet(name, root_dir)
  if (is.null(src)) stop("No local or remote copy of ", name, ".parquet")
  con <- opc_connect()
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)
  cols <- DBI::dbGetQuery(con, sprintf("DESCRIBE SELECT * FROM %s", src))$column_name
  key <- intersect(c("gene_symbol", "Probe_ID"), cols)[1]
  list(samples = setdiff(cols, keys),
       rows = if (rows) DBI::dbGetQuery(con, sprintf("SELECT DISTINCT %s AS id FROM %s",
                                                     sql_ident(key), src))$id)
}

#' Read a matrix given as a file path (a module option such as --expr)
#'
#' An existing .rds or .parquet file is read as it is (a release RDS of the CI testing
#' release or an older release, or a module's own file). A missing release file, for
#' example data/gene-expression-rsem-tpm-collapsed.rds in v15a, which ships parquet
#' only, is read with read_matrix() under its table name.
read_matrix_file <- function(path, root_dir, rows = NULL, cols = NULL) {
  if (file.exists(path) && grepl("\\.rds$", path, ignore.case = TRUE)) {
    message("Reading ", path)
    return(filter_matrix(as.data.frame(readRDS(path), check.names = FALSE), rows, cols))
  }
  if (file.exists(path) && grepl("\\.parquet$", path)) {
    message("Reading ", path)
    return(query_matrix(sprintf("read_parquet('%s')", normalizePath(path)), rows, cols))
  }
  read_matrix(sub("\\.(rds|parquet)$", "", basename(path), ignore.case = TRUE), root_dir,
              rows = rows, cols = cols)
}
