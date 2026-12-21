# Shared helpers of 01-select-samples.R and 02-subset-files.R

suppressPackageStartupMessages({
  library(tidyverse)
  library(DBI)
  library(duckdb)
})

root_dir <- rprojroot::find_root(rprojroot::has_dir(".git"))
module_dir <- file.path(root_dir, "analyses", "create-subset-files")
results_dir <- file.path(module_dir, "results")

# Release folders: files are read from data/<release>/, and from data/<fallback>/
# when the release folder does not have them (v15a ships most tables unchanged from
# v15 and the release folder is still being staged; every fallback is reported).
release_dirs <- function(release, fallback) {
  file.path(root_dir, "data", unique(c(release, fallback[nzchar(fallback)])))
}

resolve_file <- function(file, dirs, required = TRUE) {
  hits <- file.path(dirs, file)
  hit <- hits[file.exists(hits)][1]
  if (is.na(hit)) {
    if (required) stop(file, " is in none of ", paste(dirs, collapse = ", "))
    return(NA_character_)
  }
  if (dirname(hit) != dirs[1]) message("  ", file, ": from ", basename(dirname(hit)))
  normalizePath(hit)
}

# The files to subset (input/subset-files.tsv), with wildcards expanded against the
# release folder
read_spec <- function(dirs) {
  spec <- read_tsv(file.path(module_dir, "input", "subset-files.tsv"),
                   col_types = cols(.default = "c", matched = "l"), na = "")
  spec %>%
    mutate(file = map(file, function(f) {
      if (!str_detect(f, fixed("*"))) return(f)
      found <- unique(unlist(map(dirs, ~ list.files(.x, pattern = glob2rx(f)))))
      if (length(found) == 0) stop("No file matches ", f)
      sort(found)
    })) %>%
    unnest(file) %>%
    # a table with a parquet copy is read (and released) as parquet only, so its TSV
    # need not be there
    mutate(source = map2_chr(file, parquet, function(f, p) {
             if (!is.na(p)) return(NA_character_)
             resolve_file(f, dirs)
           }),
           parquet_source = map_chr(parquet, function(p) {
             if (is.na(p)) return(NA_character_)
             resolve_file(paste0(p, ".parquet"), dirs[1])
           }))
}

duckdb_connect <- function(memory_limit = "8GB") {
  tmp <- file.path(root_dir, "scratch", "duckdb-tmp")
  dir.create(tmp, recursive = TRUE, showWarnings = FALSE)
  dbConnect(duckdb::duckdb(config = list(memory_limit = memory_limit,
                                         temp_directory = tmp)))
}

sql_str <- function(x) paste0("'", gsub("'", "''", x), "'")
sql_ident <- function(x) paste0('"', gsub('"', '""', x), '"')

# columns of a parquet file
parquet_columns <- function(con, path) {
  dbGetQuery(con, sprintf("SELECT column_name FROM (DESCRIBE SELECT * FROM read_parquet(%s))",
                          sql_str(path)))$column_name
}

# a TSV as a duckdb relation, every column as text and no quoting (as in the release
# files: fields may hold double quotes)
tsv_relation <- function(path) {
  sprintf("read_csv(%s, delim = '\t', header = true, all_varchar = true, quote = '', escape = '')",
          sql_str(path))
}

# the biospecimen IDs of one file of the spec (from its parquet copy when it has one)
spec_ids <- function(con, row) {
  if (row$id_column == "wide") {
    if (!is.na(row$parquet_source)) return(parquet_columns(con, row$parquet_source)[-1])
    return(colnames(readRDS(row$source)))
  }
  rel <- if (!is.na(row$parquet_source)) {
    sprintf("read_parquet(%s)", sql_str(row$parquet_source))
  } else {
    tsv_relation(row$source)
  }
  dbGetQuery(con, sprintf("SELECT DISTINCT CAST(%s AS VARCHAR) AS id FROM %s WHERE %s IS NOT NULL",
                          sql_ident(row$id_column), rel, sql_ident(row$id_column)))$id
}
