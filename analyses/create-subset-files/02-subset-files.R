################################################################################
# 02-subset-files.R
#
# Write the testing release from the samples of 01-select-samples.R:
#   - every file of input/subset-files.tsv, cut to the selected biospecimens (and,
#     for the independent-specimen methyl lists, the selected arrays). TSV files are
#     filtered line by line, so the kept lines are byte for byte those of the release
#     file; files with a parquet table in the release also get a parquet copy, cut
#     with the same filter, and the two must have the same rows.
#   - the expression matrix as parquet only (selected columns; the release has no RDS)
#   - methyl-beta-values.parquet: the selected arrays, and the probes the molecular
#     subtyping reads (the G-CIMP probes of 08-score-gcimp.R and the 20,000 most
#     variable probes of the medulloblastoma arrays, for 10-plot-mb-methylation.R)
#   - files copied whole: histologies, beds, efo-mondo-map.tsv, the GISTIC zip and
#     the release notes
#   - md5sum.txt (every file but the release notes) and manifest.tsv (parquet tables)
# From v15a the testing release has the layout of a release: parquet files sit next
# to the other files and are listed in md5sum.txt.
#
# Usage: Rscript 02-subset-files.R --release v15a --fallback v15 --output_dir data/testing
################################################################################

suppressPackageStartupMessages(library(optparse))
source(file.path(rprojroot::find_root(rprojroot::has_dir(".git")),
                 "analyses", "create-subset-files", "util", "subset-utils.R"))

option_list <- list(
  make_option("--release", default = "v15a", help = "release folder in data/ [%default]"),
  make_option("--fallback", default = "v15",
              help = "folder in data/ for files the release folder lacks [%default]"),
  make_option("--output_dir", default = "data/testing/v15a",
              help = "output folder, relative to the repository root; must be empty or new [%default]"),
  make_option("--n_variable", type = "integer", default = 20000,
              help = "most variable medulloblastoma probes in the beta values [%default]"),
  make_option("--threads", type = "integer", default = 8,
              help = "duckdb threads (the TSV files are filtered by background processes meanwhile) [%default]")
)
opt <- parse_args(OptionParser(option_list = option_list))
dirs <- release_dirs(opt$release, opt$fallback)
out_dir <- file.path(root_dir, opt$output_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
if (length(list.files(out_dir)) > 0) stop(out_dir, " is not empty")
con <- duckdb_connect()
invisible(dbExecute(con, sprintf("SET threads = %d", opt$threads)))
on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)

biospecimens <- read_tsv(file.path(results_dir, "subset-biospecimens.tsv"), col_types = cols(.default = "c"))
methyl_arrays <- read_tsv(file.path(results_dir, "subset-methyl-arrays.tsv"), col_types = cols(.default = "c"))
keep_ids <- unique(c(biospecimens$Kids_First_Biospecimen_ID, methyl_arrays$Kids_First_Biospecimen_ID))
ids_file <- file.path(results_dir, "subset-ids.txt")
writeLines(keep_ids, ids_file)
dbWriteTable(con, "keep_ids", tibble(id = keep_ids), overwrite = TRUE)

# run a shell pipeline (from a script file, so its quoting is left alone)
run <- function(cmd, stdout = "") {
  script <- tempfile(fileext = ".sh")
  on.exit(unlink(script))
  writeLines(c("set -eo pipefail", cmd), script)
  out <- system2("bash", script, stdout = stdout)
  status <- if (isTRUE(stdout)) attr(out, "status") else out
  if (!is.null(status) && status != 0) stop("Failed: ", cmd)
  out
}
count_lines <- function(path) {
  as.integer(run(sprintf("%s %s | wc -l", if (str_detect(path, "\\.gz$")) "gzip -dc" else "cat",
                         shQuote(path)), stdout = TRUE))
}
column_index <- function(path, column) {
  con_file <- if (str_detect(path, "\\.gz$")) gzfile(path) else file(path)
  header <- strsplit(readLines(con_file, n = 1), "\t", fixed = TRUE)[[1]]
  close(con_file)
  i <- match(column, header)
  if (is.na(i)) stop(column, " is not a column of ", path)
  i
}

# a TSV, line by line: the header and the lines whose ID is kept (or that match keep_regex)
subset_tsv <- function(row, out_file) {
  gz <- str_detect(row$source, "\\.gz$")
  id_col <- column_index(row$source, row$id_column)
  keep <- sprintf("($%d in ids)", id_col)
  if (!is.na(row$keep_regex)) {
    parts <- str_split_fixed(row$keep_regex, ":", 2)
    keep <- sprintf("%s || ($%d ~ /%s/)", keep, column_index(row$source, parts[1]), parts[2])
  }
  run(sprintf(
    "%s %s | awk -F'\\t' 'NR == FNR {ids[$1]; next} FNR == 1 || %s' %s - %s > %s",
    if (gz) "gzip -dc" else "cat", shQuote(row$source), keep, shQuote(ids_file),
    if (gz) "| gzip -n -6" else "", shQuote(out_file)))
  count_lines(out_file) - 1L
}

# a long parquet table, with the same filter
subset_parquet <- function(row, out_file) {
  where <- sprintf("CAST(%s AS VARCHAR) IN (SELECT id FROM keep_ids)", sql_ident(row$id_column))
  if (!is.na(row$keep_regex)) {
    parts <- str_split_fixed(row$keep_regex, ":", 2)
    where <- sprintf("%s OR regexp_matches(%s, %s)", where, sql_ident(parts[1]), sql_str(parts[2]))
  }
  dbExecute(con, sprintf(
    "COPY (SELECT * FROM read_parquet(%s) WHERE %s) TO %s (FORMAT PARQUET, COMPRESSION ZSTD)",
    sql_str(row$parquet_source), where, sql_str(out_file)))
  dbGetQuery(con, sprintf("SELECT count(*) AS n FROM read_parquet(%s)", sql_str(out_file)))$n
}

# a wide matrix (genes in rows, biospecimens in columns): parquet only, so CI
# reads the matrix as a release does (scripts/utils/opc-data.R)
subset_wide <- function(row) {
  columns <- parquet_columns(con, row$parquet_source)
  sel <- c(columns[1], columns[-1][columns[-1] %in% keep_ids])
  out_file <- file.path(out_dir, paste0(row$parquet, ".parquet"))
  dbExecute(con, sprintf("COPY (SELECT %s FROM read_parquet(%s)) TO %s (FORMAT PARQUET, COMPRESSION ZSTD)",
                         paste(sql_ident(sel), collapse = ", "), sql_str(row$parquet_source),
                         sql_str(out_file)))
  stopifnot(setequal(parquet_columns(con, out_file)[-1], sel[-1]))
  message(sprintf("  %-70s %5d columns", row$file, length(sel) - 1))
}

#### Files of the spec -----------------------------------------------------------

message("Subsetting files")
started <- Sys.time()
spec <- read_spec(dirs)
# TSVs: one awk process each, all started at once in the background, the largest
# first (the run takes about as long as the largest file, sv-manta.tsv.gz); the parquet
# copies, the expression matrix and the beta values are written meanwhile by duckdb
tsv_spec <- spec %>% filter(id_column != "wide") %>% arrange(desc(file.size(source)))
tsv_jobs <- map(seq_len(nrow(tsv_spec)), function(i) {
  parallel::mcparallel(subset_tsv(tsv_spec[i, ], file.path(out_dir, tsv_spec$file[i])))
})
parquet_rows <- rep(NA_integer_, nrow(tsv_spec))
for (i in which(!is.na(tsv_spec$parquet))) {
  parquet_rows[i] <- subset_parquet(tsv_spec[i, ], file.path(out_dir, paste0(tsv_spec$parquet[i], ".parquet")))
}
for (i in which(spec$id_column == "wide")) subset_wide(spec[i, ])

#### Methylation beta values ---------------------------------------------------

message("Methylation beta values")
beta_file <- resolve_file("methyl-beta-values.parquet", dirs[1])
arrays <- unique(methyl_arrays$Kids_First_Biospecimen_ID)
mb_ids <- unique(methyl_arrays$Kids_First_Biospecimen_ID[methyl_arrays$reason == "subtyping: medulloblastoma"])
gcimp <- read_tsv(file.path(root_dir, "analyses", "molecular-subtyping", "input", "gcimp_probes.tsv"),
                  col_types = cols(.default = "c"))$ProbeID
# variance of each row over the medulloblastoma arrays, in one pass in duckdb
# (var_samp skips missing values, as var(na.rm = TRUE))
variable_probes <- dbGetQuery(con, sprintf(
  "SELECT Probe_ID, variance FROM (
     SELECT Probe_ID, list_aggregate(list_value(%s), 'var_samp') AS variance
     FROM read_parquet(%s))
   WHERE variance IS NOT NULL
   ORDER BY variance DESC, Probe_ID",
  paste(sql_ident(mb_ids), collapse = ", "), sql_str(beta_file))) %>%
  distinct(Probe_ID) %>%
  slice_head(n = opt$n_variable) %>%
  pull(Probe_ID)
probes <- union(variable_probes, gcimp)
dbWriteTable(con, "keep_probes", tibble(Probe_ID = probes), overwrite = TRUE)
beta_out <- file.path(out_dir, "methyl-beta-values.parquet")
invisible(dbExecute(con, sprintf(
  "COPY (SELECT Probe_ID, %s FROM read_parquet(%s) WHERE Probe_ID IN (SELECT Probe_ID FROM keep_probes)
         ORDER BY Probe_ID)
   TO %s (FORMAT PARQUET, COMPRESSION ZSTD, ROW_GROUP_SIZE 2000)",
  paste(sql_ident(arrays), collapse = ", "), sql_str(beta_file), sql_str(beta_out))))
message(sprintf("  methyl-beta-values.parquet: %d arrays (%d medulloblastoma), %d probes (%d most variable, %d G-CIMP)",
                length(arrays), length(mb_ids), length(probes), length(variable_probes), length(gcimp)))

#### TSV files (background jobs) ------------------------------------------------

tsv_rows <- parallel::mccollect(tsv_jobs)
failed <- map_lgl(tsv_rows, ~ inherits(.x, "try-error") || !is.numeric(.x))
if (any(failed)) stop("Failed: ", paste(tsv_spec$file[failed], collapse = ", "), "\n", tsv_rows[failed][[1]])
counts <- tibble(file = tsv_spec$file, rows = unlist(tsv_rows), parquet_rows = parquet_rows)
mismatch <- which(!is.na(counts$parquet_rows) & counts$parquet_rows != counts$rows)
if (length(mismatch) > 0) {
  stop("TSV and parquet rows differ: ", paste(sprintf("%s (%d vs %d)", counts$file[mismatch],
       counts$rows[mismatch], counts$parquet_rows[mismatch]), collapse = ", "))
}
walk(seq_len(nrow(counts)), ~ message(sprintf("  %-70s %8d rows%s", counts$file[.x], counts$rows[.x],
                                              if (is.na(counts$parquet_rows[.x])) "" else " (and parquet)")))
empty <- counts$file[counts$rows == 0]
if (length(empty) > 0) warning("No rows kept in: ", paste(empty, collapse = ", "))
message(sprintf("Files subset in %.0f s", as.numeric(difftime(Sys.time(), started, units = "secs"))))


#### Files copied whole ----------------------------------------------------------

message("Copying files")
whole <- c("histologies.tsv", "histologies-base.tsv", "efo-mondo-map.tsv",
           "cnv-consensus-gistic.zip", "release-notes.md")
# the beds of the release folder only (a fallback release may still have beds
# the release dropped); the fallback's only when the release folder has none
beds <- list.files(dirs[1], pattern = "\\.bed$")
if (length(beds) == 0) beds <- unique(unlist(map(dirs[-1], ~ list.files(.x, pattern = "\\.bed$"))))
beds <- sort(beds)
for (f in c(whole, beds)) file.copy(resolve_file(f, dirs), file.path(out_dir, f))

#### md5sum.txt and manifest.tsv -------------------------------------------------

files <- setdiff(sort(list.files(out_dir)), c("release-notes.md", "md5sum.txt", "manifest.tsv"))
md5 <- tools::md5sum(file.path(out_dir, files))
parquets <- files[str_detect(files, "\\.parquet$")]
manifest <- map_dfr(parquets, function(f) {
  path <- file.path(out_dir, f)
  table <- str_remove(f, "\\.parquet$")
  source_table <- resolve_file(f, dirs[1])
  tibble(table = table,
         source = paste0(opt$release, "/", f),
         rows = dbGetQuery(con, sprintf("SELECT count(*) AS n FROM read_parquet(%s)", sql_str(path)))$n,
         source_rows = dbGetQuery(con, sprintf("SELECT count(*) AS n FROM read_parquet(%s)", sql_str(source_table)))$n,
         columns = length(parquet_columns(con, path)),
         size_mb = round(file.size(path) / 1e6, 1),
         md5 = unname(md5[path]))
})
write_tsv(manifest, file.path(out_dir, "manifest.tsv"))
manifest_md5 <- tools::md5sum(file.path(out_dir, "manifest.tsv"))
writeLines(c(paste(md5, files, sep = "  "), paste(manifest_md5, "manifest.tsv", sep = "  "))[
  order(c(files, "manifest.tsv"))], file.path(out_dir, "md5sum.txt"))

sizes <- tibble(file = files, size_mb = round(file.size(file.path(out_dir, files)) / 1e6, 1))
message(sprintf("Testing release: %d files, %.0f MB", length(files), sum(sizes$size_mb)))
write_tsv(sizes, file.path(results_dir, "testing-file-sizes.tsv"))
