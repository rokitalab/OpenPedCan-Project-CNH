################################################################################
# make-parquet.R
#
# Write parquet copies of the large OpenPedCan release tables, for querying
# with duckdb / duckplyr / arrow (locally or from S3) without reading the whole
# TSV or RDS file. The parquet tables are generated from the TSV / RDS files
# and checked against them (row counts), except the tables that their module
# writes as parquet (module_parquet below), which have no TSV. The script stops
# with an error if a source file is missing or a row count differs.
#
# Output, in the release folder with the other release files (v15a on):
#   data/<release>/<table>.parquet
#   data/<release>/manifest.tsv   table, source file, rows, columns, size, md5
#   data/<release>/md5sum.txt     the lines of the parquet files are added or
#                                 replaced, and the lines of their source files
#                                 removed: from v15a a release lists a table as
#                                 parquet only (the source TSV / RDS is not
#                                 released); the other lines are kept
# v15 keeps data/v15/parquet/ and md5sum-parquet.txt (the testing release is made by
# analyses/create-subset-files).
#
# Tables are sorted by gene (or position) with small row groups, so a gene
# lookup reads only the matching row groups. Column types are detected over the
# whole file (sample_size = -1), not from the first rows.
#
# Usage: Rscript scripts/make-parquet.R [release]   (default v15a)
#   Set PARQUET_TABLES to a comma-separated list of table names to run a subset.
#   PARQUET_MEMORY (default 10GB) and PARQUET_THREADS (default 4) set duckdb's
#   memory limit and threads; the large sorts (splice-events-rmats, 9 GB
#   compressed) spill to scratch/parquet-duckdb-tmp beyond the memory limit.
################################################################################

suppressPackageStartupMessages({
  library(DBI)
  library(duckdb)
})

args <- commandArgs(trailingOnly = TRUE)
release <- if (length(args) >= 1) args[1] else "v15a"

root_dir <- rprojroot::find_root(rprojroot::has_dir(".git"))
data_dir <- file.path(root_dir, "data", release)
legacy <- release == "v15"
out_dir <- if (legacy) file.path(data_dir, "parquet") else data_dir
md5_file <- file.path(out_dir, if (legacy) "md5sum-parquet.txt" else "md5sum.txt")
tmp_dir <- file.path(root_dir, "scratch", "parquet-duckdb-tmp")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tmp_dir, recursive = TRUE, showWarnings = FALSE)

# table name, source file, ORDER BY (SQL), row group size, and optionally the
# body of a SELECT * REPLACE (...) for a documented value normalization
tsv_tables <- list(
  list("snv-consensus-plus-hotspots", "snv-consensus-plus-hotspots.maf.tsv.gz",
       "Hugo_Symbol, Chromosome, Start_Position", 100000),
  list("snv-mutect2-tumor-only-plus-hotspots",
       "snv-mutect2-tumor-only-plus-hotspots.maf.tsv.gz",
       "Hugo_Symbol, Chromosome, Start_Position", 100000),
  # v15 mixes Gain / Loss / Neutral (Control-FREEC tumor-only input) with
  # lowercase calls in status; lowercased here, and fixed upstream in
  # analyses/focal-cn-file-preparation/04-prepare-cn-file.R
  list("consensus_wgs_plus_cnvkit_wxs_plus_freec_tumor_only",
       "consensus_wgs_plus_cnvkit_wxs_plus_freec_tumor_only.tsv.gz",
       "gene_symbol, biospecimen_id", 100000, "lower(status) AS status"),
  list("consensus_seg_with_status", "consensus_seg_with_status.tsv",
       "Kids_First_Biospecimen_ID, chrom, \"loc.start\"", 100000),
  list("cnvkit_with_status", "cnvkit_with_status.tsv",
       "Kids_First_Biospecimen_ID, chrom, \"loc.start\"", 100000),
  list("fusion-annoFuse", "fusion-annoFuse.tsv.gz", "FusionName, Sample", 50000),
  list("fusion-arriba", "fusion-arriba.tsv.gz", "tumor_id, gene1, gene2", 50000),
  list("fusion-starfusion", "fusion-starfusion.tsv.gz", "tumor_id, FusionName", 50000),
  list("fusion-dgd", "fusion-dgd.tsv.gz", "FusionName, Sample", 50000),
  list("fusion-putative-oncogenic", "fusion-putative-oncogenic.tsv",
       "FusionName, Sample", 50000),
  list("sv-manta", "sv-manta.tsv.gz", "SV_chrom, SV_start", 100000),
  # rMATS splicing events, one row per event and sample (v15a: the parquet
  # copy replaces the TSV in the release)
  list("splice-events-rmats", "splice-events-rmats.tsv.gz",
       "geneSymbol, splicing_case, sample_id", 100000),
  # proteomics (CPTAC, GBM, HOPE): GeneSymbol and NP_id (plus the peptide residue and
  # site for phospho), then one column per sample (v15a: the parquet copies replace
  # the TSVs in the release)
  list("cptac-protein-imputed-prot-expression-abundance", "cptac-protein-imputed-prot-expression-abundance.tsv.gz",
       "GeneSymbol, NP_id", 5000),
  list("cptac-protein-imputed-prot-expression-log2-ratio", "cptac-protein-imputed-prot-expression-log2-ratio.tsv.gz",
       "GeneSymbol, NP_id", 5000),
  list("cptac-protein-imputed-phospho-expression-log2-ratio", "cptac-protein-imputed-phospho-expression-log2-ratio.tsv.gz",
       "GeneSymbol, NP_id, Peptide_res_num, Site", 5000),
  list("gbm-protein-imputed-prot-expression-abundance", "gbm-protein-imputed-prot-expression-abundance.tsv.gz",
       "GeneSymbol, NP_id", 5000),
  list("gbm-protein-imputed-phospho-expression-abundance", "gbm-protein-imputed-phospho-expression-abundance.tsv.gz",
       "GeneSymbol, NP_id, Peptide_res_num, Site", 5000),
  list("hope-protein-imputed-prot-expression-abundance", "hope-protein-imputed-prot-expression-abundance.tsv.gz",
       "GeneSymbol, NP_id", 5000),
  list("hope-protein-imputed-phospho-expression-abundance", "hope-protein-imputed-phospho-expression-abundance.tsv.gz",
       "GeneSymbol, NP_id, Peptide_res_num, Site", 5000)
)

# tables that their module writes as parquet (focal-cn-file-preparation
# 07-consensus-annotated-merge.R, same sort and row groups as above; there is
# no TSV of them from v15a): the parquet file in the output folder is listed
# (manifest.tsv, md5sum.txt), not converted. The TSV entry above is only for
# releases that shipped the TSV (v15)
module_parquet <- c("consensus_wgs_plus_cnvkit_wxs_plus_freec_tumor_only")

# genes x biospecimens matrices: a gene_symbol column and one column per
# biospecimen, sorted by gene, with small row groups
rds_tables <- list(
  list("gene-expression-rsem-tpm-collapsed", "gene-expression-rsem-tpm-collapsed.rds"),
  list("gene-counts-rsem-expected_count-collapsed",
       "gene-counts-rsem-expected_count-collapsed.rds"),
  # TCGA and GTEx (v15a: the parquet copies replace the RDS in the release).
  # Their gene sets differ from the pediatric matrices (59,411 TCGA and 54,998
  # GTEx genes against 60,325 in v15)
  list("tcga-gene-expression-rsem-tpm-collapsed",
       "tcga_gene-expression-rsem-tpm-collapsed.rds"),
  list("tcga-gene-counts-rsem-expected_count-collapsed",
       "tcga_gene-counts-rsem-expected_count-collapsed.rds"),
  list("gtex-gene-expression-rsem-tpm-collapsed",
       "gtex_gene-expression-rsem-tpm-collapsed.rds"),
  list("gtex-gene-counts-rsem-expected_count-collapsed",
       "gtex_gene-counts-rsem-expected_count-collapsed.rds"),
  # miRNA counts (miRNA IDs in the gene_symbol column)
  list("mirna-expression-counts", "mirna-expression-counts.rds")
)

# transcripts x biospecimens: transcript_id and gene_symbol columns, then one
# column per biospecimen, sorted by gene and transcript
isoform_tables <- list(
  list("rna-isoform-expression-rsem-tpm", "rna-isoform-expression-rsem-tpm.rds")
)

# probes x arrays methylation matrices (beta, M and copy number values from
# analyses/methylation-preprocessing): a Probe_ID column and one column per
# array. They are not sorted (the probe order of the RDS is kept) and have small
# row groups, so a query for some arrays reads only those columns. Run on a
# machine with enough memory for the RDS (the matrices are tens of GB in memory).
methyl_tables <- list(
  list("methyl-beta-values", "methyl-beta-values.rds"),
  list("methyl-m-values", "methyl-m-values.rds"),
  list("methyl-cn-values", "methyl-cn-values.rds")
)

only <- Sys.getenv("PARQUET_TABLES", "")
only_names <- trimws(strsplit(only, ",")[[1]])
keep <- function(name) only == "" || name %in% only_names
known <- vapply(c(tsv_tables, rds_tables, isoform_tables, methyl_tables), `[[`,
                character(1), 1)
unknown <- setdiff(only_names, known)
if (length(unknown) > 0) {
  stop("Unknown table(s) in PARQUET_TABLES: ", paste(unknown, collapse = ", "),
       "\nKnown tables: ", paste(known, collapse = ", "))
}

# A release must not ship without one of its parquet tables: stop if a source
# file is missing (set PARQUET_TABLES to convert only some tables)
check_source <- function(name, src) {
  if (!file.exists(src)) {
    stop("Source of ", name, " not found: ", src,
         "\nDownload it, or set PARQUET_TABLES to the tables to convert")
  }
}

# duckdb >= 1.5.6 prints a note about its temporary extension directory unless
# shared_home is set; older versions do not have the argument
duckdb_args <- list(dbdir = ":memory:")
if ("shared_home" %in% names(formals(duckdb::duckdb))) {
  duckdb_args$shared_home <- FALSE
}
con <- dbConnect(do.call(duckdb::duckdb, duckdb_args))
invisible(dbExecute(con, sprintf("SET memory_limit = '%s'",
                                 Sys.getenv("PARQUET_MEMORY", "10GB"))))
invisible(dbExecute(con, sprintf("SET threads = %d",
                                 as.integer(Sys.getenv("PARQUET_THREADS", "4")))))
# keep the sort order of ORDER BY in the output with many threads
invisible(dbExecute(con, "SET preserve_insertion_order = true"))
invisible(dbExecute(con, sprintf("SET temp_directory = '%s'", tmp_dir)))

manifest_file <- file.path(out_dir, "manifest.tsv")
# rows of earlier runs (another PARQUET_TABLES subset) are kept; a table run
# again replaces its row. The manifest is rewritten after each table, so a
# failure keeps the rows of the tables already done
manifest <- list()
if (file.exists(manifest_file)) {
  old <- read.delim(manifest_file, stringsAsFactors = FALSE)
  for (i in seq_len(nrow(old))) manifest[[old$table[i]]] <- old[i, setdiff(names(old), "row_count_matches")]
}
write_manifest <- function() {
  df <- do.call(rbind, manifest)
  df$row_count_matches <- df$rows == df$source_rows
  write.table(df, manifest_file, sep = "\t", quote = FALSE, row.names = FALSE)
  df
}

record <- function(name, source, parquet, source_rows = NA_integer_) {
  rows <- dbGetQuery(con, sprintf("SELECT count(*) n FROM read_parquet('%s')",
                                  parquet))$n
  cols <- nrow(dbGetQuery(con, sprintf("DESCRIBE SELECT * FROM read_parquet('%s')",
                                       parquet)))
  manifest[[name]] <<- data.frame(
    table = name, source = source, rows = rows, source_rows = source_rows,
    columns = cols, size_mb = round(file.size(parquet) / 1e6, 1),
    md5 = unname(tools::md5sum(parquet)), stringsAsFactors = FALSE
  )
  message(sprintf("  %s: %s rows, %d columns, %.1f MB", name,
                  format(rows, big.mark = ","), cols, file.size(parquet) / 1e6))
  invisible(write_manifest())
}

for (t in tsv_tables) {
  name <- t[[1]]
  if (!keep(name)) next
  src <- file.path(data_dir, t[[2]])
  out <- file.path(out_dir, paste0(name, ".parquet"))
  # written as parquet by its module: list it as is, if it is the module's
  # current file and not an older one downloaded to the same folder. Without a
  # module file, the table is converted from the TSV (releases that have it)
  module_file <- file.path(root_dir, "analyses", "focal-cn-file-preparation",
                           "results", paste0(name, ".parquet"))
  if (name %in% module_parquet && file.exists(module_file)) {
    if (!file.exists(out) || tools::md5sum(out) != tools::md5sum(module_file)) {
      stop(out, " is not the current file of its module, ", module_file,
           "\nCopy the module file to the release folder, or remove it to ",
           "convert the TSV")
    }
    message("Listing ", name, " (written as parquet by its module)")
    record(name, basename(out), out, dbGetQuery(con, sprintf(
      "SELECT count(*) n FROM read_parquet('%s')", out))$n)
    next
  }
  check_source(name, src)
  message("Converting ", name)
  replace_sql <- if (length(t) >= 5) sprintf(" REPLACE (%s)", t[[5]]) else ""
  invisible(dbExecute(con, sprintf(
    "COPY (SELECT *%s FROM read_csv('%s', delim = '\t', header = true, quote = '',
                                  sample_size = -1, nullstr = ['NA', ''],
                                  strict_mode = false)
           ORDER BY %s)
     TO '%s' (FORMAT parquet, COMPRESSION zstd, ROW_GROUP_SIZE %d)",
    replace_sql, src, t[[3]], out, t[[4]])))
  n_src <- dbGetQuery(con, sprintf(
    "SELECT count(*) n FROM read_csv('%s', delim = '\t', header = true, quote = '',
                                     strict_mode = false)", src))$n
  record(name, t[[2]], out, n_src)
}

for (t in rds_tables) {
  name <- t[[1]]
  if (!keep(name)) next
  src <- file.path(data_dir, t[[2]])
  out <- file.path(out_dir, paste0(name, ".parquet"))
  check_source(name, src)
  message("Converting ", name)
  mat <- readRDS(src)
  df <- data.frame(gene_symbol = rownames(mat), mat, check.names = FALSE,
                   stringsAsFactors = FALSE)
  rownames(df) <- NULL
  df <- df[order(df$gene_symbol), ]
  duckdb_register(con, "mat", df)
  invisible(dbExecute(con, sprintf(
    "COPY (SELECT * FROM mat ORDER BY gene_symbol)
     TO '%s' (FORMAT parquet, COMPRESSION zstd, ROW_GROUP_SIZE 2000)", out)))
  duckdb_unregister(con, "mat")
  record(name, t[[2]], out, nrow(mat))
  rm(mat, df); invisible(gc())
}

for (t in isoform_tables) {
  name <- t[[1]]
  if (!keep(name)) next
  src <- file.path(data_dir, t[[2]])
  out <- file.path(out_dir, paste0(name, ".parquet"))
  check_source(name, src)
  message("Converting ", name)
  df <- as.data.frame(readRDS(src), check.names = FALSE)
  stopifnot(identical(colnames(df)[1:2], c("transcript_id", "gene_symbol")),
            !anyDuplicated(colnames(df)))
  # v15: 40 pseudoautosomal transcripts (DHRSX, WASH6P, ...) have 2 or 4
  # rows, because GENCODE's "_PAR_Y" suffix of the chrY copy was dropped
  # upstream. The rows are equal in all but 284 cells (76 samples), where they
  # hold two values, probably the chrX and the chrY copy. One row per
  # transcript is kept, with the larger value in each sample (the expressed
  # copy where the other is 0); a sum would double the cells where the rows
  # are copies. The source row count checked is then the number of distinct
  # transcripts.
  dup_ids <- unique(df$transcript_id[duplicated(df$transcript_id)])
  if (length(dup_ids) > 0) {
    dups <- df[df$transcript_id %in% dup_ids, ]
    stopifnot(all(tapply(dups$gene_symbol, dups$transcript_id,
                         function(x) length(unique(x))) == 1))
    collapsed <- do.call(rbind, lapply(split(dups, dups$transcript_id), function(x) {
      vals <- vapply(x[, -(1:2), drop = FALSE], max, numeric(1))
      cbind(x[1, 1:2], as.data.frame(as.list(vals), check.names = FALSE))
    }))
    n_changed <- sum(vapply(split(dups, dups$transcript_id), function(x)
      sum(vapply(x[, -(1:2), drop = FALSE], function(v) length(unique(v)) > 1, logical(1))),
      integer(1)))
    df <- rbind(df[!df$transcript_id %in% dup_ids, ], collapsed)
    message("  ", length(dup_ids), " transcript_ids with repeated rows (PAR_Y copies) ",
            "collapsed to one row, larger value per sample (", n_changed,
            " cells where the rows differed)")
  }
  stopifnot(!anyDuplicated(df$transcript_id))
  rownames(df) <- NULL
  duckdb_register(con, "mat", df)
  invisible(dbExecute(con, sprintf(
    "COPY (SELECT * FROM mat ORDER BY gene_symbol, transcript_id)
     TO '%s' (FORMAT parquet, COMPRESSION zstd, ROW_GROUP_SIZE 5000)", out)))
  duckdb_unregister(con, "mat")
  record(name, t[[2]], out, nrow(df))
  rm(df); invisible(gc())
}

for (t in methyl_tables) {
  name <- t[[1]]
  if (!keep(name)) next
  src <- file.path(data_dir, t[[2]])
  out <- file.path(out_dir, paste0(name, ".parquet"))
  check_source(name, src)
  message("Converting ", name)
  mat <- readRDS(src)
  if (!"Probe_ID" %in% colnames(mat)) {
    # a matrix with the probes as row names
    mat <- data.frame(Probe_ID = rownames(mat), mat, check.names = FALSE,
                      stringsAsFactors = FALSE)
    rownames(mat) <- NULL
  }
  mat <- as.data.frame(mat, check.names = FALSE)
  stopifnot(!anyDuplicated(colnames(mat)))
  n_probes <- nrow(mat)
  # a few cells to compare with the parquet file afterwards
  set.seed(1)
  check_rows <- sort(sample(n_probes, 20))
  check_cols <- sample(setdiff(colnames(mat), "Probe_ID"), 5)
  expected <- mat[check_rows, c("Probe_ID", check_cols)]
  duckdb_register(con, "mat", mat)
  invisible(dbExecute(con, sprintf(
    "COPY (SELECT * FROM mat)
     TO '%s' (FORMAT parquet, COMPRESSION zstd, ROW_GROUP_SIZE 10000)", out)))
  duckdb_unregister(con, "mat")
  rm(mat); invisible(gc())
  record(name, t[[2]], out, n_probes)
  got <- dbGetQuery(con, sprintf(
    "SELECT %s FROM read_parquet('%s') WHERE Probe_ID IN (%s)",
    paste(sprintf('"%s"', c("Probe_ID", check_cols)), collapse = ", "), out,
    paste(sprintf("'%s'", unique(expected$Probe_ID)), collapse = ", ")))
  # a probe can have several rows (the v15 matrices stack the arrays of
  # different array types, with NA for the other type), so each expected row
  # must equal one of the rows of its probe
  for (i in seq_len(nrow(expected))) {
    candidates <- got[got$Probe_ID == expected$Probe_ID[i], check_cols, drop = FALSE]
    ok <- any(vapply(seq_len(nrow(candidates)), function(j) {
      isTRUE(all.equal(unlist(candidates[j, ]), unlist(expected[i, check_cols]),
                       check.attributes = FALSE))
    }, logical(1)))
    stopifnot(ok)
  }
  message("  spot check of ", length(check_rows) * length(check_cols),
          " values matches the RDS")
}

manifest_df <- write_manifest()
# A parquet file with a different number of rows than its source is
# incomplete: stop (after writing manifest.tsv, to inspect) and do not write
# the md5 lines, so the folder is not mistaken for a finished one
mismatch <- manifest_df[!manifest_df$row_count_matches %in% TRUE, ]
if (nrow(mismatch) > 0) {
  if (legacy) {
    unlink(md5_file)
  } else if (file.exists(md5_file)) {
    # remove the md5 lines of the mismatched tables, so no stale md5 is listed
    md5_keep <- readLines(md5_file)
    md5_keep <- md5_keep[!sub("^\\S+\\s+", "", md5_keep) %in% paste0(mismatch$table, ".parquet")]
    writeLines(md5_keep, md5_file)
  }
  dbDisconnect(con, shutdown = TRUE)
  stop("Row counts differ from the source for: ",
       paste(sprintf("%s (%s parquet vs %s source rows)", mismatch$table,
                     mismatch$rows, mismatch$source_rows), collapse = "; "),
       "\nSee ", manifest_file)
}
# md5 lines of the parquet files (md5s from the manifest, computed when each table
# was written); other lines of the release md5sum.txt are kept
files <- file.path(out_dir, paste0(manifest_df$table, ".parquet"))
# only the tables of this run have to be here: a default download does not have the
# matrices, whose md5s stay as the manifest has them
missing_files <- files[!file.exists(files) & vapply(manifest_df$table, keep, logical(1))]
if (length(missing_files) > 0) stop("Not written: ", paste(missing_files, collapse = ", "))
parquet_lines <- paste(manifest_df$md5, basename(files), sep = "  ")
other_lines <- character()
if (!legacy && file.exists(md5_file)) {
  other_lines <- readLines(md5_file)
  other_lines <- other_lines[!grepl("\\.parquet$", other_lines)]
  # the release lists the parquet table, not its source file
  other_lines <- other_lines[!sub("^\\S+\\s+", "", other_lines) %in% manifest_df$source]
}
md5_lines <- c(other_lines, parquet_lines)
writeLines(md5_lines[order(sub("^\\S+\\s+", "", md5_lines))], md5_file)
dbDisconnect(con, shutdown = TRUE)
message("\nDone. ", nrow(manifest_df), " tables in ", out_dir)
print(manifest_df[, c("table", "rows", "source_rows", "columns", "size_mb",
                      "row_count_matches")], row.names = FALSE)
