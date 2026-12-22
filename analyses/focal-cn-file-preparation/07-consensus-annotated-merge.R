# This script merges the annotated consensus (WGS), cnvkit or freec (WXS) and
# freec tumor only files, for the autosomes and for x_and_y, into one single file:
# consensus_wgs_plus_cnvkit_wxs_plus_freec_tumor_only.parquet (cnvkit WXS) or
# consensus_wgs_plus_freec_wxs_plus_freec_tumor_only.tsv.gz (freec WXS). The
# merged _autosomes and _x_and_y files are no longer written (not released from v15a)

# #### Example Usage
#
# This script is intended to be run via the command line.
# This example assumes it is being run from the root of the repository.
#
# Rscript --vanilla 07-consensus-annotated-merge.R \
#   --cnvkit_auto results/cnvkit_annotated_cn_wxs_autosomes.tsv.gz \
#   --cnvkit_x_and_y results/cnvkit_annotated_cn_wxs_x_and_y.tsv.gz \
#   --consensus_auto results/consensus_seg_annotated_cn_autosomes.tsv.gz \
#   --consensus_x_and_y results/consensus_seg_annotated_cn_x_and_y.tsv.gz \
#   --cnv_tumor_auto results/freec-tumor-only_annotated_cn_autosomes.tsv.gz \
#   --cnv_tumor_x_and_y results/freec-tumor-only_annotated_cn_x_and_y.tsv.gz \
#   --outdir results

#### Set Up --------------------------------------------------------------------

# Get `magrittr` pipe
`%>%` <- dplyr::`%>%`

# Write a data frame as a parquet file with duckdb, sorted by `order_by` (SQL)
write_parquet_table <- function(df, out_file, order_by, row_group_size = 100000) {
  # duckdb >= 1.5.6 prints a note about its temporary extension directory
  # unless shared_home is set; older versions do not have the argument
  duckdb_args <- list(dbdir = ":memory:")
  if ("shared_home" %in% names(formals(duckdb::duckdb))) {
    duckdb_args$shared_home <- FALSE
  }
  con <- DBI::dbConnect(do.call(duckdb::duckdb, duckdb_args))
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE))
  duckdb::duckdb_register(con, "tbl", as.data.frame(df))
  invisible(DBI::dbExecute(con, sprintf(
    "COPY (SELECT * FROM tbl ORDER BY %s)
     TO '%s' (FORMAT parquet, COMPRESSION zstd, ROW_GROUP_SIZE %d)",
    order_by, out_file, as.integer(row_group_size))))
  n <- DBI::dbGetQuery(con, sprintf("SELECT count(*) AS n FROM read_parquet('%s')",
                                    out_file))$n
  if (n != nrow(df)) {
    stop(out_file, " has ", n, " rows, expected ", nrow(df))
  }
}

#### Start --------------------------------------------------------------------

# Declare command line options
option_list <- list(
  optparse::make_option(
    c("--cnvkit_auto"),
    type = "character",
    default = NULL,
    help = "annotated cnvkit cnv calls on autosomes for WXS samples"
  ),
  optparse::make_option(
    c("--cnvkit_x_and_y"),
    type = "character",
    default = NULL,
    help = "annotated cnvkit cnv calls on x and y for WXS samples"
  ),
  optparse::make_option(
    c("--freec_auto"),
    type = "character",
    default = NULL,
    help = "annotated controlfreec cnv calls on autosomes for WXS samples"
  ),
  optparse::make_option(
    c("--freec_x_and_y"),
    type = "character",
    default = NULL,
    help = "annotated controlfreec cnv calls on x and y for WXS samples"
  ),
  optparse::make_option(
    c("--consensus_auto"),
    type = "character",
    default = "results/consensus_seg_annotated_cn_autosomes.tsv.gz",
    help = "annotated consensus cnv calls on autosomes for WGS samples"
  ),
  optparse::make_option(
    c("--consensus_x_and_y"),
    type = "character",
    default = "results/consensus_seg_annotated_cn_x_and_y.tsv.gz",
    help = "annotated consensus cnv calls on x and y for WGS samples"
  ),
  optparse::make_option(
    c("--cnv_tumor_auto"),
    type = "character",
    default = "results/freec-tumor-only_annotated_cn_autosomes.tsv.gz",
    help = "annotated tumor only freec cnv calls for autosomes"
  ),
  optparse::make_option(
    c("--cnv_tumor_x_and_y"),
    type = "character",
    default = "results/freec-tumor-only_annotated_cn_x_and_y.tsv.gz",
    help = "annotated tumor only freec cnv calls for x and y"
  ),
  optparse::make_option(
    c("--outdir"),
    type = "character",
    default = "results",
    help = "path to save the final merged files"
  ),
  optparse::make_option(c("--cnvkitWXS"), 
              type = "logical", action = "store_true", default = TRUE,
              help = "flag used to indicate using cnvkit (default) or freec for WXS")
)

# Read the arguments passed
opt_parser <- optparse::OptionParser(option_list = option_list)
opt <- optparse::parse_args(opt_parser)

# Read in the files 
consensus_auto <- data.table::fread(opt$consensus_auto)
consensus_x_and_y <- data.table::fread(opt$consensus_x_and_y)
cnv_tumor_auto <- data.table::fread(opt$cnv_tumor_auto)
cnv_tumor_x_and_y <- data.table::fread(opt$cnv_tumor_x_and_y)
cnvkitWXS <- opt$cnvkitWXS


if (cnvkitWXS){
  # read in cnvkit files
  cnvkit_auto <- data.table::fread(opt$cnvkit_auto)
  cnvkit_x_and_y <- data.table::fread(opt$cnvkit_x_and_y)
  
  # merge WGS (consensus), WXS (cnvkit), tumor only (freec) for autosomes and x_and_y respectively
  merged_auto <- rbind(cnvkit_auto, consensus_auto, cnv_tumor_auto)
  merged_x_and_y <- rbind(cnvkit_x_and_y, consensus_x_and_y, cnv_tumor_x_and_y)
  # Merge autosomes with X and Y and output a combined file 
  # For the combined file, we do not need germline_sex_estimate from x_and_y
  merged_x_and_y <- merged_x_and_y %>% 
    dplyr::select(-germline_sex_estimate)
  combined <- rbind(merged_auto, merged_x_and_y)

  # The combined table is released as parquet only, written as
  # scripts/make-parquet.R writes the release tables: sorted by gene, then
  # biospecimen, with zstd compression and row groups of 100,000 rows, so a
  # gene lookup reads only the matching row groups
  write_parquet_table(combined,
                      file.path(opt$outdir, "consensus_wgs_plus_cnvkit_wxs_plus_freec_tumor_only.parquet"),
                      order_by = "gene_symbol, biospecimen_id")
} else {
  freec_auto <- data.table::fread(opt$freec_auto)
  freec_x_and_y <- data.table::fread(opt$freec_x_and_y)
  
  # merge WGS (consensus), WXS (cnvkit), tumor only (freec) for autosomes and x_and_y respectively
  merged_auto <- rbind(freec_auto, consensus_auto, cnv_tumor_auto)
  merged_x_and_y <- rbind(freec_x_and_y, consensus_x_and_y, cnv_tumor_x_and_y)

  # Merge autosomes with X and Y and output a combined file 
  # For the combined file, we do not need germline_sex_estimate from x_and_y
  merged_x_and_y <- merged_x_and_y %>% 
    dplyr::select(-germline_sex_estimate)
  combined <- rbind(merged_auto, merged_x_and_y)
  
  readr::write_tsv(combined, 
                   file.path(opt$outdir, "consensus_wgs_plus_freec_wxs_plus_freec_tumor_only.tsv.gz"))

}
  



