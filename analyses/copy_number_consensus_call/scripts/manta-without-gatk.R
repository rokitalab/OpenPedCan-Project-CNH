# Write the Manta calls of the WGS tumors without GATK copy number calls (the
# only tumors whose consensus uses Manta), every column as text, in the column
# order of the release table, so merged_to_individual_files.py does not have to
# read the whole Manta table.
#
# The Manta table is read, with duckdb, from the local parquet copy of the
# release (data/parquet/sv-manta.parquet, from
# `bash scripts/download-parquet.sh sv-manta`). It is never read from the
# bucket, so the file on disk is always the one used, and no duckdb extension
# is needed.
#
# Usage:
#   Rscript scripts/manta-without-gatk.R --histologies <histologies-base.tsv> \
#     --gatk <cnv-gatk.seg.gz> --manta <sv-manta.parquet> --output <tsv>

suppressPackageStartupMessages({
  library(optparse)
  library(DBI)
  library(dplyr)
  library(dbplyr)
})

option_list <- list(
  make_option("--histologies", type = "character", help = "histologies base file"),
  make_option("--gatk", type = "character", help = "GATK copy number calls (cnv-gatk.seg.gz)"),
  make_option("--manta", type = "character", help = "parquet copy of the Manta table (sv-manta.parquet)"),
  make_option("--output", type = "character", help = "output TSV")
)
opt <- parse_args(OptionParser(option_list = option_list))

if (!file.exists(opt$manta)) {
  stop("No Manta parquet file at ", opt$manta,
       "; download it with `bash scripts/download-parquet.sh sv-manta`", call. = FALSE)
}

con <- dbConnect(duckdb::duckdb())

# a duckdb table of a TSV file, every column as text, or of a parquet file
text_tsv <- function(file) {
  tbl(con, sql(sprintf(paste0("SELECT * FROM read_csv('%s', delim = '\t', header = true,",
                              " all_varchar = true, sample_size = -1)"), file)))
}
parquet <- function(file) {
  tbl(con, sql(sprintf("SELECT * FROM read_parquet('%s')", file)))
}

# the WGS tumors without GATK calls
gatk_ids <- text_tsv(opt$gatk) %>%
  filter(!is.na(BS_ID)) %>%
  distinct(id = BS_ID)
wanted <- text_tsv(opt$histologies) %>%
  filter(experimental_strategy == "WGS", sample_type == "Tumor") %>%
  distinct(id = Kids_First_Biospecimen_ID) %>%
  anti_join(gatk_ids, by = "id") %>%
  compute()
message(pull(count(wanted), n), " WGS tumors without GATK calls")

message("Reading Manta from ", opt$manta)
manta <- parquet(normalizePath(opt$manta))

# the calls of those tumors, every column as text in the release column order
# (NULL is written as an empty field, as pandas writes NA)
manta_without_gatk <- manta %>%
  semi_join(wanted, by = c("Kids.First.Biospecimen.ID.Tumor" = "id")) %>%
  mutate(across(everything(), as.character))

# written by duckdb, without reading the rows into R
n_rows <- dbExecute(con, sprintf("COPY (%s) TO '%s' (HEADER, DELIMITER '\t', QUOTE '')",
                                 sql_render(manta_without_gatk), opt$output))
message("Wrote ", n_rows, " Manta rows to ", opt$output)
dbDisconnect(con, shutdown = TRUE)
