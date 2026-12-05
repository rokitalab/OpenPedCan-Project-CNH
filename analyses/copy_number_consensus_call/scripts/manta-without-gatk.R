# Write the Manta calls of the WGS tumors without GATK copy number calls (the
# only tumors whose consensus uses Manta), every column as text, in the column
# order of the release file, so merged_to_individual_files.py does not have to
# read the whole Manta file.
#
# The Manta table is read, with duckdb, from the first of:
#   1. data/parquet/sv-manta.parquet (scripts/download-parquet.sh sv-manta);
#   2. the parquet copy in the release bucket, read over HTTPS (only the row
#      groups and columns the query needs are fetched). The release is the one
#      the Manta file in data/ comes from (data/<release>/sv-manta.tsv.gz), or
#      OPENPEDCAN_PARQUET_RELEASE; OPENPEDCAN_URL picks the bucket and
#      OPENPEDCAN_REMOTE=false turns this off;
#   3. the release file (--manta), read as text.
#
# Usage:
#   Rscript scripts/manta-without-gatk.R --histologies <histologies-base.tsv> \
#     --gatk <cnv-gatk.seg.gz> --manta <sv-manta.tsv.gz> --output <tsv>

suppressPackageStartupMessages({
  library(optparse)
  library(DBI)
  library(dplyr)
  library(dbplyr)
})

option_list <- list(
  make_option("--histologies", type = "character", help = "histologies base file"),
  make_option("--gatk", type = "character", help = "GATK copy number calls (cnv-gatk.seg.gz)"),
  make_option("--manta", type = "character", help = "Manta release file (sv-manta.tsv.gz)"),
  make_option("--output", type = "character", help = "output TSV")
)
opt <- parse_args(OptionParser(option_list = option_list))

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

# where to read the Manta table from
local_parquet <- file.path(dirname(opt$manta), "parquet", "sv-manta.parquet")
release <- Sys.getenv("OPENPEDCAN_PARQUET_RELEASE",
                      basename(dirname(normalizePath(opt$manta))))
remote_parquet <- sprintf("%s/%s/parquet/sv-manta.parquet",
                          sub("/+$", "", Sys.getenv("OPENPEDCAN_URL",
                            "https://s3.amazonaws.com/bti-openaccess-us-east-1-prd-opc")),
                          release)
remote_ok <- function() {
  if (!tolower(Sys.getenv("OPENPEDCAN_REMOTE", "true")) %in% c("true", "1", "yes")) {
    return(FALSE)
  }
  tryCatch({
    colnames(parquet(remote_parquet))
    TRUE
  }, error = function(e) {
    message("No parquet copy in the bucket (", conditionMessage(e), ")")
    FALSE
  })
}
if (file.exists(local_parquet)) {
  message("Reading Manta from ", local_parquet)
  manta <- parquet(normalizePath(local_parquet))
} else if (remote_ok()) {
  message("Reading Manta from ", remote_parquet)
  manta <- parquet(remote_parquet)
} else {
  message("Reading Manta from ", opt$manta)
  manta <- text_tsv(opt$manta)
}

# the calls of those tumors, every column as text in the release column order
# (NULL, NA in the release file, is written as an empty field, as pandas writes NA)
manta_without_gatk <- manta %>%
  semi_join(wanted, by = c("Kids.First.Biospecimen.ID.Tumor" = "id")) %>%
  mutate(across(everything(), as.character))

# written by duckdb, without reading the rows into R
n_rows <- dbExecute(con, sprintf("COPY (%s) TO '%s' (HEADER, DELIMITER '\t', QUOTE '')",
                                 sql_render(manta_without_gatk), opt$output))
message("Wrote ", n_rows, " Manta rows to ", opt$output)
dbDisconnect(con, shutdown = TRUE)
