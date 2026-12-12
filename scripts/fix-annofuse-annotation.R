# Remove the repeated calls of fusion-annoFuse.tsv.gz (#19)
#
# The release file was annotated with an annoFuseData gene list that had several rows
# for some genes, so a fusion call was repeated once per annotation of its genes (v15:
# 1,522 rows in 669 groups that are identical except Gene1A/1B/2A/2B_anno).
#
# v15a (default, --mode dedup): each group becomes one row whose annotation columns
# hold every term of the group's rows, comma-separated, in the order first seen
# ("TumorSuppressorGene, TranscriptionFactor" and "TumorSuppressorGene, CosmicCensus,
# Oncogene, TranscriptionFactor" give the second). Every other row is unchanged.
#
# --mode reannotate: drop the five annotation columns and annotate again with the
# annoFuseData v1.0.0 references (one row per gene, a different oncogene / TSG list).
# This changes the annotation of about 1,950 genes, so it is left for v16 (with a
# review of the gene list, possibly from a current OncoKB pull).
#
# Usage: Rscript scripts/fix-annofuse-annotation.R <input .tsv.gz> <output .tsv.gz> [--mode dedup|reannotate]

suppressPackageStartupMessages(library(dplyr))

args <- commandArgs(trailingOnly = TRUE)
mode <- "dedup"
if ("--mode" %in% args) {
  i <- which(args == "--mode")
  mode <- args[i + 1]
  args <- args[-c(i, i + 1)]
}
stopifnot(length(args) == 2, file.exists(args[1]), mode %in% c("dedup", "reannotate"))
input <- args[1]
output <- args[2]

# every column as text, "NA" kept as written, so unchanged rows are written back as read
# (quote = "": the annots column holds literal quotes, e.g. [""INTRACHROMOSOMAL...""])
af <- readr::read_tsv(input, col_types = readr::cols(.default = "c"), na = character(),
                      quote = "", progress = FALSE)
anno_cols <- c("Gene1A_anno", "Gene1B_anno", "Gene2A_anno", "Gene2B_anno", "Fusion_anno")
stopifnot(all(anno_cols %in% colnames(af)))
key_cols <- setdiff(colnames(af), anno_cols)

# all terms of a group, in the order first seen; "NA" only when no row has a term
merge_terms <- function(x) {
  terms <- unique(trimws(unlist(strsplit(x[x != "NA"], ","))))
  terms <- terms[terms != ""]
  if (length(terms) == 0) "NA" else paste(terms, collapse = ", ")
}

if (mode == "dedup") {
  af <- af %>% mutate(.row = row_number())
  repeated <- af %>% group_by(across(all_of(key_cols))) %>% filter(n() > 1) %>% ungroup()
  merged <- repeated %>%
    group_by(across(all_of(key_cols))) %>%
    summarise(across(all_of(anno_cols), merge_terms), .row = min(.row), .groups = "drop")
  out <- af %>%
    filter(!.row %in% repeated$.row) %>%
    bind_rows(merged) %>%
    arrange(.row) %>%
    select(all_of(colnames(af)[colnames(af) != ".row"]))
  message(nrow(af), " rows; ", nrow(repeated), " rows in ", nrow(merged),
          " groups that differ only in the annotation columns; ", nrow(out),
          " rows written (", nrow(af) - nrow(out), " removed)")
  stopifnot(nrow(out) == nrow(distinct(out[key_cols])))
} else {
  suppressPackageStartupMessages(library(annoFuse))
  stopifnot(packageVersion("annoFuseData") >= "1.0.0")
  gene_list <- read.delim(system.file("extdata", "genelistreference.txt",
                                      package = "annoFuseData"), stringsAsFactors = FALSE)
  fusion_ref <- read.delim(system.file("extdata", "fusionreference.txt",
                                       package = "annoFuseData"), stringsAsFactors = FALSE)
  stopifnot(!anyDuplicated(gene_list$Gene_Symbol), !anyDuplicated(fusion_ref$FusionName))
  calls <- distinct(select(af, all_of(key_cols)))
  to_na <- function(x) ifelse(x == "NA", NA_character_, x)
  out <- calls %>%
    mutate(across(c(Gene1A, Gene1B, Gene2A, Gene2B), to_na)) %>%
    annoFuse::annotate_fusion_calls(geneListReferenceDataTab = gene_list,
                                    fusionReferenceDataTab = fusion_ref,
                                    checkReciprocal = FALSE) %>%
    mutate(across(everything(), ~ ifelse(is.na(.x), "NA", as.character(.x)))) %>%
    select(all_of(colnames(af)))
  stopifnot(nrow(out) == nrow(calls))
  message(nrow(af), " rows; ", nrow(out), " re-annotated calls written")
}

readr::write_tsv(out, output, na = "NA", quote = "none", escape = "none")
message("Wrote ", output)
