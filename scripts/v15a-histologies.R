################################################################################
# v15a-histologies.R
#
# v15a histologies-base.tsv and histologies.tsv: the v15 files with the bug fixes
# of v15a only (issue #196). v15a has no histologies build of its own (the build
# from the opc-histologies-qc submodule starts with v16, #201), so the changes are
# made here as text edits of the v15 files: only the fields named below change,
# every other byte of the files stays as it is in v15.
#
# Changes:
#   1. Mioncoseq onco1500 panel tumors and their normals (rokitalab/opc-histologies-qc#67, #68):
#      experimental_strategy WXS -> Targeted Sequencing for the tumors whose
#      capture in biospecimen_id_to_bed_map.tsv is an onco1500 panel (117 in v15).
#      Their copy number was already removed in v15a (#192).
#      Their matched normals get the same change: the 117 WXS normals listed in
#      scripts/input/mioncoseq-onco1500-matched-normals.tsv, each the matched normal of
#      a panel tumor in the v15 consensus MAF (one, whose panel tumor has no MAF rows,
#      is its participant's only normal). The 3 other WXS normals of these
#      participants are paired with Agilent v4 exome tumors and stay WXS.
#   2. DGD double registration (#18): ET_DRG8ESCE has one fusion panel aliquot
#      (ET_DRG8ESCE_DGD_FUSIP_64) registered under two participants, PT_BZ0KR7Q1
#      (no sex, race or ethnicity) and PT_P6GA1ZBD. The PT_BZ0KR7Q1 row
#      (BS_NC976TBP, no data in any release file) is dropped, from histologies and
#      from the fusion-of-interest summaries (an all-zero row there). Three other DGD samples have
#      two fusion panel rows with different run numbers (repeat runs of one
#      participant); they are kept.
#
# The fusion-of-interest summaries of v15 are written to data/v15a/ as well (the
# same files, without the dropped biospecimen). The independent-specimen lists are
# not copied: analyses/independent-samples makes them from the v15a histologies
# (independent-specimens.tsv.gz), so the relabelled panel tumors are picked as
# Targeted Sequencing.
#
# Output: data/v15a/histologies-base.tsv, data/v15a/histologies.tsv, the
# fusion-of-interest summaries and data/v15a/histologies-v15a-changes.tsv (one row
# per change, for the release notes).
#
# Usage: Rscript scripts/v15a-histologies.R
################################################################################

suppressPackageStartupMessages(library(tidyverse))

root_dir <- rprojroot::find_root(rprojroot::has_dir(".git"))
in_dir <- file.path(root_dir, "data", "v15")
out_dir <- file.path(root_dir, "data", "v15a")
dir.create(out_dir, showWarnings = FALSE)

# 1. the onco1500 panel tumors
bed_map <- read_tsv(file.path(in_dir, "biospecimen_id_to_bed_map.tsv"),
                    col_types = cols(.default = "c"))
panel_ids <- bed_map %>%
  filter(str_detect(bed_to_use, "^onco1500")) %>%
  pull(Kids_First_Biospecimen_ID) %>%
  unique()
stopifnot(length(panel_ids) == 117)
panel_normals <- read_tsv(file.path(root_dir, "scripts", "input",
                                    "mioncoseq-onco1500-matched-normals.tsv"),
                          col_types = cols(.default = "c"))
normal_ids <- panel_normals$Kids_First_Biospecimen_ID
stopifnot(length(normal_ids) == 117, !anyDuplicated(normal_ids),
          all(panel_normals$panel_tumor_biospecimen_id %in% panel_ids))

# set field `column` of the rows in `ids` to `value`, checking the old value
edit_field <- function(lines, column, ids, old, value) {
  header <- strsplit(lines[1], "\t", fixed = TRUE)[[1]]
  id_col <- match("Kids_First_Biospecimen_ID", header)
  col <- match(column, header)
  stopifnot(!is.na(id_col), !is.na(col))
  # str_split() keeps a trailing empty field (strsplit() would drop it and write
  # the row back one tab short)
  fields <- str_split(lines[-1], fixed("\t"))
  stopifnot(all(lengths(fields) == length(header)))
  row_ids <- vapply(fields, `[`, "", id_col)
  hit <- which(row_ids %in% ids)
  if (length(hit) != length(ids)) stop("Not all IDs are in the file: ", length(hit), " of ", length(ids))
  old_values <- vapply(fields[hit], `[`, "", col)
  if (!all(old_values == old)) stop(column, " is not ", old, " for every listed row")
  for (i in hit) {
    f <- fields[[i]]
    f[col] <- value
    lines[i + 1] <- paste(f, collapse = "\t")
  }
  list(lines = lines,
       changes = tibble(Kids_First_Biospecimen_ID = row_ids[hit], column = column,
                        v15 = old_values, v15a = value))
}

# 2. the DGD double registration
drop_id <- "BS_NC976TBP"
drop_expected <- c(Kids_First_Participant_ID = "PT_BZ0KR7Q1", sample_id = "ET_DRG8ESCE",
                   aliquot_id = "ET_DRG8ESCE_DGD_FUSIP_64")

# drop the rows of biospecimen `id`, checking the listed fields
drop_rows <- function(lines, id, expected = NULL) {
  header <- strsplit(lines[1], "\t", fixed = TRUE)[[1]]
  fields <- strsplit(lines[-1], "\t", fixed = TRUE)
  id_col <- match("Kids_First_Biospecimen_ID", header)
  hit <- which(vapply(fields, `[`, "", id_col) == id)
  for (column in names(expected)) {
    values <- vapply(fields[hit], `[`, "", match(column, header))
    if (!all(values == expected[[column]])) stop(id, ": ", column, " is not ", expected[[column]])
  }
  list(lines = if (length(hit)) lines[-(hit + 1)] else lines, n = length(hit))
}

changes <- list()
for (file in c("histologies-base.tsv", "histologies.tsv")) {
  lines <- read_lines(file.path(in_dir, file))
  res <- edit_field(lines, "experimental_strategy", c(panel_ids, normal_ids),
                    old = "WXS", value = "Targeted Sequencing")
  dropped <- drop_rows(res$lines, drop_id, drop_expected)
  stopifnot(dropped$n == 1)
  out_file <- file.path(out_dir, file)
  # write the lines back with the same line ending (\n) as v15
  writeLines(dropped$lines, out_file, sep = "\n", useBytes = TRUE)
  # nothing but the edited rows differs from v15
  stopifnot(length(res$lines) == length(lines),
            sum(res$lines != lines) == length(panel_ids) + length(normal_ids),
            length(dropped$lines) == length(lines) - 1)
  changes[[file]] <- bind_rows(
    mutate(res$changes, reason = if_else(Kids_First_Biospecimen_ID %in% normal_ids,
                                         "matched normal of a Mioncoseq onco1500 panel tumor (opc-histologies-qc#67)",
                                         "Mioncoseq onco1500 panel tumor (opc-histologies-qc#67)")),
    tibble(Kids_First_Biospecimen_ID = drop_id, column = "row", v15 = "present", v15a = "dropped",
           reason = "DGD double registration of ET_DRG8ESCE under PT_BZ0KR7Q1 (#18)")) %>%
    mutate(file = file, .before = 1)
  message(file, ": ", length(panel_ids), " tumors and ", length(normal_ids),
          " normals changed (experimental_strategy WXS -> Targeted Sequencing), ",
          drop_id, " dropped")
}

# the fusion-of-interest summaries, without the dropped biospecimen
for (file in list.files(in_dir, pattern = "^fusion_summary_.*_foi\\.tsv$")) {
  lines <- read_lines(file.path(in_dir, file))
  dropped <- drop_rows(lines, drop_id)
  writeLines(dropped$lines, file.path(out_dir, file), sep = "\n", useBytes = TRUE)
  if (dropped$n > 0) {
    changes[[file]] <- tibble(file = file, Kids_First_Biospecimen_ID = drop_id, column = "row",
                              v15 = "present", v15a = "dropped",
                              reason = "DGD double registration of ET_DRG8ESCE under PT_BZ0KR7Q1 (#18)")
    message(file, ": ", drop_id, " dropped")
  }
}

bind_rows(changes) %>%
  write_tsv(file.path(out_dir, "histologies-v15a-changes.tsv"))
