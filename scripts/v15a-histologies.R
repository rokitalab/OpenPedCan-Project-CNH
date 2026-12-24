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
#   1. Mioncoseq onco1500 panel tumors and normals (rokitalab/opc-histologies-qc#67, #68):
#      experimental_strategy WXS -> Targeted Sequencing for every biospecimen whose
#      bait set is an onco1500 panel in the warehouse WXS/targeted metrics report of
#      the opc-histologies-qc submodule
#      (input/warehouse/bix_wxs_target_sample_metrics_report.csv), the source v16
#      uses (scripts/v16.R there). In v15 these are 117 tumors and 119 normals
#      (the report's other 86 onco1500 biospecimens are not in v15). The tumors'
#      copy number was already removed in v15a (#192).
#   2. RNA_library names of the histologies build in opc-histologies-qc
#      (02-apply-histology-fixes.R; OpenPedCan-Project-CNH#47): exome_capture ->
#      exome capture (the spelling of the 10 v15 rows that already have it, so the
#      value has one spelling) and stranded -> total RNA stranded.
#   3. DGD double registration (#18): ET_DRG8ESCE has one fusion panel aliquot
#      (ET_DRG8ESCE_DGD_FUSIP_64) registered under two participants, PT_BZ0KR7Q1
#      (no sex, race or ethnicity) and PT_P6GA1ZBD. The PT_BZ0KR7Q1 row
#      (BS_NC976TBP, no data in any release file) is dropped from histologies. Three other DGD samples have
#      two fusion panel rows with different run numbers (repeat runs of one
#      participant); they are kept.
#   4. TGen Strexome exomes (#193, #207): the 31 TGen PBTA WXS tumors and their 31 TGen
#      WXS matched normals (scripts/v15a-tgen-strexome-wxs.tsv) are dropped. Their
#      variant and copy number calls were run with the IDT xGen beds on Strexome
#      libraries; they come back after the rerun (#207). The other release files drop
#      them with scripts/v15a-drop-tgen-wxs.sh.
#
# The fusion-of-interest summaries (fusion_summary_*_foi.tsv) are not in v15a: no
# module reads them. The independent-specimen lists are not copied: analyses/independent-samples makes them from the v15a histologies
# (independent-specimens.tsv.gz), so the relabelled panel tumors are picked as
# Targeted Sequencing.
#
# Output: data/v15a/histologies-base.tsv, data/v15a/histologies.tsv and
# data/v15a/histologies-v15a-changes.tsv (one row per change, for the release notes).
#
# Usage: Rscript scripts/v15a-histologies.R
#
# One-off script for v15a. It needs access to the private opc-histologies-qc submodule,
# and it stops unless it finds the counts expected for the v15 files (117, 119, 1,585
# and 1,986 rows).
################################################################################

suppressPackageStartupMessages(library(tidyverse))

root_dir <- rprojroot::find_root(rprojroot::has_dir(".git"))
in_dir <- file.path(root_dir, "data", "v15")
out_dir <- file.path(root_dir, "data", "v15a")
dir.create(out_dir, showWarnings = FALSE)

# 1. the onco1500 panel biospecimens, from the warehouse report in the
# opc-histologies-qc submodule (git submodule update --init)
qc_dir <- file.path(root_dir, "analyses", "molecular-subtyping-integrate", "opc-histologies-qc")
metrics_file <- file.path(qc_dir, "input", "warehouse", "bix_wxs_target_sample_metrics_report.csv")
if (!file.exists(metrics_file)) stop(metrics_file, " is missing: run git submodule update --init")
onco1500_ids <- read_csv(metrics_file, guess_max = 100000, show_col_types = FALSE,
                         col_types = cols(.default = "c")) %>%
  filter(str_detect(BAIT_SET, "^onco1500")) %>%
  pull(biospecimen_id) %>%
  unique()
v15_base <- read_tsv(file.path(in_dir, "histologies-base.tsv"), guess_max = 100000,
                     col_types = cols(.default = "c"))
panel_rows <- v15_base %>% filter(Kids_First_Biospecimen_ID %in% onco1500_ids)
stopifnot(all(panel_rows$experimental_strategy == "WXS"),
          all(panel_rows$sub_cohort == "Mioncoseq"))
panel_ids <- panel_rows$Kids_First_Biospecimen_ID[panel_rows$sample_type == "Tumor"]
normal_ids <- panel_rows$Kids_First_Biospecimen_ID[panel_rows$sample_type == "Normal"]
stopifnot(length(panel_ids) + length(normal_ids) == nrow(panel_rows),
          length(panel_ids) == 117, length(normal_ids) == 119)
# the panel tumors of the bed map are among them
bed_panel <- read_tsv(file.path(in_dir, "biospecimen_id_to_bed_map.tsv"),
                      col_types = cols(.default = "c")) %>%
  filter(str_detect(bed_to_use, "^onco1500")) %>%
  pull(Kids_First_Biospecimen_ID)
stopifnot(all(bed_panel %in% panel_ids))

# 2. RNA_library: the names opc-histologies-qc writes
exome_ids <- v15_base$Kids_First_Biospecimen_ID[v15_base$RNA_library %in% "exome_capture"]
stranded_ids <- v15_base$Kids_First_Biospecimen_ID[v15_base$RNA_library %in% "stranded"]
stopifnot(length(exome_ids) == 1585, length(stranded_ids) == 1986,
          !any(c(exome_ids, stranded_ids) %in% c(panel_ids, normal_ids)))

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

# 3. the DGD double registration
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

# 4. the TGen Strexome exomes
tgen <- read_tsv(file.path(root_dir, "scripts", "v15a-tgen-strexome-wxs.tsv"),
                 col_types = cols(.default = "c"))
stopifnot(nrow(tgen) == 62, sum(tgen$sample_type == "Tumor") == 31,
          sum(tgen$sample_type == "Normal") == 31)

changes <- list()
for (file in c("histologies-base.tsv", "histologies.tsv")) {
  lines <- read_lines(file.path(in_dir, file))
  res <- edit_field(lines, "experimental_strategy", c(panel_ids, normal_ids),
                    old = "WXS", value = "Targeted Sequencing")
  res_rna <- edit_field(res$lines, "RNA_library", exome_ids,
                        old = "exome_capture", value = "exome capture")
  res_str <- edit_field(res_rna$lines, "RNA_library", stranded_ids,
                        old = "stranded", value = "total RNA stranded")
  res$changes <- bind_rows(
    mutate(res$changes, reason = if_else(Kids_First_Biospecimen_ID %in% normal_ids,
                                         "Mioncoseq onco1500 panel normal (opc-histologies-qc#67)",
                                         "Mioncoseq onco1500 panel tumor (opc-histologies-qc#67)")),
    mutate(res_rna$changes, reason = "RNA_library name of opc-histologies-qc (exome capture)"),
    mutate(res_str$changes, reason = "RNA_library name of opc-histologies-qc (total RNA stranded, #47)"))
  res$lines <- res_str$lines
  dropped <- drop_rows(res$lines, drop_id, drop_expected)
  stopifnot(dropped$n == 1)
  for (i in seq_len(nrow(tgen))) {
    d <- drop_rows(dropped$lines, tgen$Kids_First_Biospecimen_ID[i],
                   c(experimental_strategy = "WXS", sample_type = tgen$sample_type[i],
                     Kids_First_Participant_ID = tgen$Kids_First_Participant_ID[i],
                     seq_center = "The Translational Genomics Research Institute"))
    stopifnot(d$n == 1)
    dropped$lines <- d$lines
  }
  out_file <- file.path(out_dir, file)
  # write the lines back with the same line ending (\n) as v15
  writeLines(dropped$lines, out_file, sep = "\n", useBytes = TRUE)
  # nothing but the edited rows differs from v15
  stopifnot(length(res$lines) == length(lines),
            sum(res$lines != lines) == length(panel_ids) + length(normal_ids) + length(exome_ids) +
              length(stranded_ids),
            length(dropped$lines) == length(lines) - 1 - nrow(tgen))
  changes[[file]] <- bind_rows(
    res$changes,
    tibble(Kids_First_Biospecimen_ID = drop_id, column = "row", v15 = "present", v15a = "dropped",
           reason = "DGD double registration of ET_DRG8ESCE under PT_BZ0KR7Q1 (#18)"),
    tibble(Kids_First_Biospecimen_ID = tgen$Kids_First_Biospecimen_ID, column = "row",
           v15 = "present", v15a = "dropped",
           reason = paste0("TGen Strexome WXS ", tolower(tgen$sample_type),
                           ", called with xGen beds; back after the rerun (#193, #207)"))) %>%
    mutate(file = file, .before = 1)
  message(file, ": ", length(panel_ids), " tumors and ", length(normal_ids),
          " normals changed (experimental_strategy WXS -> Targeted Sequencing), ",
          length(exome_ids), " RNA_library exome_capture -> exome capture, ",
          length(stranded_ids), " stranded -> total RNA stranded, ",
          drop_id, " and ", nrow(tgen), " TGen Strexome exomes dropped")
}

bind_rows(changes) %>%
  write_tsv(file.path(out_dir, "histologies-v15a-changes.tsv"))
