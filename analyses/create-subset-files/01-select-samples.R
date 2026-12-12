################################################################################
# 01-select-samples.R
#
# Select the participants and methylation arrays of the testing release (the
# subset of a data release that the CI jobs run on).
#
# Participants: every biospecimen of a selected participant is kept in every file,
# so the files of the testing release agree with each other. The participants are
#   library    per cohort and RNA library, half female and half male, preferring
#              participants with DNA and RNA data ("matched": in every file marked
#              matched in input/subset-files.tsv); the share of each stratum is the
#              one of the earlier subset scripts, at least 2 participants
#   histology  1 matched participant of every broad histology, so the disease
#              branches of the subtyping modules get tumors
# plus the biospecimens of the positive examples that modules need (TP53/NF1
# classifier, chordoma, embryonal, batch correction, non-GATK SV): these biospecimens
# only, not every sample of their participants, to keep the files small.
#   file       at least 2 participants of every data file
#   extra      10% more participants without matched data, to test the code on
#              samples missing from some files
# (the participants and their reason are in subset-participants.tsv)
# Methylation arrays (the beta values are subset by array, not by participant):
#   subtyping  the arrays the molecular subtyping reads: all medulloblastoma arrays,
#              all IDH-mutant astrocytoma arrays, a sample of each non-IDH glioma
#              class and the tumors reviewed for G-CIMP
#   participant the arrays of the selected participants
#   array type at least --methyl_per_type arrays of each array type (450k, EPIC,
#              EPICv2), from the independent-specimen methyl lists where possible.
#              Histologies has no array type: it is read from the beta values,
#              where each array type has values in its own set of rows.
#
# Output (results/): subset-participants.tsv, subset-biospecimens.tsv,
#   subset-methyl-arrays.tsv, methyl-array-types.tsv
#
# Usage: Rscript 01-select-samples.R --release v15a --fallback v15
################################################################################

suppressPackageStartupMessages(library(optparse))
source(file.path(rprojroot::find_root(rprojroot::has_dir(".git")),
                 "analyses", "create-subset-files", "util", "subset-utils.R"))

option_list <- list(
  make_option("--release", default = "v15a", help = "release folder in data/ [%default]"),
  make_option("--fallback", default = "v15",
              help = "folder in data/ for files the release folder lacks [%default]"),
  make_option("--num_matched", type = "integer", default = 15,
              help = "scale of the per-library quotas [%default]"),
  make_option("--per_histology", type = "integer", default = 1,
              help = "matched participants per broad histology [%default]"),
  make_option("--methyl_per_type", type = "integer", default = 10,
              help = "minimum arrays per methylation array type [%default]"),
  make_option("--seed", type = "integer", default = 2026, help = "random seed [%default]")
)
opt <- parse_args(OptionParser(option_list = option_list))
set.seed(opt$seed)
dir.create(results_dir, showWarnings = FALSE)
dirs <- release_dirs(opt$release, opt$fallback)
con <- duckdb_connect()
on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)

#### Positive examples -----------------------------------------------------------
# See the 00-enrich-*.Rmd notebooks for how the TP53 and batch correction examples
# were chosen.
controls <- list(
  tp53_dnaseq = c("BS_16FT8V4B", "BS_B9QP40ER", "BS_7KR13R3P", "BS_K2K5YSDS",
                  "TARGET-30-PAPBGH-01A-01W", "TARGET-40-PARGTM-01A-01D",
                  "TARGET-40-PATPBS-01A-01D", "BS_1XSM0T7R", "BS_YG6FYM9A",
                  "BS_QBPZQF73", "BS_S8M4XW3Z", "BS_X2VRDBVG", "BS_YETTZ1NC",
                  "TARGET-40-PATEEM-01A-01Y"),
  tp53_rnaseq = c("BS_E4QK839R", "BS_XZM79E42", "BS_8ZY4GST0", "BS_S5KDWVEA",
                  "TARGET-30-PAPBGH-01A-01R", "TARGET-40-PARGTM-01A-01R",
                  "TARGET-40-PATPBS-01A-01R", "BS_1719EQ53", "BS_D5MT05YK",
                  "BS_NW3NGVR8", "BS_3RAM3K7B", "BS_NJ4WPQVK",
                  "TARGET-40-PATEEM-01A-01R"),
  chordoma = c("BS_JTBM5TSE", "BS_9GN1QA3Q", "BS_67PX06P3", "BS_YB07VF1X"),
  embryonal_lin28a = c("BS_MVQYCQMP", "BS_KHHXRWMZ", "BS_685DACMS"),
  batch_polya_mycn_amp = c("TARGET-30-PALKUC-01A-01R", "TARGET-30-PAMMXF-01A-01R",
                           "TARGET-30-PAMZGT-01A-01R", "TARGET-30-PAPBJE-01A-01R",
                           "TARGET-30-PAPTFZ-01A-01R"),
  batch_polya_mycn_nonamp = c("TARGET-30-PAISNS-01A-01R", "TARGET-30-PARZCJ-01A-01R",
                              "TARGET-30-PASFGG-01A-01R", "TARGET-30-PASSRS-01A-01R",
                              "TARGET-30-PASTKC-01A-01R"),
  batch_stranded_dmg = c("BS_1A6MQ9ZA", "BS_D29RPBSZ", "BS_MB7WN0ZB", "BS_TM9MH0RP",
                         "BS_ZVWE73JZ"),
  batch_polya_dmg = c("BS_0VXZCRJS", "BS_G3NN392N", "BS_XM1AHBDJ", "BS_Z3RCA1T9",
                      "BS_ZF6BSFNF"),
  batch_stranded_hgg = c("BS_49FQXT2E", "BS_FEV5A0HN", "BS_M8EA6R2A", "BS_T9A8JJW5",
                         "BS_X23724NJ"),
  batch_polya_hgg = c("BS_4PPHAQXF", "BS_58YXHGAJ", "BS_HWGWYCY7", "BS_R7NTZR4C",
                      "BS_SNVM7CZT"),
  non_gatk_sv = c("BS_Y4CC9PKT", "BS_4QH8B0VS")
)

# share of the participant quota per cohort and RNA library (earlier subset scripts);
# other strata get default_share
library_share <- tribble(
  ~cohort, ~RNA_library, ~share,
  "PBTA", "poly-A", 0.1,
  "TARGET", "poly-A", 0.1,
  "TARGET", "poly-A stranded", 0.6,
  "PBTA", "stranded", 0.89,
  "TARGET", "stranded", 0.3,
  "GMKF", "stranded", 1.0,
  "PBTA", "exome_capture", 0.01,
  "DGD", "exome_capture", 1.0
)
default_share <- 0.1
exclude_cohorts <- c("TCGA", "GTEx")
min_per_stratum <- 2

#### Histologies and the IDs of each file ----------------------------------------

message("Reading histologies")
hist <- read_tsv(resolve_file("histologies.tsv", dirs), guess_max = 100000,
                 col_types = cols(.default = "c"))
# biospecimen to participant, without the experimental strategies that are subset
# separately (methylation) or not at all (proteomics, miRNA)
id_map <- hist %>%
  filter(!experimental_strategy %in% c("Methylation", "Whole Cell Proteomics",
                                       "Phospho-Proteomics", "miRNA-Seq")) %>%
  distinct(Kids_First_Participant_ID, Kids_First_Biospecimen_ID)

message("Reading the biospecimen IDs of each file")
spec <- read_spec(dirs)
file_ids <- map(seq_len(nrow(spec)), ~ spec_ids(con, spec[.x, ])) %>% set_names(spec$file)
file_participants <- map(file_ids, ~ unique(id_map$Kids_First_Participant_ID[
  id_map$Kids_First_Biospecimen_ID %in% .x]))
walk2(spec$file, file_participants, ~ message(sprintf("  %-70s %6d participants", .x, length(.y))))

# participants of the cohorts that no CI job reads (TCGA and GTEx: adult tumors and
# normal tissues, with matrices of their own that the testing release does not have)
# are not selected; "with data" counts the data files, not the derived lists
# (independent specimens, fusion summaries), which list samples of every cohort
excluded <- unique(hist$Kids_First_Participant_ID[hist$cohort %in% exclude_cohorts])
data_files <- spec$file[!str_detect(spec$file, "^independent-specimens|^fusion_summary")]
matched <- setdiff(reduce(file_participants[spec$file[spec$matched]], intersect), excluded)
with_data <- setdiff(unique(unlist(file_participants[data_files])), excluded)
message(length(matched), " participants with matched DNA and RNA data; ",
        length(with_data), " with any data")
stopifnot(length(matched) > 0)

#### Participants ----------------------------------------------------------------

# sample n participants from x, half female and half male where possible
sample_by_sex <- function(x, n) {
  if (length(x) <= n) return(x)
  sex <- hist$reported_gender[match(x, hist$Kids_First_Participant_ID)]
  female <- x[sex %in% "Female"]
  male <- x[sex %in% "Male"]
  pick <- c(sample(female, min(length(female), ceiling(n / 2))),
            sample(male, min(length(male), floor(n / 2))))
  rest <- setdiff(x, pick)
  c(pick, sample(rest, min(length(rest), n - length(pick))))
}

# per cohort and RNA library; matched participants first, then any with data
rna_rows <- hist %>%
  filter(!is.na(RNA_library), Kids_First_Participant_ID %in% with_data) %>%
  mutate(RNA_library = str_replace(RNA_library, "exome capture", "exome_capture"))
strata <- rna_rows %>%
  distinct(cohort, RNA_library) %>%
  left_join(library_share, by = c("cohort", "RNA_library")) %>%
  mutate(share = replace_na(share, default_share),
         n = pmax(min_per_stratum, ceiling(share * opt$num_matched)))
library_pick <- pmap_dfr(strata, function(cohort, RNA_library, share, n) {
  pool <- unique(rna_rows$Kids_First_Participant_ID[
    rna_rows$cohort == cohort & rna_rows$RNA_library == RNA_library])
  pool_matched <- intersect(pool, matched)
  pick <- sample_by_sex(pool_matched, n)
  if (length(pick) < n) pick <- c(pick, sample_by_sex(setdiff(pool, pick), n - length(pick)))
  tibble(Kids_First_Participant_ID = pick,
         reason = paste0("library: ", cohort, " ", RNA_library))
})

# per broad histology, from the matched participants
tumors <- hist %>%
  filter(sample_type == "Tumor", !is.na(broad_histology),
         Kids_First_Participant_ID %in% matched)
histology_pick <- tumors %>%
  distinct(broad_histology, Kids_First_Participant_ID) %>%
  group_by(broad_histology) %>%
  group_modify(~ tibble(Kids_First_Participant_ID =
                          sample_by_sex(.x$Kids_First_Participant_ID, opt$per_histology))) %>%
  ungroup() %>%
  transmute(Kids_First_Participant_ID, reason = paste0("histology: ", broad_histology))

# positive examples: every one must be in histologies
control_ids <- enframe(controls, "control", "Kids_First_Biospecimen_ID") %>% unnest(Kids_First_Biospecimen_ID)
missing <- setdiff(control_ids$Kids_First_Biospecimen_ID, hist$Kids_First_Biospecimen_ID)
if (length(missing) > 0) stop("Positive examples not in histologies: ", paste(missing, collapse = ", "))
not_in_files <- setdiff(control_ids$Kids_First_Biospecimen_ID, unlist(file_ids))
if (length(not_in_files) > 0) {
  warning("Positive examples in no subset file: ", paste(not_in_files, collapse = ", "))
}
selected <- bind_rows(library_pick, histology_pick)

# every data file gets at least min_per_file participants (e.g. the 17 participants
# of the tumor-only copy number, which the strata above rarely reach)
min_per_file <- 2
for (f in data_files) {
  pool <- setdiff(file_participants[[f]], excluded)
  short <- min_per_file - length(intersect(pool, selected$Kids_First_Participant_ID))
  if (short <= 0 || length(pool) == 0) next
  pick <- sample_by_sex(setdiff(pool, selected$Kids_First_Participant_ID), short)
  selected <- bind_rows(selected, tibble(Kids_First_Participant_ID = pick, reason = paste0("file: ", f)))
}
n_extra <- ceiling(0.1 * n_distinct(selected$Kids_First_Participant_ID))
extra_pool <- setdiff(with_data, c(matched, selected$Kids_First_Participant_ID))
extra_pick <- tibble(Kids_First_Participant_ID = sample(extra_pool, min(n_extra, length(extra_pool))),
                     reason = "extra: not matched")
participants <- bind_rows(selected, extra_pick) %>% distinct()

biospecimens <- id_map %>%
  filter(Kids_First_Participant_ID %in% participants$Kids_First_Participant_ID) %>%
  mutate(reason = "participant") %>%
  bind_rows(control_ids %>%
              transmute(Kids_First_Participant_ID = hist$Kids_First_Participant_ID[
                          match(Kids_First_Biospecimen_ID, hist$Kids_First_Biospecimen_ID)],
                        Kids_First_Biospecimen_ID, reason = paste0("control: ", control))) %>%
  group_by(Kids_First_Participant_ID, Kids_First_Biospecimen_ID) %>%
  summarise(reason = paste(unique(reason), collapse = "; "), .groups = "drop") %>%
  arrange(Kids_First_Participant_ID, Kids_First_Biospecimen_ID)
message(n_distinct(participants$Kids_First_Participant_ID), " participants and ",
        nrow(control_ids), " positive examples: ", nrow(biospecimens), " biospecimens")
print(count(participants, reason = str_extract(reason, "^[a-z]+")))

write_tsv(participants, file.path(results_dir, "subset-participants.tsv"))
write_tsv(biospecimens, file.path(results_dir, "subset-biospecimens.tsv"))

#### Methylation arrays ----------------------------------------------------------

beta_file <- resolve_file("methyl-beta-values.parquet", dirs[1])
beta_columns <- parquet_columns(con, beta_file)
arrays <- beta_columns[-1]
message("Methylation: ", length(arrays), " arrays")

# Array type. Every array type has values in its own rows of the beta values
# (450k rows are a subset of the EPIC rows; EPICv2 arrays have their own copy of
# the probe rows). Arrays with the same present rows, in every 500th row, are of one
# type. The type with rows shared with no other type is EPICv2; of the others the one
# with fewer rows is 450k.
# (read in chunks of arrays: all 2,782 columns at once do not fit in 8 GB)
present <- map(split(arrays, ceiling(seq_along(arrays) / 200)), function(chunk) {
  x <- dbGetQuery(con, sprintf(
    "SELECT file_row_number, %s FROM read_parquet(%s, file_row_number = true)
     WHERE file_row_number %% 500 = 0 ORDER BY file_row_number",
    paste(sprintf("%s IS NOT NULL AS %s", sql_ident(chunk), sql_ident(chunk)), collapse = ", "),
    sql_str(beta_file)))
  as.matrix(x[, -1, drop = FALSE])
})
present <- do.call(cbind, unname(present))
signature <- apply(present, 2, function(x) paste(which(x), collapse = ","))
groups <- unique(signature)
if (length(groups) > 5) stop(length(groups), " patterns of present rows: array types unclear")
group_rows <- map(groups, ~ as.integer(strsplit(.x, ",")[[1]]))
overlaps <- map_lgl(seq_along(groups), function(i) {
  any(map_lgl(seq_along(groups)[-i], ~ length(intersect(group_rows[[i]], group_rows[[.x]])) > 0))
})
type_of_group <- rep(NA_character_, length(groups))
type_of_group[!overlaps] <- if (sum(!overlaps) == 1) "EPICv2" else paste0("group_", which(!overlaps))
shared <- which(overlaps)
if (length(shared) == 2) {
  type_of_group[shared[order(lengths(group_rows[shared]))]] <- c("450k", "EPIC")
} else if (length(shared) > 0) {
  type_of_group[shared] <- paste0("group_", shared)
}
array_types <- tibble(Kids_First_Biospecimen_ID = arrays,
                      array_type = type_of_group[match(signature, groups)],
                      rows_present_in_sample = colSums(present))
print(count(array_types, array_type, rows_present_in_sample))
write_tsv(array_types, file.path(results_dir, "methyl-array-types.tsv"))

# arrays the molecular subtyping reads
calls_file <- file.path(root_dir, "analyses", "molecular-subtyping", "results", "methylation_calls.tsv")
if (!file.exists(calls_file)) stop(calls_file, " is missing: run molecular-subtyping/01-build-methylation-calls.R")
methyl_hist <- hist %>%
  filter(experimental_strategy == "Methylation", Kids_First_Biospecimen_ID %in% arrays) %>%
  select(Kids_First_Biospecimen_ID, Kids_First_Participant_ID, sample_id, pathology_diagnosis)
calls <- read_tsv(calls_file, col_types = cols(.default = "c")) %>%
  inner_join(methyl_hist, by = "Kids_First_Biospecimen_ID")
is_mb <- function(x) str_detect(replace_na(x, ""), regex("medulloblastoma", ignore_case = TRUE))
mb_ids <- union(
  calls$Kids_First_Biospecimen_ID[str_detect(replace_na(calls$OPC_molecular_subtype, ""), "^MB, ") |
                                    is_mb(calls$pathology_diagnosis)],
  methyl_hist$Kids_First_Biospecimen_ID[is_mb(methyl_hist$pathology_diagnosis)])
mut_classes <- c("A_IDH_LG", "A_IDH_HG")
nonidh_classes <- c("DMG_K27", "DMG_EGFR", "PA_INF", "PA_MID", "PA_CORT", "PXA",
                    "pedHGG_A", "pedHGG_RTK1A", "pedHGG_RTK1B", "pedHGG_RTK1C",
                    "pedHGG_RTK2A", "pedHGG_RTK2B", "pedHGG_MYCN", "HGG_E", "HGAP",
                    "GBM_MES_TYP", "GBM_MES_ATYP", "GBM_RTK1")
reviewed_samples <- c("7316-6389", "7316-526", "7316-1946", "7316-804", "7316-4917",
                      "7316-4993", "7316-4215", "7316-3165", "7316-4310")
mut_ids <- calls$Kids_First_Biospecimen_ID[calls$methyl_class %in% mut_classes]
nonidh_ids <- calls %>%
  filter(methyl_class %in% nonidh_classes) %>%
  group_by(methyl_class) %>% slice_sample(n = 6) %>% ungroup() %>%
  pull(Kids_First_Biospecimen_ID)
reviewed_ids <- methyl_hist$Kids_First_Biospecimen_ID[methyl_hist$sample_id %in% reviewed_samples]

methyl_pick <- bind_rows(
  tibble(Kids_First_Biospecimen_ID = mb_ids, reason = "subtyping: medulloblastoma"),
  tibble(Kids_First_Biospecimen_ID = mut_ids, reason = "subtyping: IDH-mutant astrocytoma"),
  tibble(Kids_First_Biospecimen_ID = nonidh_ids, reason = "subtyping: non-IDH glioma class"),
  tibble(Kids_First_Biospecimen_ID = reviewed_ids, reason = "subtyping: reviewed for G-CIMP"),
  tibble(Kids_First_Biospecimen_ID = methyl_hist$Kids_First_Biospecimen_ID[
    methyl_hist$Kids_First_Participant_ID %in% participants$Kids_First_Participant_ID],
    reason = "participant")
)

# top up each array type, from the independent-specimen methyl lists first
methyl_lists <- list.files(dirs, pattern = "^independent-specimens\\.methyl\\..*\\.tsv$", full.names = TRUE)
independent_arrays <- unique(unlist(map(methyl_lists, ~ read_tsv(.x, col_types = cols(.default = "c"))$Kids_First_Biospecimen_ID)))
for (type in unique(array_types$array_type)) {
  of_type <- array_types$Kids_First_Biospecimen_ID[array_types$array_type == type]
  have <- intersect(unique(methyl_pick$Kids_First_Biospecimen_ID), of_type)
  need <- opt$methyl_per_type - length(have)
  if (need <= 0) next
  pool <- setdiff(of_type, have)
  pool <- c(sample(intersect(pool, independent_arrays)), sample(setdiff(pool, independent_arrays)))
  methyl_pick <- bind_rows(methyl_pick, tibble(Kids_First_Biospecimen_ID = head(pool, need),
                                               reason = paste0("array type: ", type)))
}
methyl_pick <- methyl_pick %>%
  distinct() %>%
  left_join(select(array_types, Kids_First_Biospecimen_ID, array_type), by = "Kids_First_Biospecimen_ID")
message(n_distinct(methyl_pick$Kids_First_Biospecimen_ID), " methylation arrays")
print(methyl_pick %>% distinct(Kids_First_Biospecimen_ID, array_type) %>% count(array_type))
write_tsv(methyl_pick, file.path(results_dir, "subset-methyl-arrays.tsv"))
