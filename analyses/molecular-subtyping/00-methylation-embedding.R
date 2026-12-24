################################################################################
# 00-methylation-embedding.R
#
# The methylation space of the PBTA arrays: a PCA and a UMAP of one array per PBTA patient
# (the methyl primary-plus independent specimen list, scripts/utils/opc-independent.R), and
# the metrics of the space, to look up where an array sits next to the others and to
# the classifier calls. The other steps and 12-plot-methylation-embedding.R read
# the results; this step reads only the beta values, the histologies and the
# classifier output of input/bti_methylation_classifications.tsv.
#
# Probes: the 20,000 most variable probes (variance) among the probes with a value in
# every PBTA array, leaving out the probes on chromosomes X and Y (the chromosome of a
# probe is from the EPIC v2 annotation, matched on the probe name without the EPIC v2
# suffix; probes without an annotation are kept and counted in the log).
# UMAP: uwot::umap (15 neighbors, minimum distance 0.01, one thread and a seed, so the
# layout is the same at every run) on the beta values of those probes, as the DKFZ
# v12.8 classifier paper does (Sill et al., Cancer Cell 2026: the probes with the
# highest standard deviation, 10,000 of them, and no probes left out). PCA: prcomp on
# the centered beta values of the same probes.
#
# Metrics of the space (the DKFZ v12.8 superfamily with a score of 0.8 or more is the
# label): the variance explained by each of the first 50 PCs; for every array, the
# fraction of its 15 nearest arrays in the first 20 PCs that have the same label and the
# most common label of those arrays; the silhouette width of each label in the same
# space.
#
# Results (results/): methylation_embedding_coordinates.tsv (one row per array: the
# UMAP and PC1-PC5 coordinates, the DKFZ v12.8 and NIH v3.1 calls, the neighbor
# agreement and the silhouette), methylation_pca_variance.tsv,
# methylation_embedding_metrics.tsv (per label) and methylation_embedding_probes.tsv.
#
# Needs the beta values: data/parquet/methyl-beta-values.parquet (bash
# scripts/download-parquet.sh methyl-beta-values). The pass over the arrays is the slow
# part: set EMBED_CACHE to a file to keep the probe statistics for a second run.
#
# Usage: Rscript --vanilla 00-methylation-embedding.R
################################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(DBI)
  library(uwot)
})

root_dir <- rprojroot::find_root(rprojroot::has_dir(".git"))
module_dir <- file.path(root_dir, "analyses", "molecular-subtyping")
results_dir <- file.path(module_dir, "results")
input_dir <- file.path(module_dir, "input")
source(file.path(module_dir, "utils", "duckdb-connect.R"))
source(file.path(module_dir, "utils", "methylation-beta.R"))

n_probes <- 20000
seed <- 2024
k_neighbors <- 15
n_pcs_space <- 20
score_cutoff <- 0.8

methyl_parquet <- file.path(root_dir, "data", "parquet", "methyl-beta-values.parquet")
stopifnot(file.exists(methyl_parquet))
con <- connect_duckdb()
src <- sprintf("read_parquet('%s')", normalizePath(methyl_parquet))

### The PBTA arrays -----------------------------------------------------------------

hist <- read_tsv(file.path(root_dir, "data", "histologies-base.tsv"),
                 guess_max = 100000, show_col_types = FALSE) %>%
  filter(experimental_strategy == "Methylation", cohort == "PBTA") %>%
  distinct(Kids_First_Biospecimen_ID, match_id, sample_id, sample_type, composition,
           broad_histology)
# one array per patient: the release list of independent methylation samples (primary
# tumor, or the other timepoint for the patients with no primary array). Replicate arrays
# and later timepoints of a patient sit on top of each other in the space and inflate the
# neighbor agreement.
source(file.path(root_dir, "scripts", "utils", "opc-independent.R"))
n_all <- nrow(hist)
# Without the lists all arrays are used; any other error stops the script (a table with
# only the pre-release lists, for example: this step runs after independent-samples).
list_files <- file.path(root_dir, "data", c("independent-specimens.tsv.gz",
                                            "independent-specimens.methyl.primary-plus.tsv"))
if (any(file.exists(list_files))) {
  independent <- opc_independent("methyl", "primary-plus",
                                 data_dir = file.path(root_dir, "data"))
  hist <- hist %>% filter(Kids_First_Biospecimen_ID %in% independent$Kids_First_Biospecimen_ID)
  message(nrow(hist), " of the ", n_all, " PBTA arrays are independent samples (one per patient)")
} else {
  message("No independent specimen list in data/: all ", n_all, " PBTA arrays are used")
}
# the arrays of the matrix under their biospecimen IDs (some are named by Sentrix ID)
beta_arrays <- beta_array_columns(con, src,
                                  file.path(input_dir, "bti_methylation_classifications.tsv"))
beta_arrays <- beta_arrays %>% filter(array_id %in% hist$Kids_First_Biospecimen_ID)
array_ids <- beta_arrays$array_id
message(length(array_ids), " of the ", nrow(hist), " PBTA arrays of the histologies are in the beta values")
stopifnot(length(array_ids) >= 100)

### Variance of every probe ---------------------------------------------------------

probe_id <- dbGetQuery(con, sprintf("SELECT Probe_ID FROM %s", src))$Probe_ID
message(length(probe_id), " rows, ", length(unique(probe_id)), " probes")

# the beta value matrix can have a second row for a probe (NA for most arrays): count
# the values, their sum and the sum of squares of every row, a batch of arrays at a
# time (the row order is the same in every query)
# The pass over the arrays is cached (scratch/, git-ignored; EMBED_CACHE sets another file, ""
# turns the cache off). The cache is used only when the beta value file (size and
# modification time), the probes and the arrays are the same as when it was written.
cache_file <- Sys.getenv("EMBED_CACHE", file.path(root_dir, "scratch", "methylation-embedding-variance.rds"))
parquet_signature <- paste(file.size(normalizePath(methyl_parquet)),
                           as.numeric(file.mtime(normalizePath(methyl_parquet))))
cached <- if (nzchar(cache_file) && file.exists(cache_file)) readRDS(cache_file) else NULL
if (!is.null(cached) && identical(cached$signature, parquet_signature) &&
    identical(cached$probe_id, probe_id) && identical(cached$array_ids, array_ids)) {
  message("variance pass read from the cache ", cache_file)
  n_values <- cached$n_values; value_sum <- cached$value_sum; value_sumsq <- cached$value_sumsq
} else {
  n_values <- integer(length(probe_id))
  value_sum <- value_sumsq <- numeric(length(probe_id))
  for (batch in split(array_ids, ceiling(seq_along(array_ids) / 50))) {
    m <- dbGetQuery(con, sprintf("SELECT Probe_ID, %s FROM %s",
                                 beta_select_columns(beta_arrays[match(batch, beta_arrays$array_id), ]), src))
    stopifnot(identical(m$Probe_ID, probe_id))
    x <- as.matrix(m[, -1, drop = FALSE])
    present <- !is.na(x)
    x[!present] <- 0
    n_values <- n_values + rowSums(present)
    value_sum <- value_sum + rowSums(x)
    value_sumsq <- value_sumsq + rowSums(x^2)
  }
  rm(m, x, present)
  if (nzchar(cache_file)) {
    dir.create(dirname(cache_file), showWarnings = FALSE, recursive = TRUE)
    saveRDS(list(signature = parquet_signature, probe_id = probe_id, array_ids = array_ids, n_values = n_values,
                 value_sum = value_sum, value_sumsq = value_sumsq), cache_file)
  }
}
# a probe can have two rows (the matrix stacks the arrays of two array types, each row
# NA for the arrays of the other type): add the counts and sums of the rows of a probe
# (an array has a value in only one of them)
by_probe <- factor(probe_id, levels = unique(probe_id))
n_values <- as.integer(rowsum(n_values, by_probe, reorder = FALSE)[, 1])
value_sum <- rowsum(value_sum, by_probe, reorder = FALSE)[, 1]
value_sumsq <- rowsum(value_sumsq, by_probe, reorder = FALSE)[, 1]
probe_id <- levels(by_probe)
stopifnot(max(n_values) <= length(array_ids))
message("probes by the share of arrays with a value: ",
        paste(sprintf("%s%%: %d", c(50, 80, 90, 95, 99, 100),
                      sapply(c(.5, .8, .9, .95, .99, 1), function(f)
                        sum(n_values >= f * length(array_ids)))), collapse = "; "))

probe_stats <- tibble(Probe_ID = probe_id, n_values,
                      variance = (value_sumsq - value_sum^2 / n_values) / (n_values - 1)) %>%
  filter(n_values == length(array_ids))
stopifnot(!anyDuplicated(probe_stats$Probe_ID))
message(nrow(probe_stats), " probes have a value in every array")
stopifnot(nrow(probe_stats) >= n_probes)

### Chromosome of the probes: leave out X and Y --------------------------------------

suppressPackageStartupMessages(
  library(IlluminaHumanMethylationEPICv2anno.20a1.hg38))
anno <- minfi::getAnnotation(IlluminaHumanMethylationEPICv2anno.20a1.hg38)
anno_chr <- tibble(probe_base = sub("_[TB]C[12N]\\d*$", "", rownames(anno)),
                   chr = as.character(anno$chr)) %>%
  distinct(probe_base, .keep_all = TRUE)
probe_stats <- probe_stats %>%
  mutate(probe_base = sub("_[TB]C[12N]\\d*$", "", Probe_ID)) %>%
  left_join(anno_chr, by = "probe_base") %>%
  select(-probe_base)
message("probes without a chromosome annotation: ", sum(is.na(probe_stats$chr)),
        "; on X or Y (left out): ", sum(probe_stats$chr %in% c("chrX", "chrY")))

top_probes <- probe_stats %>%
  filter(!chr %in% c("chrX", "chrY")) %>%
  arrange(desc(variance), Probe_ID) %>%
  head(n_probes)
stopifnot(nrow(top_probes) == n_probes)
message("top probes without a chromosome annotation: ", sum(is.na(top_probes$chr)))
write_tsv(top_probes %>% mutate(variance = signif(variance, 6)),
          file.path(results_dir, "methylation_embedding_probes.tsv"))

### Beta values of the top probes ----------------------------------------------------

dbWriteTable(con, "top_probes", top_probes %>% select(Probe_ID), overwrite = TRUE)
methyl <- dbGetQuery(con, sprintf(
  "SELECT %s FROM %s s JOIN top_probes t ON s.Probe_ID = t.Probe_ID",
  paste0("s.Probe_ID, ", beta_select_columns(beta_arrays, prefix = "s.")), src))
dbDisconnect(con, shutdown = TRUE)
# the rows of a probe have one value per array between them
values <- as.matrix(methyl[, -1])
present <- !is.na(values)
values[!present] <- 0
stopifnot(all(rowsum(present * 1L, methyl$Probe_ID) == 1))
mat <- t(rowsum(values, methyl$Probe_ID))  # arrays x probes
stopifnot(nrow(mat) == length(array_ids), ncol(mat) == n_probes)
rm(methyl, values, present)

### PCA and UMAP --------------------------------------------------------------------

pca <- prcomp(mat, center = TRUE, scale. = FALSE, rank. = 50)
total_variance <- sum(apply(mat, 2, var))
explained <- 100 * pca$sdev[1:50]^2 / total_variance
write_tsv(tibble(PC = paste0("PC", 1:50), variance_explained_percent = round(explained, 3),
                 cumulative_percent = round(cumsum(explained), 3)),
          file.path(results_dir, "methylation_pca_variance.tsv"))
message(sprintf("PC1 %.1f%%, PC2 %.1f%%, first 10 PCs %.1f%%",
                explained[1], explained[2], sum(explained[1:10])))

set.seed(seed)
layout <- uwot::umap(mat, n_neighbors = 15, min_dist = 0.01, n_threads = 1,
                     n_sgd_threads = 1)

### Classifier calls ----------------------------------------------------------------

bti <- read_tsv(file.path(input_dir, "bti_methylation_classifications.tsv"),
                show_col_types = FALSE, guess_max = 100000) %>%
  transmute(Kids_First_Biospecimen_ID = Bioassay_ID,
            dkfz_superfamily = `dkfz_v12.8_superfamily`,
            dkfz_superfamily_score = `dkfz_v12.8_superfamily_maxscore`,
            dkfz_subclass = `dkfz_v12.8_subclass`,
            dkfz_subclass_score = `dkfz_v12.8_subclass_maxscore`,
            nih_superfamily = NIH_v3.1_superfamily,
            nih_class = NIH_v3.1_class, nih_class_score = NIH_v3.1_class_score,
            nih_subclass = NIH_v3.1_subclass,
            nih_subclass_score = NIH_v3.1_subclass_meanscore)

### Metrics of the space ----------------------------------------------------------

coords <- tibble(Kids_First_Biospecimen_ID = rownames(mat),
                 UMAP1 = round(layout[, 1], 4), UMAP2 = round(layout[, 2], 4),
                 PC1 = round(pca$x[, 1], 4), PC2 = round(pca$x[, 2], 4),
                 PC3 = round(pca$x[, 3], 4), PC4 = round(pca$x[, 4], 4),
                 PC5 = round(pca$x[, 5], 4)) %>%
  left_join(hist, by = "Kids_First_Biospecimen_ID") %>%
  left_join(bti, by = "Kids_First_Biospecimen_ID") %>%
  mutate(label = if_else(dkfz_superfamily_score >= score_cutoff, dkfz_superfamily,
                         NA_character_))

dist_all <- as.matrix(dist(pca$x[, 1:n_pcs_space]))
dist_nn <- dist_all
diag(dist_nn) <- Inf
nearest <- t(apply(dist_nn, 1, function(d) order(d)[seq_len(k_neighbors)]))
lab <- coords$label
agreement <- map_dbl(seq_along(lab), function(i) {
  neighbor_labels <- lab[nearest[i, ]]
  neighbor_labels <- neighbor_labels[!is.na(neighbor_labels)]
  if (is.na(lab[i]) || length(neighbor_labels) == 0) NA_real_ else
    mean(neighbor_labels == lab[i])
})
coords$knn_same_label <- round(agreement, 3)
coords$nearest_label <- map_chr(seq_along(lab), function(i) {
  tab <- sort(table(lab[nearest[i, ]]), decreasing = TRUE)
  if (length(tab) == 0) NA_character_ else
    paste0(names(tab)[1], " (", tab[[1]], "/", k_neighbors, ")")
})

# silhouette of the labels in the PCA space (labels with at least two arrays)
labeled <- which(!is.na(lab) & lab %in% names(which(table(lab) >= 2)))
sil <- cluster::silhouette(as.integer(factor(lab[labeled])),
                           as.dist(dist_all[labeled, labeled]))
coords$silhouette <- NA_real_
coords$silhouette[labeled] <- round(sil[, "sil_width"], 3)

write_tsv(coords %>% select(-label),
          file.path(results_dir, "methylation_embedding_coordinates.tsv"))

metrics <- coords %>%
  filter(!is.na(label)) %>%
  group_by(dkfz_v12.8_superfamily = label) %>%
  summarise(arrays = n(),
            median_knn_same_label = round(median(knn_same_label, na.rm = TRUE), 3),
            mean_silhouette = round(mean(silhouette, na.rm = TRUE), 3),
            .groups = "drop") %>%
  arrange(desc(arrays))
write_tsv(metrics, file.path(results_dir, "methylation_embedding_metrics.tsv"))
message(sprintf("%d arrays with a label: median neighbor agreement %.2f, mean silhouette %.2f",
                sum(!is.na(coords$label)), median(coords$knn_same_label, na.rm = TRUE),
                mean(coords$silhouette, na.rm = TRUE)))
