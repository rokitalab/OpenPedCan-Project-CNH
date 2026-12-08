# =============================================================================
# Immune cell scores across medulloblastoma molecular subtypes
# J. Perdomo, 2026-12-06
# =============================================================================
# Question: do WNT, SHH, Group3 and Group4 tumors differ in immune/stromal cell
# content?
#
# Input: deconvolution scores (xCell or quanTIseq), one score per sample per
# cell type, estimated from bulk RNA-seq. quanTIseq scores are estimated cell
# fractions; xCell scores are enrichment scores (not fractions).
#
# Steps: 1 setup | 2 read scores | 3 select MB samples + subtypes |
#        4 statistics | 5 prevalence filter | 6 labels/captions |
#        7 boxplots | 8 heatmap | 9 PCA | 10 library type check | 11 save one PDF
# =============================================================================


# ---- 1. Setup ----------------------------------------------------------------

suppressPackageStartupMessages({
  library(optparse)
  library(tidyverse)
  library(ggpubr)
})

# Command-line options
option_list <- list(
  make_option(c("--deconv_method"), type = "character",
              help = "deconvolution method: xcell or quantiseq"),
  make_option(c("--deconv_file"), type = "character",
              help = "deconvolution output file (.rds)"),
  make_option(c("--clin_file"), type = "character",
              help = "histologies file (.tsv)"),
  make_option(c("--output_dir"), type = "character",
              help = "output directory"),
  make_option(c("--color_points_by"), type = "character", default = "RNA_library",
              help = "column used to color boxplot points and shape PCA points: RNA_library or cohort [default %default]")
)

opt <- parse_args(OptionParser(option_list = option_list))
deconv_method <- tolower(opt$deconv_method)
deconv_file <- opt$deconv_file
clin_path <- opt$clin_file
output_dir <- opt$output_dir
color_by <- opt$color_points_by

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

if (!(deconv_method %in% c("xcell", "quantiseq"))) {
  stop("Error: deconv_method must be one of xcell or quantiseq")
}
if (!(color_by %in% c("RNA_library", "cohort"))) {
  stop("Error: color_points_by must be RNA_library or cohort")
}

method_label <- c(xcell = "xCell", quantiseq = "quanTIseq")[[deconv_method]]

# Output files (method name in each so xCell and quanTIseq runs don't overwrite)
prefix <- paste0("mb_subtype_", deconv_method)
# Only three tables are saved; everything else is in the PDF or printed to the console.
report_file   <- file.path(output_dir, paste0(prefix, "_all_plots.pdf"))
stats_file    <- file.path(output_dir, paste0(prefix, "_cell_type_stats.tsv"))      # Kruskal-Wallis + prevalence flags
pairwise_file <- file.path(output_dir, paste0(prefix, "_pairwise_wilcox.tsv"))      # subtype-vs-subtype tests
lib_adj_file  <- file.path(output_dir, paste0(prefix, "_library_adjusted_tests.tsv")) # results adjusted for library type

# Thresholds (also printed in the figure captions)
min_samples_per_subtype <- 2   # subtype needs >= 2 samples to be tested
min_frac_nonzero <- 0.2        # cell type needs a non-zero score in >= 20% of samples
nonzero_cutoff <- 1e-6         # "non-zero" = score > 0.000001 (i.e. effectively > 0)
padj_cutoff <- 0.05            # significance threshold on adjusted p-value

subtype_levels <- c("WNT", "SHH", "Group3", "Group4")
subtype_colors <- c(WNT = "#0072B2", SHH = "#D55E00", Group3 = "#E69F00", Group4 = "#009E73")


# ---- 2. Read deconvolution scores --------------------------------------------

# Long format: one row per sample x cell type
deconv_all_long <- readRDS(deconv_file)

required_cols <- c("Kids_First_Biospecimen_ID", "cell_type", "fraction", "method")
if (!all(required_cols %in% colnames(deconv_all_long))) {
  stop("Deconvolution file must contain columns: ", paste(required_cols, collapse = ", "),
       "\nFound: ", paste(colnames(deconv_all_long), collapse = ", "))
}

# Keep the requested method and the columns we need; call the value "score"
deconv_all_long <- deconv_all_long %>%
  filter(tolower(method) == deconv_method) %>%
  select(Kids_First_Biospecimen_ID, cell_type, score = fraction) %>%
  filter(!is.na(score))

# Remove quanTIseq's "uncharacterized cell" category if present. It is the
# leftover part of each sample not assigned to any immune cell type, not a real
# cell type. Removing it everywhere (tests and all figures) keeps xCell and
# quanTIseq handled the same way. xCell has no such category, so nothing is removed.
uncharacterized_rows <- str_detect(deconv_all_long$cell_type,
                                   regex("uncharacterized", ignore_case = TRUE))
if (any(uncharacterized_rows)) {
  message("Removing uncharacterized category: ",
          paste(unique(deconv_all_long$cell_type[uncharacterized_rows]), collapse = ", "))
  deconv_all_long <- deconv_all_long[!uncharacterized_rows, ]
} else {
  message("No uncharacterized cell category found; nothing removed.")
}

# Sanity check: one score per sample per cell type
dup_check <- deconv_all_long %>%
  count(Kids_First_Biospecimen_ID, cell_type) %>%
  filter(n > 1)
if (nrow(dup_check) > 0) {
  stop("Duplicated scores per sample and cell type; inspect the RDS file.")
}

deconv_ids <- unique(deconv_all_long$Kids_First_Biospecimen_ID)
message("Deconvolution output (", deconv_method, "): ",
        n_distinct(deconv_all_long$cell_type), " cell types, ",
        length(deconv_ids), " samples")


# ---- 3. Select medulloblastoma tumor samples and assign subtypes -------------

clin_df <- read_tsv(clin_path, guess_max = 10000, show_col_types = FALSE)

mb_all <- clin_df %>%
  filter(cancer_group == "Medulloblastoma")
message("MB samples in histologies: ", nrow(mb_all))
message("Molecular subtype labels found in MB samples:")
print(count(mb_all, molecular_subtype))   # check the label patterns below fit

mb_rna <- mb_all %>%
  filter(experimental_strategy == "RNA-Seq", sample_type == "Tumor")
message("MB tumor RNA-Seq samples: ", nrow(mb_rna))

mb_samples <- mb_rna %>%
  filter(Kids_First_Biospecimen_ID %in% deconv_ids) %>%
  # map free-text subtype labels to the four standard names
  mutate(mb_subtype = case_when(
    str_detect(molecular_subtype, regex("WNT", ignore_case = TRUE)) ~ "WNT",
    str_detect(molecular_subtype, regex("SHH", ignore_case = TRUE)) ~ "SHH",
    str_detect(molecular_subtype, regex("Group\\s*3|G3", ignore_case = TRUE)) ~ "Group3",
    str_detect(molecular_subtype, regex("Group\\s*4|G4", ignore_case = TRUE)) ~ "Group4",
    TRUE ~ NA_character_
  )) %>%
  filter(!is.na(mb_subtype)) %>%
  # one sample per patient so no patient is counted twice
  distinct(Kids_First_Participant_ID, .keep_all = TRUE) %>%
  select(Kids_First_Biospecimen_ID, Kids_First_Participant_ID, RNA_library, cohort, mb_subtype)
message("MB samples in deconvolution output with one of the four subtypes: ", nrow(mb_samples))

if (nrow(mb_samples) == 0) {
  message("No medulloblastoma samples with the four subtypes found. Nothing to analyze.")
  quit(save = "no", status = 0)
}

# Samples per subtype
subtype_n <- count(mb_samples, mb_subtype, name = "n_samples") %>%
  mutate(mb_subtype = factor(mb_subtype, levels = subtype_levels)) %>%
  arrange(mb_subtype) %>%
  mutate(mb_subtype = as.character(mb_subtype))
message("Samples per subtype:")
print(subtype_n)

# Confounding check: is a subtype mostly one library type or cohort?
message("RNA library and cohort composition by subtype:")
print(count(mb_samples, mb_subtype, RNA_library, cohort))

# Attach subtype info to each score
deconv_long <- deconv_all_long %>%
  inner_join(mb_samples, by = "Kids_First_Biospecimen_ID") %>%
  mutate(mb_subtype = factor(mb_subtype, levels = subtype_levels))


# ---- 4. Statistics -----------------------------------------------------------

keep_subtypes <- subtype_n %>%
  filter(n_samples >= min_samples_per_subtype) %>%
  pull(mb_subtype)
test_df <- deconv_long %>% filter(mb_subtype %in% keep_subtypes) %>% droplevels()

if (n_distinct(test_df$mb_subtype) < 2) {
  message("Fewer than 2 subtypes with enough samples; skipping statistical tests.")
  stats_df <- tibble(cell_type = character(), p = numeric(), p_adj = numeric())
  pairwise_df <- tibble(cell_type = character(), group1 = character(),
                        group2 = character(), p_adj = numeric())
} else {
  # Is there ANY difference among subtypes? Kruskal-Wallis per cell type
  # (rank-based, no normality assumption). BH correction because ~40 cell
  # types are tested.
  stats_df <- test_df %>%
    group_by(cell_type) %>%
    summarize(p = kruskal.test(score ~ mb_subtype)$p.value, .groups = "drop") %>%
    mutate(p_adj = p.adjust(p, method = "BH")) %>%
    arrange(p_adj)

  # WHICH subtype pairs differ? Pairwise Wilcoxon tests (BH-adjusted within
  # each cell type); these become the brackets on the boxplots.
  pairwise_df <- test_df %>%
    group_by(cell_type) %>%
    group_modify(~ {
      pw <- suppressWarnings(
        pairwise.wilcox.test(.x$score, .x$mb_subtype, p.adjust.method = "BH")
      )
      as.data.frame(pw$p.value) %>%
        rownames_to_column("group1") %>%
        pivot_longer(-group1, names_to = "group2", values_to = "p_adj") %>%
        filter(!is.na(p_adj))
    }) %>%
    ungroup()
}
write_tsv(pairwise_df, pairwise_file)


# ---- 5. Prevalence filter ----------------------------------------------------

# Fraction of samples with a non-zero score per cell type. Cell types that are
# mostly zeros give fragile p-values, so they are flagged "(low)", not hidden.
prevalence <- deconv_long %>%
  group_by(cell_type) %>%
  summarize(frac_nonzero = mean(score > nonzero_cutoff), .groups = "drop")

# "highlighted" = significant AND prevalent (shaded + brackets on the boxplots)
cell_filter_df <- prevalence %>%
  left_join(stats_df, by = "cell_type") %>%
  mutate(passes_prevalence = frac_nonzero >= min_frac_nonzero,
         passes_significance = !is.na(p_adj) & p_adj < padj_cutoff,
         highlighted = passes_prevalence & passes_significance) %>%
  arrange(p_adj, cell_type)   # most significant first
write_tsv(cell_filter_df, stats_file)   # includes p, p_adj and the prevalence flags

cell_order <- cell_filter_df$cell_type
highlight_cells <- cell_filter_df %>% filter(highlighted) %>% pull(cell_type)


# ---- 6. Labels and captions --------------------------------------------------

label_tbl <- cell_filter_df %>%
  mutate(low_flag = if_else(passes_prevalence, "", " (low)"),
         star = case_when(is.na(p_adj) ~ "",
                          p_adj < 0.001 ~ "***",
                          p_adj < 0.01 ~ "**",
                          p_adj < padj_cutoff ~ "*",
                          TRUE ~ ""),
         panel_label = if_else(is.na(p_adj),
                               paste0(cell_type, low_flag),
                               paste0(cell_type, low_flag, "\nBH p = ", signif(p_adj, 2))),
         row_label = trimws(paste0(cell_type, low_flag, " ", star)))

# Axis labels with sample counts, e.g. "WNT\n(n=24)"
n_labels <- setNames(paste0(subtype_n$mb_subtype, "\n(n=", subtype_n$n_samples, ")"),
                     subtype_n$mb_subtype)

subtype_counts_txt <- paste0(subtype_n$mb_subtype, " n=", subtype_n$n_samples, collapse = ", ")

score_note <- if (deconv_method == "xcell") {
  "Scores are xCell enrichment values (arbitrary units), comparable across subtypes within a cell type only."
} else {
  "Scores are quanTIseq cell fractions."
}

caption_base <- paste0(
  "Samples analyzed: ", nrow(mb_samples), " (", subtype_counts_txt, "). ",
  "Statistics: Kruskal-Wallis test per cell type (subtypes with >= ", min_samples_per_subtype,
  " samples), Benjamini-Hochberg adjusted across cell types. ", score_note
)

# Helpers for caption line-wrapping and styling
wrap_caption <- function(x, width = 170) {
  paste(str_wrap(strsplit(x, "\n")[[1]], width = width), collapse = "\n")
}

caption_theme <- function(size = 12) {
  theme(plot.caption = element_text(hjust = 0, size = size, lineheight = 1.1),
        plot.caption.position = "plot")
}


# ---- 7. Figure 1: boxplots (one panel per cell type) -------------------------

plot_df <- deconv_long %>%
  left_join(select(label_tbl, cell_type, panel_label), by = "cell_type") %>%
  mutate(panel_label = factor(panel_label, levels = label_tbl$panel_label),
         point_group = as.character(.data[[color_by]]))

# Panels to shade (significant + prevalent)
panel_bg <- label_tbl %>%
  filter(highlighted) %>%
  transmute(panel_label = factor(panel_label, levels = label_tbl$panel_label))

# Bracket heights: just above the top point, stacked upward
y_pos <- plot_df %>%
  filter(cell_type %in% highlight_cells) %>%
  group_by(cell_type, panel_label) %>%
  summarize(ymax = max(score), yrange = diff(range(score)), .groups = "drop")

# Brackets only for significant subtype pairs in highlighted panels
pw_sig <- pairwise_df %>%
  filter(cell_type %in% highlight_cells, p_adj < padj_cutoff) %>%
  mutate(label = case_when(p_adj < 0.001 ~ "***",
                           p_adj < 0.01 ~ "**",
                           TRUE ~ "*")) %>%
  left_join(y_pos, by = "cell_type") %>%
  group_by(cell_type) %>%
  mutate(step = if_else(yrange > 0, yrange, pmax(abs(ymax), 1e-3)) * 0.1,
         y.position = ymax + step * row_number()) %>%
  ungroup()

caption_box <- paste0(
  caption_base, "\n",
  "Panels are ordered by adjusted p-value. Shaded panels: BH p < ", padj_cutoff,
  " and score > ", nonzero_cutoff, " in at least ", min_frac_nonzero * 100,
  "% of samples; brackets show pairwise Wilcoxon tests, BH-adjusted within each cell type ",
  "(* < 0.05, ** < 0.01, *** < 0.001). (low) = score > ", nonzero_cutoff,
  " in fewer than ", min_frac_nonzero * 100, "% of samples (interpret with caution). ",
  "Boxes show the median and interquartile range, whiskers extend to 1.5x the IQR, and every sample is plotted as a point. ",
  "Point color: ", color_by, "."
)

n_cells <- n_distinct(plot_df$cell_type)
n_cols <- 5
box_height <- max(4, 2.6 * ceiling(n_cells / n_cols) + 3)

p_box <- ggplot(plot_df, aes(x = mb_subtype, y = score)) +
  geom_rect(data = panel_bg,                                   # yellow shading
            aes(xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf),
            fill = "#FFF3B0", alpha = 0.5, inherit.aes = FALSE) +
  geom_boxplot(aes(fill = mb_subtype), outlier.shape = NA, alpha = 0.55) +
  geom_jitter(aes(color = point_group), width = 0.15, size = 0.8, alpha = 0.8) +  # one dot per sample
  facet_wrap(~panel_label, scales = "free_y", ncol = n_cols) +  # own y-axis per cell type
  scale_x_discrete(labels = n_labels) +
  scale_fill_manual(values = subtype_colors) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.25))) +  # room for brackets
  guides(fill = "none") +
  labs(x = "Medulloblastoma subtype",
       y = paste(method_label, "score"),
       color = color_by,
       title = paste0(method_label, ": immune cell scores by medulloblastoma subtype"),
       subtitle = paste0("Which immune and stromal cell types differ between WNT, SHH, Group3 and Group4? ",
                         "One panel per cell type, ordered from most to least significant."),
       caption = wrap_caption(caption_box, width = 125)) +
  theme_bw() +
  theme(axis.text.x = element_text(size = 7),
        legend.position = "bottom",
        plot.title = element_text(size = 18, face = "bold"),
        plot.subtitle = element_text(size = 13),
        plot.title.position = "plot") +
  caption_theme(12)

if (nrow(pw_sig) > 0) {
  p_box <- p_box +
    ggpubr::stat_pvalue_manual(pw_sig, label = "label",
                               xmin = "group1", xmax = "group2",
                               y.position = "y.position",
                               tip.length = 0.01, inherit.aes = FALSE)
}


# ---- 8. Figure 2: heatmap (direction of the differences) ---------------------

# Median score per subtype, then z-scored across the 4 subtypes within each
# cell type: red = higher than the other subtypes, blue = lower. (If all
# medians are equal, z = 0, which shows as a blank white row.)
heat_df <- deconv_long %>%
  group_by(cell_type, mb_subtype) %>%
  summarize(med = median(score), .groups = "drop") %>%
  group_by(cell_type) %>%
  mutate(z = if (isTRUE(sd(med) > 0)) (med - mean(med)) / sd(med) else 0) %>%
  ungroup() %>%
  left_join(select(label_tbl, cell_type, row_label), by = "cell_type") %>%
  mutate(row_label = factor(row_label, levels = rev(label_tbl$row_label)))  # most significant on top

caption_heat <- paste0(
  caption_base, "\n",
  "Fill: median score per subtype, z-scored across subtypes within each cell type, so color shows ",
  "which subtype is relatively highest or lowest, not absolute abundance. Rows are ordered by adjusted ",
  "Kruskal-Wallis p-value (* < 0.05, ** < 0.01, *** < 0.001). (low) = low prevalence: score > ", nonzero_cutoff, " in fewer than ", min_frac_nonzero * 100, "% of samples (see boxplot figure)."
)

heat_height <- max(4, 0.22 * n_cells + 4)

p_heat <- ggplot(heat_df, aes(x = mb_subtype, y = row_label, fill = z)) +
  geom_tile(color = "white") +
  scale_x_discrete(labels = n_labels, position = "top") +
  scale_fill_gradient2(low = "navy", mid = "white", high = "firebrick", midpoint = 0,
                       name = "Median score\n(z-scored across\nsubtypes)") +
  labs(x = NULL, y = NULL,
       title = paste0(method_label, ": immune profile of each subtype"),
       subtitle = str_wrap(paste0("Which subtype is relatively highest or lowest for each cell type? ",
                                  "Red = higher, blue = lower than the other subtypes."), width = 75),
       caption = wrap_caption(caption_heat, width = 80)) +
  theme_minimal() +
  theme(panel.grid = element_blank(),
        plot.title = element_text(size = 15, face = "bold"),
        plot.subtitle = element_text(size = 11),
        plot.title.position = "plot") +
  caption_theme(10)


# ---- 9. Figure 3: PCA (do overall immune profiles separate the subtypes?) ----

# (the uncharacterized category was already removed in step 2)
pca_long <- deconv_long

# Samples x cell types matrix
pca_wide <- pca_long %>%
  select(Kids_First_Biospecimen_ID, cell_type, score) %>%
  pivot_wider(names_from = cell_type, values_from = score)
pca_meta <- mb_samples %>%
  semi_join(pca_wide, by = "Kids_First_Biospecimen_ID")

pca_mat <- pca_wide %>%
  column_to_rownames("Kids_First_Biospecimen_ID") %>%
  as.matrix()
pca_mat <- pca_mat[complete.cases(pca_mat), , drop = FALSE]
pca_mat <- pca_mat[, apply(pca_mat, 2, sd) > 0, drop = FALSE]   # drop constant cell types

p_pca <- NULL
pca_height <- 8.5
if (nrow(pca_mat) >= 3 && ncol(pca_mat) >= 2) {
  # Center and scale so each cell type gets equal weight
  pca <- prcomp(pca_mat, center = TRUE, scale. = TRUE)
  var_expl <- 100 * pca$sdev^2 / sum(pca$sdev^2)   # % variance per component

  pca_df <- as.data.frame(pca$x[, 1:2, drop = FALSE]) %>%
    rownames_to_column("Kids_First_Biospecimen_ID") %>%
    left_join(pca_meta, by = "Kids_First_Biospecimen_ID") %>%
    mutate(mb_subtype = factor(mb_subtype, levels = subtype_levels),
           point_group = as.character(.data[[color_by]]))

  # Rough check: do subtypes differ along PC1 / PC2? (unadjusted p-values)
  pca_test_df <- pca_df %>% filter(mb_subtype %in% keep_subtypes) %>% droplevels()
  pc_test_txt <- if (n_distinct(pca_test_df$mb_subtype) >= 2) {
    p1 <- kruskal.test(PC1 ~ mb_subtype, data = pca_test_df)$p.value
    p2 <- kruskal.test(PC2 ~ mb_subtype, data = pca_test_df)$p.value
    paste0("Kruskal-Wallis across subtypes: PC1 p = ", signif(p1, 2),
           ", PC2 p = ", signif(p2, 2), " (unadjusted).")
  } else {
    "Too few subtypes with enough samples for a PC-level test."
  }

  caption_pca <- paste0(
    caption_base, "\n",
    "PCA on ", ncol(pca_mat), " cell types (centered and scaled per cell type). ",
    "Ellipses: 68% normal ellipse for subtypes with >= 4 samples. Shape: ", color_by, ". ",
    pc_test_txt
  )

  # Ellipses only for subtypes with >= 4 samples
  ellipse_df <- pca_df %>%
    group_by(mb_subtype) %>%
    filter(n() >= 4) %>%
    ungroup()

  p_pca <- ggplot(pca_df, aes(x = PC1, y = PC2, color = mb_subtype)) +
    { if (nrow(ellipse_df) > 0)
        stat_ellipse(data = ellipse_df, level = 0.68, linewidth = 0.5, show.legend = FALSE) } +
    geom_point(aes(shape = point_group), size = 2.5, alpha = 0.85) +
    scale_color_manual(values = subtype_colors,
                       labels = n_labels[levels(pca_df$mb_subtype)] %>% str_replace("\n", " "),
                       name = "Subtype") +
    labs(x = sprintf("PC1 (%.1f%%)", var_expl[1]),
         y = sprintf("PC2 (%.1f%%)", var_expl[2]),
         shape = color_by,
         title = paste0(method_label, ": do immune profiles separate the subtypes?"),
         subtitle = str_wrap(paste0("PCA of all samples on their cell-type scores. ",
                                    "Each point is a tumor; closer points have more similar immune profiles."),
                             width = 75),
         caption = wrap_caption(caption_pca, width = 80)) +
    theme_bw() +
    theme(plot.title = element_text(size = 15, face = "bold"),
          plot.subtitle = element_text(size = 11),
          plot.title.position = "plot") +
    caption_theme(10)

} else {
  message("Too few samples or variable cell types for PCA; skipping PCA figure.")
}


# ---- 10. Library type check (possible confounder) ----------------------------
# Different RNA library types (e.g. poly-A vs stranded vs exome capture) can
# shift expression-based scores for technical reasons. If a library type is
# also unevenly spread across subtypes, it could mimic a subtype effect. Three
# checks:
#   (a) Is library type evenly distributed across subtypes? (test and table)
#   (b) Do library types sit in different places on PC1 / PC2? (test and table)
#   (c) Do the subtype results still hold after adjusting for library type?
#       (plot, page 3; the p-values from (a) and (b) go in its caption)

lib_samples <- mb_samples %>%
  mutate(lib = replace_na(as.character(RNA_library), "unknown"),
         mb_subtype = factor(mb_subtype, levels = subtype_levels))

p_lib_adj <- NULL
lib_adj_h <- 8

if (n_distinct(lib_samples$lib) >= 2) {

  # (a) Library type composition within each subtype
  message("Library type counts by subtype:")
  print(count(lib_samples, mb_subtype, lib))

  # Fisher exact test (simulated p-value because some counts are small)
  set.seed(42)
  lib_tab <- table(droplevels(lib_samples$mb_subtype), lib_samples$lib)
  lib_comp_p <- fisher.test(lib_tab, simulate.p.value = TRUE, B = 1e5)$p.value
  message("Library type vs subtype (Fisher exact, simulated): p = ", signif(lib_comp_p, 2))

  # Text for the caption of the page-3 plot
  lib_context_txt <- paste0(
    "Library type vs subtype (is library type evenly spread across subtypes?): ",
    "Fisher exact test, simulated p-value, p = ", signif(lib_comp_p, 2), "."
  )

  # (b) Do library types differ in position on PC1 / PC2?
  if (!is.null(p_pca)) {
    pc_df <- pca_df %>%
      mutate(lib = replace_na(as.character(RNA_library), "unknown")) %>%
      pivot_longer(c(PC1, PC2), names_to = "PC", values_to = "value")

    pc_tests <- pc_df %>%
      group_by(PC) %>%
      summarize(p = kruskal.test(value ~ factor(lib))$p.value, .groups = "drop") %>%
      mutate(var_explained = unname(c(PC1 = var_expl[1], PC2 = var_expl[2])[PC]))
    message("Library type vs PCA position (Kruskal-Wallis): ",
            paste0(pc_tests$PC, " p = ", signif(pc_tests$p, 2), collapse = ", "))

    lib_context_txt <- paste0(
      lib_context_txt, " Library type vs PCA position (Kruskal-Wallis, unadjusted): ",
      paste0(pc_tests$PC, " p = ", signif(pc_tests$p, 2), collapse = ", "), "."
    )
  }

  # (c) Do the subtype results hold after adjusting for library type?
  # For each cell type, a rank-transformed linear model tests subtype with and
  # without library type as a covariate (same test both times, so the two
  # p-values are directly comparable). Each is BH-adjusted across cell types.
  if (n_distinct(test_df$mb_subtype) >= 2) {
    adj_df <- test_df %>%
      mutate(lib = replace_na(as.character(RNA_library), "unknown")) %>%
      group_by(cell_type) %>%
      mutate(r = rank(score)) %>%
      group_modify(~ {
        p_without <- anova(lm(r ~ mb_subtype, data = .x))["mb_subtype", "Pr(>F)"]
        p_with <- if (n_distinct(.x$lib) >= 2) {
          anova(lm(r ~ lib + mb_subtype, data = .x))["mb_subtype", "Pr(>F)"]
        } else {
          NA_real_
        }
        tibble(p_subtype = p_without, p_subtype_given_lib = p_with)
      }) %>%
      ungroup() %>%
      mutate(p_adj_subtype = p.adjust(p_subtype, method = "BH"),
             p_adj_subtype_given_lib = p.adjust(p_subtype_given_lib, method = "BH"),
             status = case_when(
               is.na(p_adj_subtype_given_lib) ~ "Not testable",
               p_adj_subtype < padj_cutoff & p_adj_subtype_given_lib < padj_cutoff ~
                 "Significant with and without adjustment",
               p_adj_subtype < padj_cutoff ~ "Lost after adjustment",
               p_adj_subtype_given_lib < padj_cutoff ~ "Gained after adjustment",
               TRUE ~ "Not significant"))
    write_tsv(adj_df, lib_adj_file)
    message("Subtype results after adjusting for library type:")
    print(count(adj_df, status))

    status_colors <- c("Significant with and without adjustment" = "#2C7BB6",
                       "Lost after adjustment" = "#D7191C",
                       "Gained after adjustment" = "#FDAE61",
                       "Not significant" = "grey60",
                       "Not testable" = "black")

    caption_lib_adj <- paste0(
      "Each point is a cell type. Both axes come from the same rank-based linear model testing subtype: ",
      "without (x) and with (y) RNA library type as a covariate; BH-adjusted across cell types. ",
      "Points near the dashed diagonal are unaffected by library type. Dotted lines mark BH p = ",
      padj_cutoff, ". Labeled cell types changed significance after adjustment. ",
      lib_context_txt
    )

    p_lib_adj <- ggplot(adj_df,
                        aes(x = -log10(pmax(p_adj_subtype, 1e-300)),
                            y = -log10(pmax(p_adj_subtype_given_lib, 1e-300)),
                            color = status)) +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
      geom_hline(yintercept = -log10(padj_cutoff), linetype = "dotted") +
      geom_vline(xintercept = -log10(padj_cutoff), linetype = "dotted") +
      geom_point(size = 2.2) +
      ggrepel::geom_text_repel(
        data = filter(adj_df, status %in% c("Lost after adjustment", "Gained after adjustment")),
        aes(label = cell_type), size = 3, show.legend = FALSE, max.overlaps = Inf) +
      scale_color_manual(values = status_colors, name = NULL) +
      guides(color = guide_legend(ncol = 1)) +
      labs(x = "-log10 BH p, subtype only",
           y = "-log10 BH p, subtype adjusted for library type",
           title = paste0(method_label, ": do subtype differences hold after adjusting for library type?"),
           subtitle = str_wrap("Cell types staying near the diagonal and above the dotted lines are robust to library type.",
                               width = 75),
           caption = wrap_caption(caption_lib_adj, width = 80)) +
      theme_bw() +
      theme(legend.position = "bottom",
            plot.title = element_text(size = 15, face = "bold"),
            plot.subtitle = element_text(size = 11),
            plot.title.position = "plot") +
      caption_theme(10)
  }

} else {
  message("Only one RNA library type present; skipping library type check.")
}


# ---- 11. Save all figures to one PDF -----------------------------------------
# Page 1: boxplots. Page 2: heatmap (left) + PCA (right). Page 3: library type
# check (one plot). A PDF has one page size, so pages are as tall as the tallest figure.

page_w <- 16
page_h <- max(box_height, heat_height, pca_height, lib_adj_h)
half_w <- grid::unit(8, "in")

pdf(report_file, width = page_w, height = page_h)

print(p_box, vp = grid::viewport(x = 0.5, y = 1, width = grid::unit(16, "in"),
                                 height = grid::unit(box_height, "in"), just = c("center", "top")))

grid::grid.newpage()
print(p_heat, vp = grid::viewport(x = 0, y = 1, width = half_w,
                                  height = grid::unit(heat_height, "in"), just = c("left", "top")))
if (!is.null(p_pca)) {
  print(p_pca, vp = grid::viewport(x = 1, y = 1, width = half_w,
                                   height = grid::unit(pca_height, "in"), just = c("right", "top")))
}

# Page 3: library type adjustment plot
if (!is.null(p_lib_adj)) {
  grid::grid.newpage()
  print(p_lib_adj, vp = grid::viewport(x = 0.5, y = 1, width = half_w,
                                       height = grid::unit(lib_adj_h, "in"), just = c("center", "top")))
}
invisible(dev.off())   # closes and writes the PDF

message("Medulloblastoma subtype immune cell analysis completed. Results saved in: ", output_dir)
