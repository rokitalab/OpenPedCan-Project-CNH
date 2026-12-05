################################################################################
# 12-plot-methylation-embedding.R
#
# Plots of the methylation space of 00-methylation-embedding.R (UMAP and PCA of the PBTA
# arrays), colored by the DKFZ v12.8 superfamily, and the table of the space with the
# call the module used for each array and its subtype, to look up an array next to the
# others.
#
# Plots (plots/): umap_all_dkfz_superfamily.pdf and pca_all_dkfz_superfamily.pdf (the
# ten largest superfamilies are colored, the others and the arrays below the score
# cutoff are gray; the PCA axes give the variance explained).
# Results (results/): methylation_embedding_annotated.tsv, the coordinates and
# neighbor metrics of step 00 with the call of methylation_calls.tsv and the subtype of
# molecular_subtype.tsv.
#
# Usage: Rscript --vanilla 12-plot-methylation-embedding.R
################################################################################

suppressPackageStartupMessages(library(tidyverse))

root_dir <- rprojroot::find_root(rprojroot::has_dir(".git"))
module_dir <- file.path(root_dir, "analyses", "molecular-subtyping")
results_dir <- file.path(module_dir, "results")
plots_dir <- file.path(module_dir, "plots")
dir.create(plots_dir, showWarnings = FALSE)
source(file.path(root_dir, "figures", "scripts", "figure_theme.R"))

score_cutoff <- 0.8
coords <- read_tsv(file.path(results_dir, "methylation_embedding_coordinates.tsv"),
                   show_col_types = FALSE, guess_max = 100000)
metrics <- read_tsv(file.path(results_dir, "methylation_embedding_metrics.tsv"),
                    show_col_types = FALSE)
variance <- read_tsv(file.path(results_dir, "methylation_pca_variance.tsv"),
                     show_col_types = FALSE)

### The space with the module calls ---------------------------------------------------

calls <- read_tsv(file.path(results_dir, "methylation_calls.tsv"), show_col_types = FALSE,
                  guess_max = 100000) %>%
  transmute(Kids_First_Biospecimen_ID, methyl_confidence, methyl_source, methyl_class,
            methyl_subtype = OPC_molecular_subtype)
subtypes <- read_tsv(file.path(results_dir, "molecular_subtype.tsv"), show_col_types = FALSE,
                     guess_max = 100000) %>%
  distinct(match_id, molecular_subtype, subtype_source)
write_tsv(coords %>%
            left_join(calls, by = "Kids_First_Biospecimen_ID") %>%
            left_join(subtypes, by = "match_id"),
          file.path(results_dir, "methylation_embedding_annotated.tsv"))

### Plots -------------------------------------------------------------------------

# colorblind-friendly colors
palette_ten <- c("#E69F00", "#56B4E9", "#009E73", "#0072B2", "#D55E00", "#CC79A7",
                 "#882255", "#44AA99", "#332288", "#AA4499")
top_labels <- head(metrics$dkfz_v12.8_superfamily, 10)
plot_df <- coords %>%
  mutate(group = case_when(is.na(dkfz_superfamily_score) |
                             dkfz_superfamily_score < score_cutoff ~
                             "no high-confidence DKFZ call",
                           dkfz_superfamily %in% top_labels ~ dkfz_superfamily,
                           TRUE ~ "other superfamily"),
         group = factor(group, levels = c(top_labels, "other superfamily",
                                          "no high-confidence DKFZ call")))
colors <- c(setNames(palette_ten[seq_along(top_labels)], top_labels),
            "other superfamily" = "gray60", "no high-confidence DKFZ call" = "gray85")
embedding_plot <- function(x, y, xlab, ylab) {
  ggplot(plot_df %>% arrange(desc(group)), aes(.data[[x]], .data[[y]], color = group)) +
    geom_point(size = 0.6, alpha = 0.7) +
    scale_color_manual(values = colors) +
    labs(x = xlab, y = ylab, color = "DKFZ v12.8 superfamily") +
    guides(color = guide_legend(override.aes = list(size = 2, alpha = 1))) +
    theme_Publication() +
    theme(legend.text = element_text(size = 7), legend.title = element_text(size = 8))
}
ggsave(file.path(plots_dir, "umap_all_dkfz_superfamily.pdf"),
       embedding_plot("UMAP1", "UMAP2", "UMAP1", "UMAP2"), width = 11, height = 6)
ggsave(file.path(plots_dir, "pca_all_dkfz_superfamily.pdf"),
       embedding_plot("PC1", "PC2",
                      sprintf("PC1 (%.1f%%)", variance$variance_explained_percent[1]),
                      sprintf("PC2 (%.1f%%)", variance$variance_explained_percent[2])),
       width = 11, height = 6)
