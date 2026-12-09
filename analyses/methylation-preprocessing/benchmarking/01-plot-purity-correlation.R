# OPenPedCan 2022
# J Daggett, updated 2026
#
# Benchmark the in-house RFpurify estimates from 01-preprocess-illumina-arrays.R
# against the tumor_fraction_RFpurify_* values already carried in histologies,
# for the samples that have both. Writes the agreement statistics table and a
# correlation plot.
suppressPackageStartupMessages({
  library(optparse)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
})

# Shared publication theme, as the subtyping modules source it.
root_dir <- rprojroot::find_root(rprojroot::has_dir(".git"))
source(file.path(root_dir, "figures", "manuscript_OPC", "utils", "theme_for_plot.R"))

option_list <- list(
  make_option("--input_file", type = "character",
              default = "purity-benchmark-per-sample.tsv",
              help = "Per-sample benchmark table [default %default]"),
  make_option("--stats_file", type = "character",
              default = "purity-agreement-stats.tsv",
              help = "Agreement statistics output [default %default]"),
  make_option("--plot_file", type = "character",
              default = "plots/purity-correlation.pdf",
              help = "Correlation plot output [default %default]")
)
opt <- parse_args(OptionParser(option_list = option_list))

# Lin's concordance correlation coefficient. Pearson alone cannot see a
# systematic offset: two methods that differ by a constant still correlate at 1.
ccc <- function(x, y) {
  n <- length(x)
  vx <- var(x) * (n - 1) / n
  vy <- var(y) * (n - 1) / n
  2 * (cov(x, y) * (n - 1) / n) / (vx + vy + (mean(x) - mean(y))^2)
}

benchmark_df <- read_tsv(opt$input_file, show_col_types = FALSE)

# One row per sample per metric, so both metrics plot and summarise together.
paired_df <- bind_rows(
  benchmark_df %>%
    transmute(Kids_First_Biospecimen_ID, metric = "ABSOLUTE",
              previous = tumor_fraction_RFpurify_ABSOLUTE,
              in_house = purity_absolute_30sample),
  benchmark_df %>%
    transmute(Kids_First_Biospecimen_ID, metric = "ESTIMATE",
              previous = tumor_fraction_RFpurify_ESTIMATE,
              in_house = purity_estimate_30sample)
) %>%
  filter(!is.na(previous), !is.na(in_house)) %>%
  mutate(difference = in_house - previous)

# Bland-Altman style agreement: the bias is the systematic part and the limits
# of agreement are the range a single new sample should fall in. Reported with
# the concordance coefficient rather than a p-value, because the question is
# how far apart the two workflows are, not whether they differ at all.
stats_df <- paired_df %>%
  group_by(metric) %>%
  summarise(
    n = n(),
    mean_in_house = mean(in_house), sd_in_house = sd(in_house),
    mean_previous = mean(previous), sd_previous = sd(previous),
    bias = mean(difference), sd_diff = sd(difference),
    se_diff = sd(difference) / sqrt(n()),
    loa_lower = bias - 1.96 * sd_diff, loa_upper = bias + 1.96 * sd_diff,
    mae = mean(abs(difference)), rmse = sqrt(mean(difference^2)),
    max_abs_diff = max(abs(difference)),
    mean_abs_pct_diff = mean(abs(difference) / previous * 100),
    max_abs_pct_diff = max(abs(difference) / previous * 100),
    pearson_r = cor(in_house, previous),
    ccc = ccc(in_house, previous),
    .groups = "drop"
  )

write_tsv(stats_df %>% mutate(across(where(is.numeric), ~ signif(.x, 5))),
          opt$stats_file)

# Nature Publishing Group hues, which stay distinguishable under deuteranopia
# and protanopia. The facet already names the metric, so colour is a redundant
# encoding rather than the only one.
metric_colors <- c(ABSOLUTE = "#E64B35", ESTIMATE = "#00A087")

# Square each panel on its own shared range, so distance from the dashed
# identity line reads the same vertically and horizontally.
panel_limits <- paired_df %>%
  group_by(metric) %>%
  summarise(lo = min(c(previous, in_house)), hi = max(c(previous, in_house)),
            .groups = "drop") %>%
  mutate(pad = (hi - lo) * 0.08, lo = lo - pad, hi = hi + pad)

limits_df <- panel_limits %>%
  pivot_longer(c(lo, hi), values_to = "previous") %>%
  mutate(in_house = previous)

annotation_df <- stats_df %>%
  left_join(panel_limits, by = "metric") %>%
  mutate(label = sprintf("CCC = %.3f\nbias = %+.3f\nmax diff = %.3f\nn = %d",
                         ccc, bias, max_abs_diff, n),
         previous = lo, in_house = hi)

purity_plot <- ggplot(paired_df, aes(previous, in_house)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              colour = "grey55", linewidth = 0.4) +
  geom_point(aes(fill = metric), shape = 21, colour = "white",
             size = 2.6, stroke = 0.6, alpha = 0.95) +
  geom_blank(data = limits_df) +
  geom_text(data = annotation_df, aes(label = label),
            hjust = 0, vjust = 1, size = 3, lineheight = 1.15,
            colour = "grey25") +
  facet_wrap(vars(metric), scales = "free") +
  scale_fill_manual(values = metric_colors, guide = "none") +
  labs(
    title = "RFpurify estimates reproduce the previous values",
    subtitle = paste("PBTA EPICv1 tumors; dashed line is exact agreement.",
                     "Points below it are lower in the in-house run."),
    x = "Previous value (histologies tumor_fraction_RFpurify_*)",
    y = "Updated estimate"
  ) +
  theme_Publication(base_size = 11) +
  theme(
    # Each panel is given matching x and y limits above, so a square panel puts
    # the identity line at 45 degrees. coord_equal() cannot do this job here,
    # because it refuses to combine with the per-metric free scales.
    aspect.ratio = 1,
    plot.title = element_text(hjust = 0),
    plot.subtitle = element_text(colour = "grey35", size = rel(0.75), hjust = 0),
    plot.title.position = "plot"
  )


dir.create(dirname(opt$plot_file), showWarnings = FALSE, recursive = TRUE)
ggsave(opt$plot_file, purity_plot, width = 8, height = 4.2, dpi = 300, bg = "white")

message("Wrote ", opt$stats_file, " and ", opt$plot_file)
print(stats_df %>% select(metric, n, bias, loa_lower, loa_upper,
                          max_abs_diff, max_abs_pct_diff, ccc))
