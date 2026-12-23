library(ggplot2)
library(readr)
library(tidyr)
library(dplyr)

input_csv <- "suppdel_heatmap_values.csv"
df <- read_csv(input_csv, show_col_types = FALSE)
long_df <- df %>%
  pivot_longer(cols = -Sample, names_to = "Region", values_to = "Value")

sample_order <- c("Gen0", "Gen90", "GC_match", "CpG_dinuc")
region_order <- c("Both Enhancers", "Enhancer 1", "Enhancer 2")
long_df$Sample <- factor(long_df$Sample, levels = sample_order)
long_df$Region <- factor(long_df$Region, levels = region_order)

plot_heatmap <- function(show_numbers = TRUE, out_file = "suppdel.svg") {
  p <- ggplot(long_df, aes(x = Region, y = Sample, fill = Value)) +
    geom_tile(color = "white", linewidth = 0.6) +
    scale_fill_gradient2(low = "#3B4CC0", mid = "white", high = "#B40426", midpoint = 0, limits = c(-3, 3)) +
    labs(fill = "Mean log2(sample / Gen0)", x = NULL, y = NULL) +
    theme_classic(base_size = 12) +
    theme(
      axis.text.x = element_text(angle = 0, hjust = 0.5, face = "bold", color = "black"),
      axis.text.y = element_text(face = "bold", color = "black"),
      axis.line = element_blank(),
      axis.ticks = element_blank(),
      panel.border = element_blank()
    )
  if (show_numbers) {
    p <- p + geom_text(aes(label = sprintf("%.2f", Value)), size = 3.5)
  }
  ggsave(out_file, plot = p, width = 4.8, height = length(sample_order) * 0.5 + 2, units = "in", bg = "white")
}

plot_heatmap(TRUE, "suppdel_R.svg")
plot_heatmap(FALSE, "suppdel_no_numbers_R.svg")
