#########################################################################################################
##  MPRA analysis: log2(RNA/DNA) activity per element, compared across clusters
##
##  ALGORITHM
##  1. Read per-element read counts for 3 DNA and 3 RNA replicates (0 mismatches) and merge with the
##     element metadata (gene, cluster_id).
##  2. Convert counts to counts per million (CPM): CPM = count / (total counts in that library) * 1e6.
##  3. For each replicate, activity = log2(RNA CPM / DNA CPM). No pseudocount is added, so a replicate
##     with zero RNA counts gives log2(0) = -Inf and is treated as missing.
##  4. Filter: a replicate is valid only if its raw DNA count >= DNA_MIN (and its log2 ratio is finite).
##     An element is kept only if at least MIN_REPS of its 3 replicates are valid.
##  5. Per element, average the log2(RNA/DNA) over its valid replicates.
##  6. Stats: one-way ANOVA of the averaged activity across clusters, followed by Dunnett's test comparing
##     cluster_1, cluster_2 and cluster_3 each against random_sequence (control).
##  7. Plot: boxplot of averaged activity per cluster, labelled with Dunnett significance vs random_sequence
##     (*** p<0.001, ** p<0.01, * p<0.05, ns otherwise) and the best element of each annotated gene.
##
##  8. Replicate correlations: scatter of per-replicate log2(RNA/DNA) for Rep1 vs Rep2, Rep1 vs Rep3 and
##     Rep2 vs Rep3 (same filtered data as step 7), with Pearson r and n per panel.
##
##  Requires: tidyverse, multcomp, ggrepel, ggpubr
#########################################################################################################

library(tidyverse)
library(ggrepel)
library(ggpubr)

#########################################################################################################
##                                      SETTINGS
#########################################################################################################

base_dir <- "/vast/palmer/pi/garg/Aashik/fiber_seq_paper_2026/mpra_fire/analyze_sequencing/final_analysis"
setwd(base_dir)
plot_dir <- file.path(base_dir, "plots")

DNA_MIN  <- 20   # minimum raw DNA count for a replicate to be valid
MIN_REPS <- 2    # minimum number of valid replicates for an element to be kept

samples        <- c("DNA1", "DNA2", "DNA3", "RNA1", "RNA2", "RNA3")
cluster_levels <- c("cluster_1", "cluster_2", "cluster_3", "random_sequence")

# Cluster colors (same as plot_mpra_simple.R)
cluster_colors <- c(
  "cluster_1"       = "orange",
  "cluster_2"       = "dodgerblue",
  "cluster_3"       = "forestgreen",
  "random_sequence" = "gray50"
)

#########################################################################################################
##                                      READ DATA
#########################################################################################################

metadata <- read_csv("metadata_salil_deduplicate_v2.csv", show_col_types = FALSE) %>%
  select(element_id, gene, cluster_id)

# Read the count table of one sample and name its count column after the sample (e.g. "DNA1")
read_counts <- function(sample) {
  read_tsv(file.path(paste0(sample, "_alignment"), paste0(sample, "_mm0_counts.tsv")),
           col_names = c("element_id", "length", "count", "mismatch"),
           col_types = "ciid", show_col_types = FALSE) %>%
    filter(str_starts(element_id, "element_")) %>%
    select(element_id, !!sample := count)
}

# Merge the 6 libraries (DNA1 defines the element list), then add the metadata
counts <- samples %>%
  map(read_counts) %>%
  reduce(left_join, by = "element_id") %>%
  left_join(metadata, by = "element_id")

cat("Elements read:", nrow(counts), "\n")

#########################################################################################################
##                                      CPM -> LOG2(RNA/DNA) -> FILTER -> AVERAGE
#########################################################################################################

# CPM = count / library size * 1e6
cpm <- function(x) x / sum(x, na.rm = TRUE) * 1e6

df <- counts %>%
  mutate(across(all_of(samples), cpm, .names = "{.col}_cpm")) %>%
  mutate(
    # log2(RNA CPM / DNA CPM) per replicate; masked (NA) if DNA count < DNA_MIN or ratio not finite
    LOG2_1 = log2(RNA1_cpm / DNA1_cpm),
    LOG2_2 = log2(RNA2_cpm / DNA2_cpm),
    LOG2_3 = log2(RNA3_cpm / DNA3_cpm),
    LOG2_1 = if_else(DNA1 >= DNA_MIN & is.finite(LOG2_1), LOG2_1, NA_real_),
    LOG2_2 = if_else(DNA2 >= DNA_MIN & is.finite(LOG2_2), LOG2_2, NA_real_),
    LOG2_3 = if_else(DNA3 >= DNA_MIN & is.finite(LOG2_3), LOG2_3, NA_real_),
    n_valid_reps = rowSums(!is.na(pick(LOG2_1, LOG2_2, LOG2_3))),
    avg_log2_fc  = rowMeans(pick(LOG2_1, LOG2_2, LOG2_3), na.rm = TRUE)
  )

cat("Elements before filter:", nrow(df), "\n")
df <- df %>% filter(n_valid_reps >= MIN_REPS)
cat("Elements after filter (DNA >=", DNA_MIN, "in >=", MIN_REPS, "replicates):", nrow(df), "\n")

# Final table used for the stats and the plot
plot_data <- df %>%
  filter(!is.na(cluster_id)) %>%
  mutate(cluster_id = factor(cluster_id, levels = cluster_levels))

print(table(plot_data$cluster_id))

#########################################################################################################
##                                      STATISTICS: ANOVA + DUNNETT'S TEST
#########################################################################################################

# random_sequence is the reference level, so Dunnett compares every cluster against it
stats_data <- plot_data %>% mutate(cluster_id = relevel(cluster_id, ref = "random_sequence"))

anova_fit <- aov(avg_log2_fc ~ cluster_id, data = stats_data)

set.seed(1)  # Dunnett p-values are computed numerically; fix the seed so they are reproducible
dunnett <- summary(multcomp::glht(anova_fit, linfct = multcomp::mcp(cluster_id = "Dunnett")))

cat("\n=== ANOVA ===\n");  print(summary(anova_fit))
cat("\n=== Dunnett's test (each cluster vs random_sequence) ===\n");  print(dunnett)

# Save stats
stats_file <- file.path(base_dir, "anova_dunnett_stats_final.txt")
sink(stats_file)
cat("=== Sample sizes ===\n");  print(table(plot_data$cluster_id))
cat("\n=== ANOVA ===\n");  print(summary(anova_fit))
cat("\n=== Dunnett's test (each cluster vs random_sequence) ===\n");  print(dunnett)
sink()

# Significance labels for the plot (one per cluster, in the order of the Dunnett contrasts)
sig_labels <- tibble(
  cluster_id = sub(" - random_sequence", "", names(dunnett$test$coefficients)),
  p_value    = as.numeric(dunnett$test$pvalues),
  label      = cut(p_value, c(0, 0.001, 0.01, 0.05, 1), labels = c("***", "**", "*", "ns"))
)
print(sig_labels)

#########################################################################################################
##                                      PLOT
#########################################################################################################

# Best-scoring element of each annotated gene (highlighted as a point)
gene_points <- plot_data %>%
  filter(!is.na(gene), gene != "") %>%
  group_by(gene) %>%
  slice_max(avg_log2_fc, n = 1, with_ties = FALSE) %>%
  ungroup()

pos_jitter <- position_jitter(seed = 42, width = 0.2, height = 0)

p <- ggplot(plot_data, aes(x = cluster_id, y = avg_log2_fc, fill = cluster_id)) +
  geom_boxplot(width = 0.6, outlier.shape = NA, linewidth = 0.2) +
  geom_point(data = gene_points, position = pos_jitter,
             color = "black", size = 2, alpha = 0.8) +
  geom_text_repel(data = gene_points, aes(label = gene), position = pos_jitter,
                  size = 3, max.overlaps = 30, box.padding = 1.0, point.padding = 0.5,
                  min.segment.length = 0, force = 2) +
  geom_text(data = sig_labels, aes(x = cluster_id, y = 1.9, label = label), inherit.aes = FALSE) +
  scale_fill_manual(values = cluster_colors) +
  scale_y_continuous(breaks = -2:2) +
  coord_cartesian(ylim = c(-2, 2)) +  # zoom only; boxes are still computed from all elements
  labs(x = "Cluster", y = "Log2(RNA/DNA)", fill = "Cluster") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(hjust = 0.5)
  )

plot_file <- file.path(plot_dir, "mpra_mm0_normalized_average_final.pdf")
#ggsave(plot_file, plot = p, width = 4, height = 3, units = "in")
print(p)

#########################################################################################################
##                                      REPLICATE CORRELATIONS
#########################################################################################################

# Same data as the plot above: CPM-normalized log2(RNA/DNA) per replicate (no pseudocount, no
# normalization to random_sequence), after the DNA_MIN / MIN_REPS filter. A replicate masked as NA
# (DNA < DNA_MIN) is left out of the pairs it belongs to, so each panel uses the elements valid in both.
rep_pairs <- list(c(1, 2), c(1, 3), c(2, 3))

rep_cor_data <- map_dfr(rep_pairs, function(pr) {
  tibble(
    pair = paste0("Rep", pr[1], " vs Rep", pr[2]),
    cluster_id = plot_data$cluster_id,
    x    = plot_data[[paste0("LOG2_", pr[1])]],
    y    = plot_data[[paste0("LOG2_", pr[2])]]
  )
}) %>%
  filter(!is.na(x), !is.na(y))

# Pearson r and n per panel
print(rep_cor_data %>% group_by(pair) %>% summarise(r = cor(x, y), n = n(), .groups = "drop"))

p_rep <- ggplot(rep_cor_data, aes(x = x, y = y, color = cluster_id)) +
  geom_point(alpha = 0.4, size = 1) +
  geom_smooth(method = "lm", color = "black", linewidth = 0.5, se = FALSE) +
  stat_cor(method = "pearson", label.x.npc = "left", label.y.npc = "top",
           color = "black", size = 3.5) +
  scale_color_manual(values = cluster_colors) +
  facet_wrap(~ pair, ncol = 3) +
  labs(x = "Log2(RNA/DNA)", y = "Log2(RNA/DNA)", color = "Cluster") +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5),
    aspect.ratio = 1
  )

rep_plot_file <- file.path(plot_dir, "mpra_mm0_replicate_correlations_final.pdf")
ggsave(rep_plot_file, plot = p_rep, width = 12, height = 4, units = "in")
print(p_rep)

#########################################################################################################
##                                      SAVE TABLE
#########################################################################################################

write_csv(df, file.path(base_dir, "mpra_analysis_data_final.csv"))

cat("\nSaved plot: ", plot_file, "\nSaved stats:", stats_file, "\n")
