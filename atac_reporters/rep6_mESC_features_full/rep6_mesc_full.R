# Replicate 6 - full feature perturbation series
# Relative RNA/DNA Ratio
# Gen0-normalized
# One-way ANOVA with Tukey HSD post-hoc testing


# ------------------------------------------------------------
# Load libraries
# ------------------------------------------------------------

library(dplyr)
library(ggplot2)
library(stats)


# ------------------------------------------------------------
# Load data
# ------------------------------------------------------------

data <- read.csv("rep6_features_full.csv")

data <- data %>%
  filter(!is.na(group))


# ------------------------------------------------------------
# Define group order
# Preserve exact order from input CSV
# ------------------------------------------------------------

group_order <- c(
  "Gen0",
  "Gen90",
  "O1-D",
  "O2-D",
  "O3-D",
  "Z-D",
  "4M-D",
  "GC-R",
  "M-I"
)

data$group <- factor(
  data$group,
  levels = group_order
)


# ------------------------------------------------------------
# Summary / descriptive statistics
# ------------------------------------------------------------

summary_stats <- data %>%
  group_by(group) %>%
  summarise(
    mean = mean(value, na.rm = TRUE),
    sd   = sd(value, na.rm = TRUE),
    n    = sum(!is.na(value)),
    se   = sd / sqrt(n),
    .groups = "drop"
  )

print(summary_stats)


# ------------------------------------------------------------
# One-way ANOVA
# ------------------------------------------------------------

anova_model <- aov(value ~ group, data = data)

print(summary(anova_model))


# ------------------------------------------------------------
# Tukey HSD post-hoc test
# ------------------------------------------------------------

tukey <- TukeyHSD(anova_model)

print(tukey)

tukey_df <- as.data.frame(tukey$group)
tukey_df$comparison <- rownames(tukey_df)

print(tukey_df)


# ------------------------------------------------------------
# Scale all groups relative to Gen0
# ------------------------------------------------------------

ref_mean <- summary_stats$mean[
  summary_stats$group == "Gen0"
]

if (length(ref_mean) != 1 || is.na(ref_mean)) {
  stop(
    "Could not identify a single Gen0 mean. Check group names in rep6_features_full.csv."
  )
}

summary_stats_2 <- summary_stats %>%
  mutate(
    ScaledMean = mean / ref_mean,
    ScaledSE   = se / ref_mean
  )

print(summary_stats_2)


# ------------------------------------------------------------
# Transparency
#
# Rep6 red/maroon color scheme.
# Everything is full opacity except Gen0.
# ------------------------------------------------------------

alpha_values <- c(
  "Gen0"  = 0.62,
  "Gen90" = 1.00,
  "O1-D"  = 1.00,
  "O2-D"  = 1.00,
  "O3-D"  = 1.00,
  "Z-D"   = 1.00,
  "4M-D"  = 1.00,
  "GC-R"  = 1.00,
  "M-I"   = 1.00
)


# ------------------------------------------------------------
# Helper function for extracting Tukey-adjusted p-values
#
# This is safer than splitting comparison names because several
# group names themselves contain hyphens.
# ------------------------------------------------------------

get_tukey_p <- function(group_a, group_b) {
  
  comparison1 <- paste0(group_a, "-", group_b)
  comparison2 <- paste0(group_b, "-", group_a)
  
  if (comparison1 %in% rownames(tukey_df)) {
    return(tukey_df[comparison1, "p adj"])
  }
  
  if (comparison2 %in% rownames(tukey_df)) {
    return(tukey_df[comparison2, "p adj"])
  }
  
  stop(
    paste(
      "Could not find Tukey comparison for",
      group_a, "and", group_b
    )
  )
}


# ------------------------------------------------------------
# Comparisons displayed on the figure
#
# Gen90 versus every other construct
# ------------------------------------------------------------

sig_df <- data.frame(
  
  group1 = c(
    "Gen0",
    "Gen90",
    "Gen90",
    "Gen90",
    "Gen90",
    "Gen90",
    "Gen90",
    "Gen90"
  ),
  
  group2 = c(
    "Gen90",
    "O1-D",
    "O2-D",
    "O3-D",
    "Z-D",
    "4M-D",
    "GC-R",
    "M-I"
  )
)


# Retrieve Tukey-adjusted p-values

sig_df$p_adjusted <- mapply(
  get_tukey_p,
  sig_df$group1,
  sig_df$group2
)


# ------------------------------------------------------------
# Convert adjusted p-values to significance stars
#
# *   p < 0.05
# **  p < 0.01
# *** p < 0.001
# ------------------------------------------------------------

sig_df$significance <- case_when(
  sig_df$p_adjusted < 0.001 ~ "***",
  sig_df$p_adjusted < 0.01  ~ "**",
  sig_df$p_adjusted < 0.05  ~ "*",
  TRUE                      ~ "ns"
)


# Convert group names to x-axis positions

sig_df$x1 <- match(
  sig_df$group1,
  group_order
)

sig_df$x2 <- match(
  sig_df$group2,
  group_order
)


# ------------------------------------------------------------
# Set significance bracket heights
#
# Comparisons extending farther across the plot are placed
# progressively higher.
# ------------------------------------------------------------

highest_bar <- max(
  summary_stats_2$ScaledMean +
    summary_stats_2$ScaledSE,
  na.rm = TRUE
)

sig_df$y.position <- highest_bar + c(
  0.25,
  0.50,
  0.75,
  1.00,
  1.25,
  1.50,
  1.75,
  2.00
)


# Determine y-axis maximum automatically

y_max <- ceiling(
  (max(sig_df$y.position) + 0.35) * 2
) / 2

print(sig_df)


# ------------------------------------------------------------
# Plot
# ------------------------------------------------------------

p <- ggplot(
  summary_stats_2,
  aes(
    x = group,
    y = ScaledMean,
    alpha = group
  )
) +
  
  # Bars
  geom_col(
    color = "#C03C30",
    fill = "#C03C30",
    width = 0.4
  ) +
  
  # Standard error bars
  geom_errorbar(
    aes(
      ymin = ScaledMean - ScaledSE,
      ymax = ScaledMean + ScaledSE
    ),
    width = 0.2,
    linewidth = 0.5,
    alpha = 1
  ) +
  
  # ----------------------------------------------------------
# Tukey significance brackets
# ----------------------------------------------------------

# Horizontal bracket lines
geom_segment(
  data = sig_df,
  aes(
    x = x1,
    xend = x2,
    y = y.position,
    yend = y.position
  ),
  inherit.aes = FALSE,
  linewidth = 0.7,
  color = "black"
) +
  
  # Left vertical bracket tips
  geom_segment(
    data = sig_df,
    aes(
      x = x1,
      xend = x1,
      y = y.position,
      yend = y.position - 0.08
    ),
    inherit.aes = FALSE,
    linewidth = 0.7,
    color = "black"
  ) +
  
  # Right vertical bracket tips
  geom_segment(
    data = sig_df,
    aes(
      x = x2,
      xend = x2,
      y = y.position,
      yend = y.position - 0.08
    ),
    inherit.aes = FALSE,
    linewidth = 0.7,
    color = "black"
  ) +
  
  # Significance asterisks
  geom_text(
    data = sig_df,
    aes(
      x = (x1 + x2) / 2,
      y = y.position + 0.07,
      label = significance
    ),
    inherit.aes = FALSE,
    family = "Arial",
    fontface = "bold",
    size = 5.5,
    color = "black",
    vjust = 0
  ) +
  
  # ----------------------------------------------------------
# Transparency
# ----------------------------------------------------------

scale_alpha_manual(
  values = alpha_values,
  guide = "none"
) +
  
  # ----------------------------------------------------------
# Y-axis
# ----------------------------------------------------------

scale_y_continuous(
  limits = c(0, y_max),
  breaks = seq(0, y_max, by = 0.5),
  expand = c(0, 0)
) +
  
  labs(
    x = NULL,
    y = "Relative RNA/DNA Ratio"
  ) +
  
  # ----------------------------------------------------------
# Styling
# ----------------------------------------------------------

theme_classic(
  base_size = 12
) +
  
  theme(
    
    legend.position = "none",
    
    axis.line = element_line(
      linewidth = 0.6,
      color = "black"
    ),
    
    axis.ticks = element_line(
      linewidth = 0.6,
      color = "black"
    ),
    
    # X-axis labels
    axis.text.x = element_text(
      size = 12,
      family = "Arial",
      face = "bold",
      color = "black",
      angle = 45,
      hjust = 1,
      vjust = 1
    ),
    
    # Y-axis tick labels
    axis.text.y = element_text(
      size = 12,
      family = "Arial",
      face = "bold",
      color = "black"
    ),
    
    # Y-axis title
    axis.title.y = element_text(
      size = 12,
      family = "Arial",
      face = "bold",
      color = "black",
      margin = margin(r = 10)
    )
  )


# ------------------------------------------------------------
# Display plot
# ------------------------------------------------------------

print(p)


# ------------------------------------------------------------
# Save figure as SVG
# ------------------------------------------------------------

ggsave(
  filename = "rep6_features_full_ANOVA.svg",
  plot = p,
  width = 7,
  height = 5.5,
  units = "in"
)