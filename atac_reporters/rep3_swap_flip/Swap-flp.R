# ============================================================
# Rep3 enhancer orientation / swap series
#
# Gen0-normalized Relative RNA/DNA Ratio
#
# Statistics:
#   One-way ANOVA
#   Tukey HSD post-hoc correction
#
# Plotted comparisons:
#   Gen90 vs each altered construct
#   Gen90 vs Gen0
#
# IMPORTANT:
# Construct order is preserved exactly.
# ============================================================


# ------------------------------------------------------------
# Load libraries
# ------------------------------------------------------------

library(dplyr)
library(ggplot2)
library(stats)


# ------------------------------------------------------------
# Load data
# ------------------------------------------------------------

data <- read.csv("Swap_delimited.csv")

data <- data %>%
  filter(
    !is.na(group),
    !is.na(value)
  )


# ------------------------------------------------------------
# Define group order explicitly
#
# DO NOT CHANGE ORDER
# Gen0 is the reference but appears last.
# ------------------------------------------------------------

group_order <- c(
  "Gen90",
  "E2_E1",
  "E1_E2rc",
  "E1rc_E2",
  "E1rc_E2rc",
  "Gen0"
)

data$group <- factor(
  data$group,
  levels = group_order
)


# ------------------------------------------------------------
# Summary statistics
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

anova_model <- aov(
  value ~ group,
  data = data
)

cat("\nONE-WAY ANOVA\n")

print(
  summary(anova_model)
)


# ------------------------------------------------------------
# Tukey HSD post-hoc analysis
# ------------------------------------------------------------

tukey <- TukeyHSD(
  anova_model
)

cat("\nTUKEY HSD\n")

print(tukey)


# Convert Tukey results into dataframe

tukey_df <- as.data.frame(
  tukey$group
)

tukey_df$comparison <- rownames(
  tukey_df
)

print(tukey_df)


# ------------------------------------------------------------
# Normalize to Gen0
# ------------------------------------------------------------

ref_mean <- summary_stats$mean[
  summary_stats$group == "Gen0"
]


# Safety check

if (
  length(ref_mean) != 1 ||
  is.na(ref_mean)
) {
  
  stop(
    "Could not identify a single Gen0 mean."
  )
}


summary_stats_2 <- summary_stats %>%
  mutate(
    ScaledMean = mean / ref_mean,
    ScaledSE   = se / ref_mean
  )


cat("\nNORMALIZED SUMMARY STATISTICS\n")

print(summary_stats_2)


# ------------------------------------------------------------
# Rep3 opacity scheme
#
# Preserve original aesthetic:
#
# Gen90 = strongest
# progressive reduction across altered constructs
# Gen0 = lowest opacity
# ------------------------------------------------------------

alpha_values <- c(
  "Gen90"     = 1.00,
  "E2_E1"     = 0.88,
  "E1_E2rc"   = 0.78,
  "E1rc_E2"   = 0.68,
  "E1rc_E2rc" = 0.58,
  "Gen0"      = 0.48
)


# ------------------------------------------------------------
# Helper function:
# Retrieve Tukey-adjusted P value for a specific pair
# ------------------------------------------------------------

get_tukey_p <- function(group_a, group_b) {
  
  comparison1 <- paste0(
    group_a,
    "-",
    group_b
  )
  
  comparison2 <- paste0(
    group_b,
    "-",
    group_a
  )
  
  
  if (
    comparison1 %in%
    rownames(tukey_df)
  ) {
    
    return(
      tukey_df[
        comparison1,
        "p adj"
      ]
    )
  }
  
  
  if (
    comparison2 %in%
    rownames(tukey_df)
  ) {
    
    return(
      tukey_df[
        comparison2,
        "p adj"
      ]
    )
  }
  
  
  stop(
    paste(
      "Could not find Tukey comparison:",
      group_a,
      "vs",
      group_b
    )
  )
}


# ------------------------------------------------------------
# Comparisons displayed on plot
#
# Gen90 is the biological reference for asking whether
# flipping/swapping order or orientation changes the
# evolved activity.
#
# Keep the nonsignificant E1_E2rc comparison because
# preservation of Gen90-like activity is informative.
# ------------------------------------------------------------

sig_df <- data.frame(
  
  group1 = c(
    "Gen90",
    "Gen90",
    "Gen90",
    "Gen90",
    "Gen90"
  ),
  
  group2 = c(
    "E2_E1",
    "E1_E2rc",
    "E1rc_E2",
    "E1rc_E2rc",
    "Gen0"
  )
)


# ------------------------------------------------------------
# Obtain Tukey-adjusted P values
# ------------------------------------------------------------

sig_df$p_adjusted <- mapply(
  get_tukey_p,
  sig_df$group1,
  sig_df$group2
)


# ------------------------------------------------------------
# Convert P values to significance labels
#
# Match aesthetic used in recent figures:
# maximum = ***
# ------------------------------------------------------------

sig_df$significance <- case_when(
  
  sig_df$p_adjusted < 0.001 ~ "***",
  
  sig_df$p_adjusted < 0.01 ~ "**",
  
  sig_df$p_adjusted < 0.05 ~ "*",
  
  TRUE ~ "ns"
)


cat("\nGEN90-CENTERED TUKEY COMPARISONS\n")

print(sig_df)


# ------------------------------------------------------------
# Convert groups to x-axis positions
# ------------------------------------------------------------

sig_df$x1 <- match(
  sig_df$group1,
  group_order
)

sig_df$x2 <- match(
  sig_df$group2,
  group_order
)


# ------------------------------------------------------------
# Set significance-bracket heights
#
# Gen90 is position 1.
# Comparisons extend progressively farther across plot,
# so brackets are progressively higher.
# ------------------------------------------------------------

highest_bar <- max(
  summary_stats_2$ScaledMean +
    summary_stats_2$ScaledSE,
  na.rm = TRUE
)


sig_df$y.position <- highest_bar + c(
  0.30,
  0.80,
  1.30,
  1.80,
  2.30
)


# Determine y-axis maximum automatically

y_max <- ceiling(
  (
    max(sig_df$y.position) +
      0.35
  ) * 2
) / 2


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
  
  
  # ----------------------------------------------------------
# Bars
# ----------------------------------------------------------

geom_col(
  color = "#7392BE",
  fill = "#7392BE",
  width = 0.4
) +
  
  
  # ----------------------------------------------------------
# SEM
# ----------------------------------------------------------

geom_errorbar(
  
  aes(
    ymin = ScaledMean - ScaledSE,
    ymax = ScaledMean + ScaledSE
  ),
  
  width = 0.2,
  
  linewidth = 0.5,
  
  color = "black",
  
  alpha = 1
) +
  
  
  # ----------------------------------------------------------
# Tukey significance brackets
#
# Horizontal line
# ----------------------------------------------------------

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
  
  
  # ----------------------------------------------------------
# Left tips
# ----------------------------------------------------------

geom_segment(
  
  data = sig_df,
  
  aes(
    x = x1,
    xend = x1,
    y = y.position,
    yend = y.position - 0.12
  ),
  
  inherit.aes = FALSE,
  
  linewidth = 0.7,
  
  color = "black"
) +
  
  
  # ----------------------------------------------------------
# Right tips
# ----------------------------------------------------------

geom_segment(
  
  data = sig_df,
  
  aes(
    x = x2,
    xend = x2,
    y = y.position,
    yend = y.position - 0.12
  ),
  
  inherit.aes = FALSE,
  
  linewidth = 0.7,
  
  color = "black"
) +
  
  
  # ----------------------------------------------------------
# Significance labels
# ----------------------------------------------------------

geom_text(
  
  data = sig_df,
  
  aes(
    x = (x1 + x2) / 2,
    y = y.position + 0.10,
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
# Y axis
# ----------------------------------------------------------

scale_y_continuous(
  
  limits = c(
    0,
    y_max
  ),
  
  breaks = seq(
    0,
    y_max,
    by = 2
  ),
  
  expand = c(
    0,
    0
  )
) +
  
  
  # ----------------------------------------------------------
# Labels
# ----------------------------------------------------------

labs(
  x = NULL,
  y = "Relative RNA/DNA Ratio"
) +
  
  
  # ----------------------------------------------------------
# qPCR-style aesthetic
# ----------------------------------------------------------

theme_classic(
  base_size = 12
) +
  
  theme(
    
    legend.position = "none",
    
    
    # Axes
    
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
    
    
    # Y-axis labels
    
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
# Save SVG
# ------------------------------------------------------------

ggsave(
  
  filename =
    "Swap_orientation_ANOVA.svg",
  
  plot = p,
  
  width = 6,
  
  height = 5.5,
  
  units = "in"
)