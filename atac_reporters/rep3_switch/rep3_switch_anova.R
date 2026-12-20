# rep3 switch series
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

data <- read.csv("rep3_switch.csv")

data <- data %>%
  filter(!is.na(group))


# ------------------------------------------------------------
# Define group order
# Match the input file
# ------------------------------------------------------------

group_order <- c(
  "Gen90",
  "0_90",
  "90_0",
  "Gen0"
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
    "Could not identify a single Gen0 mean. Check group names in rep3_switch.csv."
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
# ------------------------------------------------------------

alpha_values <- c(
  "Gen90" = 1.00,
  "0_90"  = 0.82,
  "90_0"  = 0.82,
  "Gen0"  = 0.62
)


# ------------------------------------------------------------
# Significance brackets
#
# Tukey HSD shows:
# Gen90 vs 0_90  = significant
# Gen90 vs 90_0  = significant
# Gen90 vs Gen0  = significant
# 0_90 vs Gen0   = significant
# 90_0 vs Gen0   = significant
#
# 0_90 vs 90_0 is NOT significant and is not plotted.
# ------------------------------------------------------------

sig_df <- data.frame(
  x1 = c(1, 1, 1, 2, 3),
  x2 = c(2, 3, 4, 4, 4),
  
  y.position = c(
    4.15,
    4.45,
    5.35,
    5.05,
    4.75
  ),
  
  significance = c(
    "***",
    "***",
    "***",
    "***",
    "***"
  )
)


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
    color = "#7392BE",
    fill = "#7392BE",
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
# Significance brackets
# ----------------------------------------------------------

# Horizontal lines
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
  
  # Left bracket tips
  geom_segment(
    data = sig_df,
    aes(
      x = x1,
      xend = x1,
      y = y.position,
      yend = y.position - 0.10
    ),
    inherit.aes = FALSE,
    linewidth = 0.7,
    color = "black"
  ) +
  
  # Right bracket tips
  geom_segment(
    data = sig_df,
    aes(
      x = x2,
      xend = x2,
      y = y.position,
      yend = y.position - 0.10
    ),
    inherit.aes = FALSE,
    linewidth = 0.7,
    color = "black"
  ) +
  
  # Significance stars
  geom_text(
    data = sig_df,
    aes(
      x = (x1 + x2) / 2,
      y = y.position + 0.08,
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
# Expanded to accommodate significance brackets
# ----------------------------------------------------------

scale_y_continuous(
  limits = c(0, 5.8),
  breaks = seq(0, 5, by = 1),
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
    
    axis.text.x = element_text(
      size = 12,
      family = "Arial",
      face = "bold",
      color = "black",
      angle = 45,
      hjust = 1,
      vjust = 1
    ),
    
    axis.text.y = element_text(
      size = 12,
      family = "Arial",
      face = "bold",
      color = "black"
    ),
    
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
# Save as SVG
# ------------------------------------------------------------

ggsave(
  filename = "rep3_switch_ANOVA.svg",
  plot = p,
  width = 4.5,
  height = 5,
  units = "in"
)