# Sox2 super-enhancer series
# Relative RNA/DNA ratio
# Gen0-normalized
# One-way ANOVA with Tukey HSD post-hoc comparisons


# ------------------------------------------------------------
# Load libraries
# ------------------------------------------------------------

library(dplyr)
library(ggplot2)
library(stats)


# ------------------------------------------------------------
# Load data
# ------------------------------------------------------------

data <- read.csv("Sox2-SE_values.csv")

# Remove blank rows if present
data <- data %>%
  filter(!is.na(group))


# ------------------------------------------------------------
# Define group order
# ------------------------------------------------------------

group_order <- c(
  "Gen0",
  "Gen90",
  "Sox2-SE_maxDHS",
  "Sox2-SE_DHS23-24_full",
  "Sox2-SE_HCOE",
  "Sox2-SE_DHS24-26_core",
  "Sox2-SE_DHS23-24_core"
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

anova_results <- summary(anova_model)

print(anova_results)


# ------------------------------------------------------------
# Tukey HSD post-hoc test
# ------------------------------------------------------------

tukey <- TukeyHSD(anova_model)

print(tukey)


# Convert Tukey results to dataframe

tukey_df <- as.data.frame(tukey$group)

tukey_df$comparison <- rownames(tukey_df)

print(tukey_df)


# ------------------------------------------------------------
# Extract Tukey comparisons against Gen0
#
# We display only comparisons to the Gen0 reference.
# This avoids plotting all 21 pairwise comparisons.
# ------------------------------------------------------------

tukey_gen0 <- tukey_df %>%
  filter(grepl("-Gen0$", comparison)) %>%
  mutate(
    group1 = "Gen0",
    group2 = sub("-Gen0$", "", comparison),
    p_adjusted = .data[["p adj"]],
    
    # Significance stars
    significance = case_when(
      p_adjusted < 0.001 ~ "***",
      p_adjusted < 0.01  ~ "**",
      p_adjusted < 0.05  ~ "*",
      TRUE               ~ "ns"
    )
  ) %>%
  filter(p_adjusted < 0.05)


# Put comparisons in the same left-to-right order as the plot

tukey_gen0 <- tukey_gen0 %>%
  mutate(
    x1 = match(group1, group_order),
    x2 = match(group2, group_order)
  ) %>%
  arrange(x2)


# ------------------------------------------------------------
# Assign vertical positions for significance brackets
#
# Brackets are deliberately staggered to create the
# nested appearance in the example figure.
# ------------------------------------------------------------

tukey_gen0$y.position <- seq(
  from = 6.15,
  by = 0.42,
  length.out = nrow(tukey_gen0)
)

print(tukey_gen0)


# ------------------------------------------------------------
# Scale all groups relative to Gen0
# ------------------------------------------------------------

ref_mean <- summary_stats$mean[
  summary_stats$group == "Gen0"
]

if (length(ref_mean) != 1 || is.na(ref_mean)) {
  stop(
    "Could not identify a single Gen0 mean. Check group names in Sox2-SE_values(1).csv."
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
# Preserved from previous Sox2-SE figure
# ------------------------------------------------------------

alpha_values <- c(
  "Gen0"                   = 0.50,
  "Gen90"                  = 1.00,
  "Sox2-SE_maxDHS"         = 0.85,
  "Sox2-SE_DHS23-24_full"  = 0.78,
  "Sox2-SE_HCOE"           = 0.70,
  "Sox2-SE_DHS24-26_core"  = 0.62,
  "Sox2-SE_DHS23-24_core"  = 0.55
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
# Tukey significance brackets
# ----------------------------------------------------------

# Horizontal bracket lines
geom_segment(
  data = tukey_gen0,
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
  
  # Left vertical tips
  geom_segment(
    data = tukey_gen0,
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
  
  # Right vertical tips
  geom_segment(
    data = tukey_gen0,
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
  
  # Significance asterisks
  geom_text(
    data = tukey_gen0,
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
#
# Expanded to accommodate significance brackets
# ----------------------------------------------------------

scale_y_continuous(
  limits = c(0, 9),
  breaks = seq(0, 9, by = 1),
  expand = c(0, 0)
) +
  
  labs(
    x = NULL,
    y = "Relative RNA/DNA Ratio"
  ) +
  
  # ----------------------------------------------------------
# Figure styling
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
    
    # X-axis construct labels
    axis.text.x = element_text(
      size = 12,
      family = "Arial",
      face = "bold",
      color = "black",
      angle = 45,
      hjust = 1,
      vjust = 1
    ),
    
    # Y-axis numbers
    axis.text.y = element_text(
      size = 12,
      family = "Arial",
      face = "bold",
      color = "black"
    ),
    
    # Y-axis title
    axis.title.y = element_text(
      size = 14,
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
  filename = "Sox2-SE_values_ANOVA.svg",
  plot = p,
  width = 7,
  height = 5,
  units = "in"
)