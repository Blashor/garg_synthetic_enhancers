# rep3 switch series
# Relative RNA/DNA Ratio
# Gen0-normalized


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

# Remove blank rows if present
data <- data %>%
  filter(!is.na(group))


# ------------------------------------------------------------
# Define group order explicitly
# Match the input file order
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
# Tukey post-hoc test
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
#
# Gen90 highest opacity
# 0_90 and 90_0 equal intermediate opacity
# Gen0 lowest, but still reasonably visible
# ------------------------------------------------------------

alpha_values <- c(
  "Gen90" = 1.00,
  "0_90"  = 0.82,
  "90_0"  = 0.82,
  "Gen0"  = 0.62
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
  
  geom_col(
    color = "#7392BE",
    fill = "#7392BE",
    width = 0.4
  ) +
  
  geom_errorbar(
    aes(
      ymin = ScaledMean - ScaledSE,
      ymax = ScaledMean + ScaledSE
    ),
    width = 0.2,
    linewidth = 0.5,
    alpha = 1
  ) +
  
  scale_alpha_manual(
    values = alpha_values,
    guide = "none"
  ) +
  
  scale_y_continuous(
    limits = c(0, 4.5),
    breaks = seq(0, 4.5, by = 0.5),
    expand = c(0, 0)
  ) +
  
  labs(
    x = NULL,
    y = "Relative RNA/DNA Ratio"
  ) +
  
  theme_classic(
    base_size = 12
  ) +
  
  theme(
    legend.position = "none",
    
    axis.line = element_line(
      linewidth = 0.5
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
# Save figure
# ------------------------------------------------------------

ggsave(
  filename = "rep3_switch.svg",
  plot = p,
  width = 4,
  height = 4,
  units = "in"
)