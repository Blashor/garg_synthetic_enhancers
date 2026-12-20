# Sox2 super-enhancer series
# Relative RNA/DNA ratio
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

data <- read.csv("Sox2-SE_values.csv")

# Remove blank rows if present
data <- data %>%
  filter(!is.na(group))


# Define group order explicitly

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
    "Could not identify a single Gen0 mean. Check group names in Sox2-SE_values.csv."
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
# Gen90 is the highlighted construct at full opacity.
# Other constructs are progressively lighter.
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
    limits = c(0, 7),
    breaks = seq(0, 7, by = 1),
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
      size = 10,
      family = "Arial",
      face = "bold",
      color = "black",
      angle = 45,
      hjust = 1,
      vjust = 1
    ),
    
    axis.text.y = element_text(
      size = 10,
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
  filename = "Sox2-SE_values2.svg",
  plot = p,
  width = 6,
  height = 4,
  units = "in"
)