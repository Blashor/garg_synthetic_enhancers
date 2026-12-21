# Replicate 3 generation 0, replicate 3 generation 90, and SOX2-SE constructs
# Modified by ChatGPT5.6 from SG/JW template, reviewed in detail by SG 11/10/26
# Relative RNA/DNA Ratio
# Generation 0-normalized
# One-way ANOVA with Tukey HSD post-hoc testing

library(dplyr) #(v1.2.0)
library(ggplot2) #(v4.0.2)
library(ggpubr) #(v0.6.3)
library(stats) #(v4.5.2)
library(RColorBrewer) #(v1.1-3)
library(tidyr) #(v1.3.2)

#Load in data from CSV file containing group names and ddCt values
data <- read.csv("sox2_qpcr.csv") #These values are saved in the ddCt supplemental table; save as group, value to reproduce this file

#Specify order of group names
data$group <- factor(data$group, levels = c("G0", "G90", "maxDHS", "DHS2324Full", "HCOE", "DHS2426Core", "DHS2324Core"))

#Calculate and display summary statistics for each group
summary_stats <- data %>%
  group_by(group) %>%
  summarise(
    mean = mean(value, na.rm = TRUE),
    sd   = sd(value, na.rm = TRUE),
    n    = n(),
    se   = sd / sqrt(n)
  )
print(summary_stats)

#Perform one-way ANOVA with Tukey post-hoc (if ANOVA is significant)
anova_model <- aov(value ~ group, data = data)
summary(anova_model)

tukey <- TukeyHSD(anova_model)
print(tukey)

#Convert TukeyHSD results to a data frame
tukey_df <- as.data.frame(tukey$group)

#Generate a comparison column containing the row names of the data frame
tukey_df$comparison <- rownames(tukey_df)

#Split comparison into group1 and group2
groups <- do.call(rbind, strsplit(tukey_df$comparison, "-"))
tukey_df$group1 <- groups[,1]
tukey_df$group2 <- groups[,2]

#Rename p adj column in data frame to p.adj
names(tukey_df)[names(tukey_df) == "p adj"] <- "p.adj"

#Convert adjusted p-values into significance stars
tukey_df$p.adj <- symnum(tukey_df$p.adj, 
                         cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 1), 
                         symbols = c("****","***","**","*","ns"))

#Scale mean values relative to control (i.e. generation 0)
ref_mean <- summary_stats$mean[summary_stats$group == "G0"]

#Calculate and display summary statistics for each group
summary_stats_2 <- summary_stats %>%
  mutate(
    ScaledMean = mean / ref_mean,
    ScaledSE = se / ref_mean
  )

#Select comparisons and their significance statistics to be displayed on plot
my_comparisons <- c("maxDHS-G90", "DHS2324Full-G90", "HCOE-G90", "DHS2426Core-G90", "DHS2324Core-G90")

tukey_df_subset <- tukey_df %>%
  filter(comparison %in% my_comparisons)

tukey_df_subset$y.position <- c(6, 6.4, 6.8, 7.2, 7.6) #Define the height of significance stars on plot

#Plot the scaled mean from summary_stats_2 for all groups and significance statistics for selected group comparisons
ggplot(summary_stats_2, aes(x = group, y = ScaledMean)) +
  geom_bar(stat = "identity", color = "#7493be", fill = "#7493be", width = 0.4) +
  geom_errorbar(aes(ymin = ScaledMean - ScaledSE, ymax = ScaledMean + ScaledSE),
                width = 0.2, linewidth = 0.4) +
  stat_compare_means(
    method = "anova",
    label.y = NA
  ) +
  stat_pvalue_manual(
    tukey_df_subset,
    label = "p.adj",       
    tip.length = 0.01,     
    bracket.size = 0.4
  ) +
  labs(
    y = "Relative RNA/DNA Ratio" 
  ) +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "none",
    axis.line = element_line(linewidth = 0.5),
    axis.text = element_text(color = "black"),
    #axis.title = element_text(face = "bold")
  ) +
  theme(
    axis.title.x = element_text(size = 8, family = "Arial", margin = margin(t = 10)),  #axis titles
    axis.title.y = element_text(size = 8, family = "Arial", margin = margin(r = 10)),
    axis.text  = element_text(size = 8, family = "Arial", color = "black", margin = margin(t = 0)), #tick labels
    legend.text = element_text(size = 8, family = "Arial"),
    legend.title = element_text(size = 8, family = "Arial"),
    plot.title = element_text(size = 10, hjust = 0.5, margin = margin(b = 0))
  ) +
  scale_y_continuous(
    limits = c(0, 8),           #Specify the range of y-axis
    breaks = seq(0, 8, by = 1),  #Specify tick marks of y-axis
    expand = c(0, 0)
  )