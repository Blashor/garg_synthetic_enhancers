require(arrow)
require(dplyr)
require(ggplot2)
require(ggpubr)
require(patchwork)
require(showtext)

# Load Arial font
font_add(family = "Arial", regular = "/vast/palmer/pi/garg/Aashik/arial.ttf")
showtext_auto()

base_dir <- "/vast/palmer/pi/garg/Aashik/fiber_seq_paper_2026/cage_analysis_evolved_enhs"
out_dir  <- file.path(base_dir, "plots")

# Enformer predictions (one row per 128 bp bin, one column per track)
shhg0_prediction  <- read_parquet(file.path(base_dir, "saved_predictions/shhg0_frg_centered_enformer.parquet"))
shhg10_prediction <- read_parquet(file.path(base_dir, "saved_predictions/shhg10_frg_centered_enformer.parquet"))
shhg20_prediction <- read_parquet(file.path(base_dir, "saved_predictions/shhg20_frg_centered_enformer.parquet"))
shhg50_prediction <- read_parquet(file.path(base_dir, "saved_predictions/shhg50_frg_centered_enformer.parquet"))

# Mouse tracks start at 5313 -> subtracting makes that first track index 0 (= column name in the parquet)
track_offset <- 5313

# Enhancer pair region boundaries
enhancer_start <- 28469555
enhancer_end   <- enhancer_start + 528

# Promoter region boundaries
promoter_start <- 28467256 - 256
promoter_end   <- 28467256


####################################### PLOT 1: ZOOMED TRACK VIEW (CAGE whole body, embryo E13 only) ##########################################################################

track_to_extract <- 6643 - track_offset   # 6643 CAGE:whole body, embryo E13

extract_track <- function(df, track_number, variant_name) {
  df %>%
    dplyr::select(chrom, start, signal = as.character(track_number)) %>%
    dplyr::mutate(variant = variant_name)
}

combined_predictions <- bind_rows(
  extract_track(shhg0_prediction,  track_to_extract, "shhg0"),
  extract_track(shhg10_prediction, track_to_extract, "shhg10"),
  extract_track(shhg20_prediction, track_to_extract, "shhg20"),
  extract_track(shhg50_prediction, track_to_extract, "shhg50")
)

signal_plot <- ggplot(combined_predictions, aes(x = start, y = signal)) +
  geom_rect(
    aes(xmin = start, xmax = start + 128, ymin = 0, ymax = signal),
    fill = "#e62e41",
    alpha = 0.9
  ) +
  geom_vline(xintercept = enhancer_start, linetype = "dashed", color = "black", linewidth = 0.2) +
  geom_vline(xintercept = enhancer_end,   linetype = "dashed", color = "black", linewidth = 0.2) +
  geom_vline(xintercept = promoter_start, linetype = "dashed", color = "green", linewidth = 0.2) +
  geom_vline(xintercept = promoter_end,   linetype = "dashed", color = "green", linewidth = 0.2) +
  facet_wrap(~ variant, ncol = 1) +
  scale_x_continuous(
    limits = c(28455000, 28471000),
    expand = c(0, 0),
    labels = scales::comma
  ) +
  labs(
    title = "",
    x = paste0(unique(combined_predictions$chrom), ": ",
               prettyNum(min(combined_predictions$start), big.mark = ","), "-",
               prettyNum(max(combined_predictions$start) + 128, big.mark = ",")),
    y = "Signal"
  ) +
  theme_classic() +
  theme(strip.background = element_rect(fill = "white", color = "black"))

print(signal_plot)

for (ext in c("png", "pdf")) {
  ggsave(filename = file.path(out_dir, paste0("shh_final_trackview.", ext)),
         plot = signal_plot, width = 12, height = 15, units = "cm", dpi = 300)
}


####################################### PLOT 2: ENHANCER vs PROMOTER BOX PLOTS ##########################################################################

# ALGORITHM used to average and collate the box plot data
#   1. Inputs: Enformer predictions for 4 generations (0, 10, 20, 50). Each row is one 128 bp bin
#      (`start`, end = start + 128); each column named by track index is one track's prediction.
#   2. Tracks: 6 whole-body embryo CAGE tracks (6643, 6644, 6645, 6647, 6648, 6650).
#      Column name = track number - 5313.
#   3. Regions: enhancer pair (28469555-28470083) and promoter (28466999-28467256).
#   4. For every (region, generation, track):
#        a. keep bins that overlap the region (inclusive):  bin_start <= region_end & bin_end >= region_start
#        b. mean_signal = mean of that track's signal across those bins   -> ONE value per combination
#   5. Generation 20 is dropped (not used in the manuscript). Result: 2 regions x 3 generations x 6 tracks = 36 rows.
#      Each box = 6 points (one per CAGE track); the data frame is saved to CSV below.
#   6. Statistics: paired t-test across the 6 tracks (gen 0 vs 10, gen 0 vs 50), shown as p.signif brackets.
#   7. Both panels share a y-axis: c(0, 1.4 * max promoter mean_signal).

# CAGE tracks used in the box plot (whole body, embryo)
    # 6643 CAGE:whole body, embryo E13
    # 6644 CAGE:whole body, embryo E17.5
    # 6645 CAGE:whole body, embryo E16
    # 6647 CAGE:whole body, embryo E18
    # 6648 CAGE:whole body, embryo E17
    # 6650 CAGE:whole body, embryo E14
    # (6646 and 6649 are neonate samples N06/N10 and are not used)
cage_tracks <- c(6643, 6644, 6645, 6647, 6648, 6650)
predictions <- list("0" = shhg0_prediction, "20" = shhg20_prediction, "50" = shhg50_prediction)

collate_region <- function(region_name, region_start, region_end) {
  bind_rows(lapply(names(predictions), function(gen) {
    bind_rows(lapply(cage_tracks, function(track) {
      predictions[[gen]] %>%
        dplyr::mutate(end = start + 128) %>%
        dplyr::filter(start <= region_end & end >= region_start) %>%
        dplyr::summarise(
          mean_signal = mean(.data[[as.character(track - track_offset)]], na.rm = TRUE),
          n_bins = dplyr::n()
        ) %>%
        dplyr::mutate(region = region_name, generation = gen, track = as.character(track),
                      region_start = region_start, region_end = region_end)
    }))
  }))
}

boxplot_data <- bind_rows(
  collate_region("Enhancer pair", enhancer_start, enhancer_end),
  collate_region("Promoter", promoter_start, promoter_end)
) %>%
  dplyr::mutate(generation = factor(generation, levels = c("0", "20", "50"))) %>%
  dplyr::select(region, generation, track, mean_signal, n_bins, region_start, region_end)
head(boxplot_data, n=20)

write.csv(boxplot_data, file.path(out_dir, "shh_final_boxplot_data_g0_g20_g50.csv"), row.names = FALSE)

common_y_limits <- c(0, max(boxplot_data$mean_signal[boxplot_data$region == "Promoter"], na.rm = TRUE) * 1.4)
comparisons_list <- list(c("0", "20"), c("0", "50"))

make_boxplot <- function(region_name, title) {
  d <- boxplot_data %>% dplyr::filter(region == region_name)
  ggplot(d, aes(x = generation, y = mean_signal)) +
    geom_boxplot(fill = "#e62e41", width = 0.5, outlier.shape = NA) +
    geom_jitter(size = 2, color = "black", width = 0.1, alpha = 0.8, shape = 20) +
    stat_compare_means(comparisons = comparisons_list, method = "t.test", paired = TRUE,
                       label = "p.signif", tip.length = 0.01, size = 3) +
    scale_y_continuous(limits = common_y_limits, expand = expansion(mult = c(0.02, 0.02))) +
    labs(
      title = title,
      subtitle = paste0("Region: chr5:", d$region_start[1], "-", d$region_end[1]),
      x = "Generation",
      y = "Mean Signal (per CAGE track)"
    ) +
    theme_classic() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", family = "Arial"),
      plot.subtitle = element_text(hjust = 0.5, size = 9, family = "Arial"),
      axis.text = element_text(size = 10, family = "Arial"),
      axis.title = element_text(size = 11, face = "bold", family = "Arial"),
      text = element_text(family = "Arial")
    )
}

combined_bar_plot <- make_boxplot("Enhancer pair", "Enhancer Pair CAGE Signal") +
  make_boxplot("Promoter", "Promoter CAGE Signal") +
  plot_layout(ncol = 2)

print(combined_bar_plot)

ggsave(filename = file.path(out_dir, "shh_final_boxplots.pdf"),
       plot = combined_bar_plot, width = 10, height = 15, units = "cm", dpi = 300)
ggsave(filename = file.path(out_dir, "shh_final_boxplots.png"),
       plot = combined_bar_plot, width = 10, height = 15, units = "cm", dpi = 300)
