##########################################################################################
# fig_cicero_analysis_plot.R
#
# Cicero co-accessibility vs. Fiber-seq co-accessible pairs:
# distance and region-size distributions across four Cicero parameter sets.
#
# Reproduces the four normalized density figures (one per Cicero parameter set; each figure
# has a "distance between paired regions" panel and a "region size" panel).
#
# The script has two INDEPENDENT sections:
#
#   Section 1: ANALYSIS  scATAC peak matrix -> Cicero connections for each parameter set.
#                        Writes one static file per set:  <out_dir>/connections/*.rds
#   Section 2: PLOTTING  reads ONLY the static files (the Cicero .rds files above and the
#                        Fiber-seq supplemental table), so it runs without monocle/cicero
#                        and without Section 1 having run in the same R session.
#
# Usage:
#   Rscript fig_cicero_analysis_plot.R              # both sections, start to finish
#   Rscript fig_cicero_analysis_plot.R analysis     # Section 1 only
#   Rscript fig_cicero_analysis_plot.R plots        # Section 2 only (needs Section 1 outputs)
#
# Normalization: each dataset's density is estimated separately (geom_density on log10(x))
#   and integrates to 1 over log10(x). This puts Cicero (millions of pairs) and Fiber-seq
#   (thousands of pairs) on the same area scale. y = density per log10 unit.
#   Bandwidth is chosen per dataset (depends on n), so Cicero is smoothed less than Fiber-seq.
#
# Dependencies:
#   Section 1: dplyr, tidyr, Matrix, VGAM, monocle (v2), cicero (monocle3-free release)
#   Section 2: dplyr, ggplot2, gridExtra, scales, readxl
##########################################################################################

##########################################################################################
#                   Settings
##########################################################################################

args   <- commandArgs(trailingOnly = TRUE)
stage  <- if (length(args) >= 1) args[1] else "all"
stopifnot(stage %in% c("all", "analysis", "plots"))
run_analysis <- stage %in% c("all", "analysis")
run_plots    <- stage %in% c("all", "plots")

# ---- input data (static, read-only) ----
# scATAC peak-by-cell matrix exported for monocle
scatac_dir <- "/vast/palmer/pi/garg/Aashik/fiber_seq_paper_2026/data_sofiahu_scATAC/Exp3d_scATAC/monocle_analysis/esc_ATAC_ALL/"
scatac_prefix <- "esc_ATAC_ALL"   # -> <prefix>_pkmatrix.mtx, _barcodes.tsv, _peaks.tsv
# mm10 chromosome sizes (genomic_coords for cicero)
chrom_sizes <- "/vast/palmer/pi/garg/Aashik/genomic_references/reference_genome_mm10/mm10.chrom.sizes"
# Fiber-seq co-accessible pairs (Supplemental Data Table 3, columns A:B = the two regions)
fiber_xlsx <- "/vast/palmer/pi/garg/Aashik/fiber_seq_paper_2026/cage_analysis_evolved_enhs/Supplemental Data Table 3.xlsx"

# ---- outputs ----
out_dir   <- "/vast/palmer/pi/garg/Aashik/fiber_seq_paper_2026/data_sofiahu_scATAC/cicero_analysis/fig_cicero_analysis/"
conn_dir  <- file.path(out_dir, "connections")   # Section 1 output / Section 2 input
plot_dir  <- file.path(out_dir, "plots")         # Section 2 output
dir.create(conn_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)

# ---- Cicero parameter sets ----
#   distance_constraint: distance (bp) beyond which Cicero expects few cis-regulatory contacts
#   window:              genomic window (bp) for the graphical-lasso models; 2x distance_constraint
distance_constraints <- c(12500, 125000, 250000, 1250000)
windows              <- distance_constraints * 2
fmt_bp <- function(x) format(x, scientific = FALSE, trim = TRUE)
set_ids <- paste0("dist", fmt_bp(distance_constraints), "_win", fmt_bp(windows))
conn_rds <- function(set_id) file.path(conn_dir, paste0(set_id, "_cicero_connections.rds"))

set.seed(2017)   # tSNE embedding used to aggregate cells into pseudo-cells

##########################################################################################
##########################################################################################
#                   SECTION 1: ANALYSIS  (scATAC peaks -> Cicero connections)
##########################################################################################
##########################################################################################

if (run_analysis) {
  suppressPackageStartupMessages({
    library(dplyr)
    library(tidyr)
    library(monocle)
    library(cicero)
  })

  # ---- load peak-by-cell matrix ----
  indata <- Matrix::readMM(file.path(scatac_dir, paste0(scatac_prefix, "_pkmatrix.mtx")))
  indata@x[indata@x > 0] <- 1   # binarize

  cellinfo <- read.table(file.path(scatac_dir, paste0(scatac_prefix, "_barcodes.tsv")))
  row.names(cellinfo) <- cellinfo$V1
  names(cellinfo) <- "cells"

  peaks <- read.table(file.path(scatac_dir, paste0(scatac_prefix, "_peaks.tsv")))
  peakinfo <- peaks %>%
    separate(V1, into = c("chrom", "start", "end"), sep = "[:-]", remove = TRUE)
  names(peakinfo) <- c("chr", "bp1", "bp2")
  peakinfo$site_name <- paste(peakinfo$chr, peakinfo$bp1, peakinfo$bp2, sep = "_")
  row.names(peakinfo) <- peakinfo$site_name

  row.names(indata) <- row.names(peakinfo)
  colnames(indata)  <- row.names(cellinfo)

  # ---- monocle CellDataSet ----
  fd <- methods::new("AnnotatedDataFrame", data = peakinfo)
  pd <- methods::new("AnnotatedDataFrame", data = cellinfo)
  input_cds <- suppressWarnings(newCellDataSet(indata,
                                               phenoData = pd,
                                               featureData = fd,
                                               expressionFamily = VGAM::binomialff(),
                                               lowerDetectionLimit = 0))
  input_cds@expressionFamily@vfamily <- "binomialff"
  input_cds <- monocle::detectGenes(input_cds)
  input_cds <- input_cds[Matrix::rowSums(exprs(input_cds)) != 0, ]   # drop peaks with no reads

  # ---- dimensionality reduction -> aggregate similar cells ----
  input_cds <- detectGenes(input_cds)
  input_cds <- estimateSizeFactors(input_cds)
  input_cds <- reduceDimension(input_cds, max_components = 2, num_dim = 6,
                               reduction_method = "tSNE", norm_method = "none")
  tsne_coords <- t(reducedDimA(input_cds))
  row.names(tsne_coords) <- row.names(pData(input_cds))
  cicero_cds <- make_cicero_cds(input_cds, reduced_coordinates = tsne_coords)

  # ---- run Cicero for each parameter set ----
  for (i in seq_along(set_ids)) {
    cat(sprintf("\n--- %s: distance_constraint = %s bp, window = %s bp ---\n",
                set_ids[i], format(distance_constraints[i], big.mark = ","),
                format(windows[i], big.mark = ",")))

    edp <- estimate_distance_parameter(cicero_cds, window = windows[i],
                                       distance_constraint = distance_constraints[i])
    cat(sprintf("  distance parameter: mean=%.4f, sd=%.4f, median=%.4f\n",
                mean(edp), sd(edp), median(edp)))

    gcm <- generate_cicero_models(cicero_cds, distance_parameter = mean(edp),
                                  window = windows[i], genomic_coords = chrom_sizes)
    ac <- assemble_connections(gcm)
    cat(sprintf("  connections: %s\n", format(nrow(ac), big.mark = ",")))

    # static file consumed by Section 2
    saveRDS(ac, conn_rds(set_ids[i]))
    cat(sprintf("  saved: %s\n", conn_rds(set_ids[i])))
    rm(edp, gcm, ac); gc(verbose = FALSE)
  }
}

##########################################################################################
##########################################################################################
#                   SECTION 2: PLOTTING  (static files -> normalized density figures)
#
#   Independent of Section 1: uses only the .rds connection files in `conn_dir`
#   and the Fiber-seq supplemental table.
##########################################################################################
##########################################################################################

if (run_plots) {
  suppressPackageStartupMessages({
    library(dplyr)
    library(ggplot2)
    library(gridExtra)
    library(readxl)
  })

  cols <- c("Cicero" = "#1E90FF", "Fiber-seq" = "#9A32CD")
  set_labels <- setNames(
    sprintf("Cicero (dist %s, window %s)",
            c("12.5kb", "125kb", "250kb", "1.25Mb"),
            c("25kb", "250kb", "500kb", "2.5Mb")),
    set_ids)

  # ---- helpers ----
  # Peaks are "chr_start_end" (also accepts ":" / "-" separators).
  # Returns, per pair: distance between region midpoints, and the sizes of both regions.
  pair_features <- function(df, dataset) {
    p1 <- do.call(rbind, strsplit(as.character(df$Peak1), "[:_-]"))
    p2 <- do.call(rbind, strsplit(as.character(df$Peak2), "[:_-]"))
    s1 <- as.numeric(p1[, 2]); e1 <- as.numeric(p1[, 3])
    s2 <- as.numeric(p2[, 2]); e2 <- as.numeric(p2[, 3])
    list(
      distance = data.frame(Dataset = dataset, Value = abs((s2 + e2) / 2 - (s1 + e1) / 2)),
      size     = data.frame(Dataset = dataset, Value = c(e1 - s1, e2 - s2))
    )
  }

  plot_density <- function(dat, title, xlab) {
    ggplot(dat %>% filter(Value > 0), aes(x = Value, color = Dataset, fill = Dataset)) +
      geom_density(alpha = 0.2, linewidth = 1) +   # per-dataset density, each integrates to 1
      scale_x_log10(labels = scales::comma) +
      labs(title = title, x = xlab, y = "Density") +
      theme_classic() +
      scale_fill_manual(values = cols) +
      scale_color_manual(values = cols) +
      theme(plot.title = element_text(hjust = 0.5, size = 12, face = "bold"))
  }

  save_both <- function(plot, name, width, height) {
    ggsave(file.path(plot_dir, paste0(name, ".pdf")), plot, width = width, height = height)
    ggsave(file.path(plot_dir, paste0(name, ".png")), plot, width = width, height = height, dpi = 300)
  }

  # ---- Fiber-seq pairs (static input) ----
  fiber_df <- read_xlsx(fiber_xlsx, range = cell_cols("A:B"))
  colnames(fiber_df) <- c("Peak1", "Peak2")
  fiber_feat <- pair_features(fiber_df, "Fiber-seq")
  cat(sprintf("Fiber-seq pairs: %s\n", format(nrow(fiber_df), big.mark = ",")))

  # ---- one figure per Cicero parameter set ----
  for (set_id in set_ids) {
    f <- conn_rds(set_id)
    if (!file.exists(f)) {
      warning(sprintf("missing %s; run `Rscript fig_cicero_analysis_plot.R analysis` first", f))
      next
    }
    ac <- readRDS(f)
    cicero_feat <- pair_features(ac, "Cicero")
    cat(sprintf("%s: %s Cicero pairs\n", set_id, format(nrow(ac), big.mark = ",")))
    rm(ac)

    label <- set_labels[[set_id]]
    p_dist <- plot_density(rbind(cicero_feat$distance, fiber_feat$distance),
                           paste0("Density of Distances\n", label), "Distance (bp, log scale)")
    p_size <- plot_density(rbind(cicero_feat$size, fiber_feat$size),
                           paste0("Density of Region Sizes\n", label), "Size (bp, log scale)")
    save_both(arrangeGrob(p_dist, p_size, ncol = 2),
              paste0(set_id, "_density_distributions"), 10, 3)
    rm(cicero_feat); gc(verbose = FALSE)
  }

  cat(sprintf("\nPlots saved to: %s\n", plot_dir))
  print(sessionInfo())
}
