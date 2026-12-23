#Fig S1E Venn_Diagram
#Script written by GPT6.0-Nov2026 based on BT's original table, reviewed by SG & BT
#!/usr/bin/env Rscript
# ------------------------------------------------------------------
# Area-proportional 3-way Venn diagram (FIRE / DNase / ATAC)
#
# Input CSV columns: Assembly, Start, End, Type
#   Type is one of FIRE_only, FIRE_ATAC_only, FIRE_DNASE_only,
#   FIRE_DNASE_ATAC. The DNase-only, ATAC-only and DNase+ATAC
#   counts are hard-coded below (they are not in the input file).
#
# Usage:
#   Rscript fire_venn.R input.csv [output.svg]
# ------------------------------------------------------------------

# install.packages("eulerr")   # run once if needed
library(eulerr)

args     <- commandArgs(trailingOnly = TRUE)
in_file  <- if (length(args) >= 1) args[1] else
  "FIRE.downsampled_400000.venn_regions.csv"
out_file <- if (length(args) >= 2) args[2] else
  sub("\\.csv$", ".venn3.svg", basename(in_file))

# ---- Read data -----------------------------------------------------
# The file has a UTF-8 byte-order mark and trailing spaces in the
# headers ("Start ", "End "), so clean both.
df <- read.csv(in_file, fileEncoding = "UTF-8-BOM",
               stringsAsFactors = FALSE, check.names = FALSE)
names(df) <- trimws(names(df))
df$Type   <- trimws(df$Type)

counts <- table(df$Type)
print(counts)

get_n <- function(x) if (x %in% names(counts)) as.numeric(counts[[x]]) else 0

# ---- Disjoint region counts ----------------------------------------
regions <- c(
  "FIRE"            = get_n("FIRE_only"),
  "FIRE&DNASE"      = get_n("FIRE_DNASE_only"),
  "FIRE&ATAC"       = get_n("FIRE_ATAC_only"),
  "FIRE&DNASE&ATAC" = get_n("FIRE_DNASE_ATAC"),
  # Non-FIRE regions are not in the input file; specified manually.
  "DNASE"           = 28055,   # DNase only
  "DNASE&ATAC"      = 9595,    # DNase + ATAC (no FIRE)
  "ATAC"            = 4172     # ATAC only
)

# ---- Fit area-proportional circles ---------------------------------
# Three circles cannot always match seven region areas exactly;
# eulerr finds the best fit. Check diagError / stress in the printout
# (diagError < ~0.01 means the areas are visually accurate).
# For a closer fit, change shape = "circle" to shape = "ellipse".
set.seed(1)
fit <- euler(regions, shape = "circle")
print(fit)
cat("diagError:", round(fit$diagError, 4),
    "  stress:", round(fit$stress, 4), "\n")

# ---- Draw ----------------------------------------------------------
p <- plot(
  fit,
  # same red / green / blue translucent palette as the example
  fills      = list(fill = c("#FF0000", "#00A000", "#0000FF"),
                    alpha = 0.40),
  edges      = FALSE,                          # no circle outlines
  labels     = list(fontsize = 26, font = 2),  # set names: big, bold
  quantities = list(fontsize = 20, font = 2,   # counts: big, bold
                    type = "counts")
)

svg(out_file, width = 9, height = 8)
print(p)
dev.off()
message("Saved: ", out_file)
