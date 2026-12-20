#!/usr/bin/env bash

BAMS=(sample1.bam sample2.bam sample3.bam)
HCOE_BED=HCOE_enhancers.bed
CE_BED=CE_enhancers.bed
OUTDIR=output
FLANK=250
SPAN=0.2

mkdir -p "$OUTDIR"

METH_BAMS=()
for bam in "${BAMS[@]}"; do
    out="$OUTDIR/$(basename "${bam%.bam}").5mc.bam"
    jasmine "$bam" "$out"
    METH_BAMS+=("$out")
done

samtools merge -o "$OUTDIR/merged.unsorted.bam" "${METH_BAMS[@]}"
samtools sort -o "$OUTDIR/merged.5mc.bam" "$OUTDIR/merged.unsorted.bam"
samtools index "$OUTDIR/merged.5mc.bam"
rm "$OUTDIR/merged.unsorted.bam"

aligned_bam_to_cpg_scores \
    --bam "$OUTDIR/merged.5mc.bam" \
    --output-prefix "$OUTDIR/merged_cpg"

computeMatrix reference-point \
    --referencePoint center \
    -b "$FLANK" -a "$FLANK" \
    --binSize 10 \
    -R "$HCOE_BED" "$CE_BED" \
    -S "$OUTDIR/merged_cpg.combined.bw" \
    --missingDataAsZero \
    -o "$OUTDIR/metagene_5mC.matrix.gz"

plotProfile \
    -m "$OUTDIR/metagene_5mC.matrix.gz" \
    -o "$OUTDIR/metagene_5mC_profile.png" \
    --outFileNameData "$OUTDIR/metagene_5mC_profile.tab"

python3 - "$OUTDIR/metagene_5mC_profile.tab" "$OUTDIR/metagene_5mC_CE_HCOE_loess.svg" "$FLANK" "$SPAN" <<'EOF'
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from statsmodels.nonparametric.smoothers_lowess import lowess

data, out, flank, span = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4])
colors = {"HCOE": "#1A79B8", "CE": "#FF831E"}

profiles = {}
for line in open(data):
    row = line.rstrip("\n").split("\t")
    if len(row) < 3 or row[0].strip('"') in ("bin labels", "bins"):
        continue
    group = "HCOE" if "HCOE" in row[1] else "CE"
    profiles[group] = np.array([float(c) for c in row[2:] if c.strip()])

fig, ax = plt.subplots(figsize=(6, 5))
for group, y in profiles.items():
    n = len(y)
    x = -flank + (np.arange(n) + 0.5) * (2 * flank / n)
    s = lowess(y * 100, x, frac=span, return_sorted=True)
    ax.plot(s[:, 0], s[:, 1], color=colors[group], linewidth=1.2, label=group)

ax.set_xticks([-200, -100, 0, 100, 200])
ax.set_xlabel("Distance from region center (bp)")
ax.set_ylabel("CpG methylation (%)")
ax.margins(x=0)
ax.set_ylim(0, 100)
ax.set_title("5mC at CE vs HCOE enhancers")
ax.legend()
fig.tight_layout()
fig.savefig(out)
EOF
