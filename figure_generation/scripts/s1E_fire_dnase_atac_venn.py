# downsampled FIRE venn; separate from the SG final venn

import os
import random
import subprocess
from collections import Counter

import matplotlib.pyplot as plt
from matplotlib_venn import venn3

# FIRE peaks
bed_a = "../data/3runs-FDR-FIRE-peaks.bed"
bed_b = "../data/SRX188657.05_DNASE.bed"
bed_c = "../data/SRX4401197.05_ATAC.bed"

name_a = "FIRE"
name_b = "DNASE"
name_c = "ATAC"

outdir = "../figures"
os.makedirs(outdir, exist_ok=True)


def read_bed(f):
    with open(f) as file:
        return [line for line in file if line.strip() and not line.startswith(("#", "track", "browser"))]


def overlap(a, b):
    data = subprocess.check_output(["bedtools", "intersect", "-c", "-a", a, "-b", b], text=True)
    return [int(line.split("\t")[-1]) > 0 for line in data.splitlines()]


dnase = overlap(bed_a, bed_b)
atac = overlap(bed_a, bed_c)
regions = ["FIRE_only", "FIRE_DNASE_only", "FIRE_ATAC_only", "FIRE_DNASE_ATAC"]
counts = Counter()
with open(fire_region_output, "w") as file:
    for line, b, c in zip(lines, dnase, atac, strict=True):
        region = regions[b + 2 * c]
        counts[region] += 1
        file.write(line.rstrip("\n") + "\t" + region + "\n")

A_only, AB_only, AC_only, ABC = [counts[r] for r in regions]
B = len(read_bed(bed_b))
C = len(read_bed(bed_c))
BC = sum(overlap(bed_b, bed_c))
B_only = B - sum(dnase) - BC + ABC
C_only = C - sum(atac) - BC + ABC
BC_only = BC - ABC

plt.figure(figsize=(6, 6))

venn3(
    subsets=(
        A_only,
        B_only,
        AB_only,
        C_only,
        AC_only,
        BC_only,
        ABC,
    ),
    set_labels=(name_a, name_b, name_c),
)

plt.tight_layout()

output_figure = os.path.join(
    outdir,
    f"bed_venn3_FIRE.svg",
)

plt.savefig(
    output_figure,
    dpi=300,
    bbox_inches="tight",
)


plt.show()
