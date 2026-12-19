#!/usr/bin/env python3

import os
import subprocess

import matplotlib.pyplot as plt
from matplotlib_venn import venn3

bed_a = "../data/3runs-FDR-FIRE-peaks.bed"
bed_b = "../data/SRX188657.05_DNASE.bed"
bed_c = "../data/SRX4401197.05_ATAC.bed"


def count_bed(path):
    with open(path) as file:
        return sum(1 for line in file if line.strip() and not line.startswith(("#", "track", "browser")))


def overlaps(a, b, records=None):
    output = subprocess.check_output(
        ["bedtools", "intersect", "-c", "-a", a, "-b", b],
        input=records,
        text=True,
    )
    return [int(line.rsplit("\t", 1)[-1]) > 0 for line in output.splitlines()]


fire = subprocess.check_output(["bedtools", "merge", "-i", bed_a], text=True)
fire = "".join(line for line in fire.splitlines(keepends=True) if not line.startswith("chrY"))

dnase = overlaps("stdin", bed_b, fire)
atac = overlaps("stdin", bed_c, fire)

AB = sum(dnase)
AC = sum(atac)
BC = sum(overlaps(bed_b, bed_c))
ABC = sum(b and c for b, c in zip(dnase, atac))

subsets = (
    len(dnase) - AB - AC + ABC,
    count_bed(bed_b) - AB - BC + ABC,
    AB - ABC,
    count_bed(bed_c) - AC - BC + ABC,
    AC - ABC,
    BC - ABC,
    ABC,
)

os.makedirs("../figures", exist_ok=True)
plt.figure(figsize=(6, 6))
venn3(subsets=subsets, set_labels=("FIRE", "DNASE", "ATAC"))
plt.tight_layout()
plt.savefig("../figures/S1E_fire_dnase_atac_venn.svg", bbox_inches="tight")
plt.show()
