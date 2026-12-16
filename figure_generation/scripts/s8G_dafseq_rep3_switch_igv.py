# MSP >100 for switch; count full enhancers, shade central 256 bp
# display enriched 3x, capped at 50% accessible

import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import os
import math
import numpy as np

directory = "../data/rep3_switch"

panel_color = "#7392BE"
size_threshold = 100
regions = [
    (2452, 2964),  # full E1
    (2964, 3476),  # full E2
]

shade_regions = [
    (2452 + 128, 2964 - 128),
    (2964 + 128, 3476 - 128),
]

rep3_switch = [
    "S959Y7_2_r3g90__90_90.bam.msp.bed",
    "S959Y7_4_r3g_90_1.bam.msp.bed",
    "S959Y7_3_r3g_1_90.bam.msp.bed",
    "r3g1_1_1_reads.bam.msp.bed",
]

rep3_switch_labels = [
    "90/90\nGen90 E1 + E2",
    "90/1\nGen90 E1",
    "1/90\nGen90 E2",
    "1/1\nGen1 E1 + E2",
]

rep3_switch_expected = {
    "S959Y7_2_r3g90__90_90.bam.msp.bed": (93, 24, 40, 240),
    "S959Y7_4_r3g_90_1.bam.msp.bed": (10, 5, 5, 94),
    "S959Y7_3_r3g_1_90.bam.msp.bed": (147, 13, 177, 283),
    "r3g1_1_1_reads.bam.msp.bed": (28, 28, 36, 275),
}


def intersect(region1, region2):
    start1, end1 = region1
    start2, end2 = region2

    start = max(start1, start2)
    end = min(end1, end2)

    if start <= end:
        return (start, end)
    else:
        return None


def set_style(ax):
    ax.spines[["right", "top", "bottom"]].set_visible(False)
    ax.spines["left"].set_linewidth(1.5)
    ax.tick_params(axis="x", width=0, labelbottom=False)
    ax.tick_params(axis="y", width=2, labelsize=6)


def get_fibers(f, size_threshold, count_regions):
    fiber5000 = np.ones([5000])
    coverage5000 = np.zeros([5000])
    counts = {"a": 0, "b": 0, "c": 0, "d": 0}
    fibers = {"a": [], "b": [], "c": [], "d": []}
    with open(f) as file:
        for line in file:
            cell = line.split("\t")
            start, end = int(cell[1]), int(cell[2])
            sizes = cell[10].split(",")
            starts = cell[11].split(",")
            p1intersect = False
            p2intersect = False
            for i in range(start, min(end, 5000)):
                fiber5000[i - 1] += 1
            for size, offset in zip(sizes, starts):
                if size == "" or offset == "":
                    continue
                if int(size) > size_threshold:
                    block_start = start + int(offset)
                    block_end = block_start + int(size)
                    for i in range(block_start, min(block_end, 5000)):
                        coverage5000[i - 1] += 1
                    if intersect(count_regions[0], (block_start, block_end)) is not None:
                        p1intersect = True
                    if intersect(count_regions[1], (block_start, block_end)) is not None:
                        p2intersect = True
            if p1intersect:
                cls = "a" if p2intersect else "b"
            else:
                cls = "c" if p2intersect else "d"
            counts[cls] += 1
            if end - start >= 500:
                msp_amt = sum(int(size) for size in sizes if size != "")
                fibers[cls].append([cls, msp_amt, (start, end - start, sizes, starts)])
    return counts, coverage5000 / fiber5000, fibers


def odds_ratio(counts):
    a, b, c, d = [counts[k] for k in "abcd"]
    stat1 = -1
    if b and c:
        stat1 = round(a**2 / ((b + c) / 2) ** 2, 2)
    return a, b, c, d, stat1


def evenly_take(items, n):
    if n <= 0:
        return []
    if n >= len(items):
        return list(items)
    idx = np.rint(np.linspace(0, len(items) - 1, n)).astype(int)
    return [items[i] for i in idx]


def proportional_quotas(counts, target):
    if target <= 0 or sum(counts.values()) == 0:
        return {k: 0 for k in "abc"}
    raw = {k: target * counts[k] / sum(counts.values()) for k in "abc"}
    q = {k: min(counts[k], int(raw[k])) for k in "abc"}
    order = sorted("abc", key=lambda k: (raw[k] - int(raw[k]), counts[k] - q[k]), reverse=True)
    left = target - sum(q.values())
    while left > 0:
        for k in order:
            if q[k] < counts[k]:
                q[k] += 1
                left -= 1
                if left == 0:
                    break
    return q


def select_fibers(fibers, counts, max_fraction=0.75, max_fibers=100):
    a, b, c, d = [counts[k] for k in "abcd"]
    n = a + b + c
    total = n + d
    display_n = min(max_fibers, math.ceil(n * 3.0)) if n else min(10, len(fibers["d"]))
    display_n = min(display_n, sum(len(fibers[k]) for k in "abcd"))
    on = 0
    if n:
        on = min(n, display_n, max(1, round(display_n * min(max_fraction, 3.0 * n / total))))
    off = min(d, display_n - on)
    on += min(n - on, display_n - on - off)
    off += min(d - off, display_n - on - off)
    quotas = proportional_quotas({"a": a, "b": b, "c": c}, on)
    quotas["d"] = off
    selected = []
    for k in "abcd":
        selected.extend(evenly_take(fibers[k], quotas[k]))
    return sorted(selected, key=lambda x: x[1])


def get_bed(name):
    for root, dirs, files in os.walk(directory):
        if name in files:
            f = os.path.join(root, name)
            counts, coverage, fibers = get_fibers(f, 100, regions)
            if odds_ratio(counts)[:4] == rep3_switch_expected[name]:
                return f
    raise FileNotFoundError(name)


filter_entries = [get_bed(name) for name in rep3_switch]
fiber_data = [get_fibers(f, size_threshold, regions) for f in filter_entries]
labels = rep3_switch_labels
coverage_ymax = 0.3 if max(np.nanmax(data[1]) for data in fiber_data) <= 0.3 else 0.9
f_n = len(filter_entries)

fig, ax = plt.subplots(
    2 * f_n,
    1,
    gridspec_kw={"height_ratios": [2, 1] * f_n},
    figsize=(4, f_n),
    sharex=True,
)

for fei in range(f_n):
    set_style(ax[2 * fei])
    set_style(ax[2 * fei + 1])

    ax[2 * fei].set_ylim(0, coverage_ymax)
    ax[2 * fei].set_yticks([coverage_ymax])

    alpha = 0.85
    if fei == f_n - 1:
        alpha = 0.35

    counts, coverage5000, fiber_groups = fiber_data[fei]
    stat = odds_ratio(counts)[-1]

    ax[2 * fei].text(1, 0, f"{stat}", transform=ax[2 * fei].transAxes, ha="center", va="center", fontsize=8)

    ax[2 * fei].bar(range(5000), coverage5000, width=1.0, color=panel_color, alpha=alpha)

    ax[2 * fei].set_ylabel(labels[fei], rotation=0, fontsize=9, ha="right", va="center")
    ax[2 * fei].yaxis.set_label_coords(-0.28, -0.5)

    for region_start, region_end in shade_regions:
        rect = Rectangle(
            (region_start, 0),
            region_end - region_start,
            1000,
            edgecolor="grey",
            facecolor="grey",
            alpha=0.15,
            linewidth=0.05,
        )
        ax[2 * fei].add_patch(rect)

    fibers = select_fibers(fiber_groups, counts, 0.50)

    for fi, fiber in enumerate(fibers):
        data = fiber[2]

        rect = Rectangle(
            (data[0], fi), data[1], 1, edgecolor="#f0f0f0", facecolor="#f0f0f0", alpha=1, linewidth=1.00
        )
        ax[2 * fei + 1].add_patch(rect)

        for size, start in zip(data[2], data[3]):
            if size == "" or start == "":
                continue

            if int(size) > size_threshold:
                rect = Rectangle(
                    (data[0] + int(start), fi),
                    int(size),
                    1,
                    edgecolor=panel_color,
                    facecolor=panel_color,
                    alpha=1,
                    linewidth=1.5,
                )
                ax[2 * fei + 1].add_patch(rect)

    ax[2 * fei + 1].spines["left"].set_linewidth(0)
    ax[2 * fei + 1].set_xlim(2448 - 103 * 2.5, 3481 + 102 * 3)
    ax[2 * fei + 1].set_yticks([])
    ax[2 * fei + 1].yaxis.set_label_coords(-0.28, 0.5)

    ax[2 * fei + 1].set_ylim(0, max(1, len(fibers)))

plt.subplots_adjust(hspace=0.2, left=0.30)
plt.savefig("../figures/S8G_rep3_switch_msp100.svg")
