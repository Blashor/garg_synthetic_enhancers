import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import os
import math
import numpy as np

script_dir = os.path.dirname(os.path.abspath(__file__))
directory = os.path.join(script_dir, "../data/rep3_flip_swap/")
output_dir = os.path.join(script_dir, "../figures/")
size_threshold = 100
regions = [(2452, 2964), (2964, 3476)]

panel_color = "#7392BE"

filter_entries = [
    "003_3_rep3_g90_flip_reads.bam.msp.bed",
    "002_2_rep3_flip_e2_e1_reads.bam.msp.bed",
    "006_6_rep3_flip_e1_e2rc_reads.bam.msp.bed",
    "004_4_rep3_flip_e1rc__e2_reads.bam.msp.bed",
    "005_5_rep3_flip_e1rc__e2rc_reads.bam.msp.bed",
    "001_1_r3g1_rep3_flip_reads.bam.msp.bed",
]

labels = [
    "G90",
    "G90 E2/E1",
    "G90 E1/E2rc",
    "G90 E1rc/E2",
    "G90 E1rc/E2rc",
    "G0",
]


def set_style(ax):
    ax.spines[["right", "top", "bottom"]].set_visible(False)
    ax.spines["left"].set_linewidth(1.5)
    ax.tick_params(axis="x", width=0, labelbottom=False)
    ax.tick_params(axis="y", width=2, labelsize=6)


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


def fiber_class(blocks):
    p1intersect = False
    p2intersect = False
    for start, end in blocks:
        if end - start > size_threshold:
            if max(start, regions[0][0]) <= min(end, regions[0][1]):
                p1intersect = True
            if max(start, regions[1][0]) <= min(end, regions[1][1]):
                p2intersect = True
    if p1intersect:
        return "a" if p2intersect else "b"
    return "c" if p2intersect else "d"


def get_fibers(f):
    fiber5000 = np.ones(5000)
    coverage5000 = np.zeros(5000)
    counts = dict.fromkeys("abcd", 0)
    fibers = {k: [] for k in "abcd"}

    with open(f) as file:
        for line in file:
            if not line.strip() or line.startswith(("#", "track ", "browser ")):
                continue
            cell = line.rstrip("\r\n").split("\t")
            start, end = int(cell[1]), int(cell[2])
            sizes = [int(size) for size in cell[10].split(",") if size]
            starts = [int(offset) for offset in cell[11].split(",") if offset]
            if end <= start or len(sizes) != len(starts) or len(sizes) != int(cell[9]):
                raise ValueError(f"Invalid BED12 fiber in {f}")

            blocks = []
            for size, offset in zip(sizes, starts):
                if size < 0 or offset < 0 or offset + size > end - start:
                    raise ValueError(f"MSP outside fiber span in {f}")
                blocks.append((start + offset, start + offset + size))

            for i in range(start, min(end, 5000)):
                fiber5000[i - 1] += 1
            for lo, hi in blocks:
                if hi - lo > size_threshold:
                    for i in range(lo, min(hi, 5000)):
                        coverage5000[i - 1] += 1

            cls = fiber_class(blocks)
            counts[cls] += 1
            if start <= regions[0][0] and end >= regions[-1][1] and end - start >= 500:
                fibers[cls].append((cls, sum(sizes), (start, end - start, sizes, starts)))

    return counts, coverage5000 / fiber5000, fibers


def odds_ratio(counts):
    a, b, c, d = [counts[k] for k in "abcd"]
    return round((2 * a / (b + c)) ** 2, 2) if b + c else float("nan")


fiber_data = [get_fibers(os.path.join(directory, f)) for f in filter_entries]

os.makedirs(output_dir, exist_ok=True)
plt.rcParams["svg.fonttype"] = "none"
observed_max = max(float(np.nanmax(coverage)) for _, coverage, _ in fiber_data)
coverage_ymax = 0.3 if observed_max <= 0.3 else 0.9
f_n = len(filter_entries)

fig, ax = plt.subplots(
    2 * f_n,
    1,
    gridspec_kw={"height_ratios": [2, 1] * f_n},
    figsize=(4, f_n),
    sharex=True,
)

for fei, f in enumerate(filter_entries):
    f_name = labels[fei]

    set_style(ax[2 * fei])
    set_style(ax[2 * fei + 1])

    counts, coverage5000, fiber_groups = fiber_data[fei]
    stat = odds_ratio(counts)

    ax[2 * fei].set_ylim(0, coverage_ymax)
    ax[2 * fei].set_yticks([coverage_ymax])

    alpha = 0.85
    if fei == f_n - 1:
        alpha = 0.35

    ax[2 * fei].text(
        1,
        0,
        f"{stat}",
        transform=ax[2 * fei].transAxes,
        ha="center",
        va="center",
        fontsize=8,
    )

    ax[2 * fei].stairs(
        coverage5000,
        np.arange(5001) - 0.5,
        baseline=0,
        fill=True,
        linewidth=0,
        color=panel_color,
        alpha=alpha,
    )

    ax[2 * fei].set_ylabel(
        f_name,
        rotation=0,
        fontsize=9,
        ha="right",
        va="center",
    )
    ax[2 * fei].yaxis.set_label_coords(-0.28, -0.5)

    for region_start, region_end in regions:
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

    display_counts = {k: len(fiber_groups[k]) for k in "abcd"}
    fibers = select_fibers(fiber_groups, display_counts)

    for fi, fiber in enumerate(fibers):
        data = fiber[2]

        rect = Rectangle(
            (data[0], fi),
            data[1],
            1,
            edgecolor="#f0f0f0",
            facecolor="#f0f0f0",
            alpha=1,
            linewidth=1.00,
        )
        ax[2 * fei + 1].add_patch(rect)

        for size, start in zip(data[2], data[3]):
            if size > size_threshold:
                rect = Rectangle(
                    (data[0] + start, fi),
                    size,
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
plt.savefig(os.path.join(output_dir, "S9F_rep3_msp_gt100_window512.svg"), bbox_inches="tight")
plt.close(fig)
