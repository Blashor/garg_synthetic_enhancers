# first survivor per replicate/gen; sqrt(raw score)
# each model has its own unmasked scores

import csv
import math
import re
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

march_sat = "../data/SAT16215477.out"
ce43_sat = "../data/SAT16101646.out"
march_original = "../data/INSIDE_jun13.txt"
ce43_original = "../data/INSIDE_graded_on4_3model.txt"
max_generation = 300
out = "../figures/S7E_masks"

colors = {"3": "#7192BE", "6": "#C03830", "28": "#59A14F"}
panels = [
    ("motif_only", "Motif only"),
    ("gc_gain_outside_motifs", "GC gain outside motifs"),
    ("outside_motif_only", "Outside motifs only"),
]


def mpl_style():
    plt.rcParams.update(
        {
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.linewidth": 1.5,
            "axes.titleweight": "semibold",
            "axes.titlesize": 10,
            "font.size": 9,
            "xtick.major.width": 2,
            "ytick.major.width": 2,
            "svg.fonttype": "none",
            "axes.grid": False,
        }
    )


def read_scores(path, maximum, original=False):
    grouped = {}
    with open(path) as file:
        for line in file:
            cell = line.rstrip().split("\t")
            if len(cell) != 4:
                continue
            gm = re.fullmatch(r"Gen:\s*(\d+)", cell[0])
            if not gm or not 1 <= int(gm[1]) <= maximum:
                continue
            pattern = (
                r"line256rep(3|6|28)"
                if original
                else r"line256rep(3|6|28)__(motif_only|gc_gain_outside_motifs|outside_motif_only)"
            )
            match = re.fullmatch(pattern, cell[1])
            if not match:
                continue
            value = float(cell[3])
            if not math.isfinite(value) or value < 0:
                raise ValueError(cell[1])
            key = (match[1], "original" if original else match[2], int(gm[1]))
            if key not in grouped:
                grouped[key] = []
            grouped[key].append((value, cell[2]))
    conditions = ["original"] if original else [c for c, title in panels]
    for rep in colors:
        for condition in conditions:
            for gen in range(1, maximum + 1):
                n = len(grouped[(rep, condition, gen)])
                if n != 4:
                    raise ValueError((rep, condition, gen))
    return {key: (math.sqrt(rows[0][0]), rows[0][0], rows[0][1]) for key, rows in grouped.items()}


def main():
    rows = [("March model", march_sat, march_original), ("c_e43 model", ce43_sat, ce43_original)]
    datasets = []
    for label, sat, baseline in rows:
        scores = read_scores(sat, max_generation)
        originals = read_scores(baseline, max_generation, True) if baseline else {}
        if originals:
            for rep in colors:
                if scores[(rep, "motif_only", 1)][2] != originals[(rep, "original", 1)][2]:
                    raise ValueError((label, rep))
        datasets.append((scores, originals))
    for key in datasets[0][0]:
        if datasets[0][0][key][2] != datasets[1][0][key][2]:
            raise ValueError(key)
    mpl_style()
    fig, axes = plt.subplots(2, 3, figsize=(12.6, 6.7), sharex=True, sharey=True)
    maximum = max(
        value[0] for scores, originals in datasets for values in (scores, originals) for value in values.values()
    )
    ylim = 20 * math.ceil(maximum * 1.05 / 20)
    generations = np.arange(1, max_generation + 1)
    for row, ((label, sat, baseline), (scores, originals)) in enumerate(zip(rows, datasets)):
        for col, (condition, title) in enumerate(panels):
            ax = axes[row, col]
            for rep, color in colors.items():
                if originals:
                    y = [originals[(rep, "original", int(g))][0] for g in generations]
                    ax.plot(generations, y, color=color, ls=":", lw=1.4, alpha=0.85, zorder=1)
                y = [scores[(rep, condition, int(g))][0] for g in generations]
                ax.plot(generations, y, color=color, lw=1.65, alpha=0.96, zorder=2)
            ax.set(xlim=(0, max_generation), ylim=(-0.015 * ylim, ylim))
            ax.set_yticks(np.arange(0, ylim + 1, 25))
            ax.set_xticks(np.linspace(0, max_generation, 6))
            ax.grid(False)
            if row == 0:
                ax.set_title(title)
            if col == 0:
                ax.set_ylabel("Odds Ratio", fontsize=10)
            if not originals and col == 0:
                ax.text(
                    0.04,
                    0.93,
                    "Original scores unavailable",
                    transform=ax.transAxes,
                    fontsize=8,
                    color="#555555",
                    va="top",
                )
    handles = [Line2D([], [], color=c, lw=2, label=f"Rep {r}") for r, c in colors.items()]
    handles += [
        Line2D([], [], color="#333333", lw=1.65, label="Masked"),
        Line2D([], [], color="#555555", lw=1.4, ls=":", label="Original"),
    ]
    fig.legend(handles=handles, frameon=False, loc="upper center", ncol=5, bbox_to_anchor=(0.52, 0.995))
    fig.supxlabel("Generation", fontsize=10)
    fig.tight_layout(rect=(0.005, 0.035, 1, 0.94), h_pad=1.5, w_pad=1.6)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    plt.savefig(out + ".svg", bbox_inches="tight")
    plt.savefig(out + ".png", dpi=300, bbox_inches="tight")
    with open(out + ".csv", "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            ["model", "replicate", "condition", "generation", "survivor", "raw_score", "odds_ratio", "source_file"]
        )
        for (label, sat, baseline), (scores, originals) in zip(rows, datasets):
            for values, source in [(scores, sat), (originals, baseline)]:
                for (rep, condition, gen), (value, raw, seq) in sorted(values.items()):
                    writer.writerow([label, rep, condition, gen, 1, raw, value, os.path.basename(source)])
    plt.show()


main()
