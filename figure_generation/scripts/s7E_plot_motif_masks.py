import math
import os

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

models = [
    ("../data/SAT16215477.out", "../data/INSIDE_jun13.txt"),
    ("../data/SAT16101646.out", "../data/INSIDE_graded_on4_3model.txt"),
]
panels = [
    ("motif_only", "Motif only"),
    ("gc_gain_outside_motifs", "GC gain outside motifs"),
    ("outside_motif_only", "Outside motifs only"),
]
colors = {"3": "#7192BE", "6": "#C03830", "28": "#59A14F"}
last_gen = 300
gens = np.arange(1, last_gen + 1)

# first survivor, use the original score from the same model
scores = {}
for row, files in enumerate(models):
    for path in files:
        with open(path) as file:
            for line in file:
                if not line.startswith("Gen:"):
                    continue
                cell = line.rstrip().split("\t")
                name, _, condition = cell[1].partition("__")
                rep = name.removeprefix("line256rep")
                gen = int(cell[0].split(":")[1])
                if name != "line256rep" + rep or rep not in colors or not 1 <= gen <= last_gen:
                    continue
                key = (row, rep, condition or "original", gen)
                if key not in scores:
                    scores[key] = math.sqrt(float(cell[3]))

plt.rcParams.update({
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.linewidth": 1.5, "xtick.major.width": 2, "ytick.major.width": 2,
    "svg.fonttype": "none", "axes.grid": False,
})
fig, axes = plt.subplots(len(models), len(panels), figsize=(4.2 * len(panels), 3.35 * len(models)),
                         sharex=True, sharey=True, squeeze=False)
ylim = 20 * math.ceil(max(scores.values()) * 1.05 / 20)

for row, axs in enumerate(axes):
    for col, (condition, title) in enumerate(panels):
        ax = axs[col]
        for rep, color in colors.items():
            original = [scores[row, rep, "original", g] for g in gens]
            masked = [scores[row, rep, condition, g] for g in gens]
            ax.plot(gens, original, color=color, ls=":", lw=1.4, alpha=0.85, zorder=1)
            ax.plot(gens, masked, color=color, lw=1.65, alpha=0.96, zorder=2)
        ax.set(xlim=(0, last_gen), ylim=(-0.015 * ylim, ylim))
        ax.set_yticks(np.arange(0, ylim + 1, 25))
        ax.set_xticks(np.linspace(0, last_gen, 6))
        if row == 0:
            ax.set_title(title)
        if col == 0:
            ax.set_ylabel("Odds Ratio", fontsize=10)

handles = [Line2D([], [], color=color, lw=2, label="Rep " + rep) for rep, color in colors.items()]
handles += [
    Line2D([], [], color="#333333", lw=1.65, label="Masked"),
    Line2D([], [], color="#555555", lw=1.4, ls=":", label="Original"),
]
fig.legend(handles=handles, frameon=False, loc="upper center", ncol=5, bbox_to_anchor=(0.52, 0.995))
fig.supxlabel("Generation", fontsize=10)
fig.tight_layout(rect=(0.005, 0.035, 1, 0.94), h_pad=1.5, w_pad=1.6)

os.makedirs("../figures", exist_ok=True)
plt.savefig("../figures/S7E_masks.svg", bbox_inches="tight")
plt.savefig("../figures/S7E_masks.png", dpi=300, bbox_inches="tight")
plt.show()
