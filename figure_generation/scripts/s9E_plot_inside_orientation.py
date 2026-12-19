import csv
import math
import os

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

input_file = "../data/INSIDE_orientation.out"
last_gen = 150
colors = {"3": "#7192BE", "6": "#C03830"}
conditions = {
    "unedited": ("Original", (0, (1, 2))),
    "swap": ("Enhancer swap", "-"),
    "e1rc_e2": ("E1 RC / E2", (0, (6, 2))),
    "e1_e2rc": ("E1 / E2 RC", (0, (6, 2, 1, 2))),
    "e1rc_e2rc": ("E1 RC / E2 RC", (0, (6, 2, 1, 2, 1, 2))),
}

scores = {}
with open(input_file) as file:
    suffixes = {"": "unedited", "swap": "swap", "leftRC": "e1rc_e2", "rightRC": "e1_e2rc", "bothRC": "e1rc_e2rc"}
    for line in file:
        if not line.startswith("Gen:"):
            continue
        cell = line.rstrip().split("\t")
        name, _, suffix = cell[1].partition("_")
        rep = name.removeprefix("line256rep")
        gen = int(cell[0].split(":")[1])
        if name != "line256rep" + rep or rep not in colors or not 1 <= gen <= last_gen:
            continue
        condition = suffixes[suffix] if suffix in suffixes else suffix.lstrip("_")
        if condition in conditions:
            scores.setdefault((rep, condition, gen), []).append(math.sqrt(float(cell[3])))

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
fig, ax = plt.subplots(figsize=(5.2, 4.3))
for rep, color in colors.items():
    for condition, (label, style) in conditions.items():
        gens = sorted(g for r, c, g in scores if r == rep and c == condition)
        if input_file.endswith(".csv"):
            values = [scores[rep, condition, gen][0] for gen in gens]
        else:
            gens = range(1, last_gen + 1)
            values = [np.mean(scores[rep, condition, gen]) for gen in gens]
        if condition == "unedited":
            ax.plot(gens, values, color=color, ls=style, lw=1.25, alpha=0.65, zorder=1)
        else:
            ax.plot(gens, values, color=color, ls=style, lw=1.65, alpha=0.96, zorder=2)

ymax = 10 * math.ceil(max(max(line.get_ydata()) for line in ax.lines) * 1.05 / 10)
ax.set(xlim=(0, last_gen), ylim=(0, ymax), xlabel="Generation", ylabel="Odds Ratio")
ax.set_xticks(np.linspace(0, last_gen, 6))
ax.set_title("Enhancer swap and reverse complement")

rep_handles = [Line2D([], [], color=color, lw=2, label="Rep " + rep) for rep, color in colors.items()]
fig.legend(handles=rep_handles, loc="upper center", bbox_to_anchor=(0.56, 0.99), ncol=2, frameon=False)
handles = [
    Line2D([], [], color="#333333", ls=style, lw=1.65, label=label)
    for condition, (label, style) in conditions.items()
    if condition != "unedited"
]
handles.append(Line2D([], [], color="#555555", ls=conditions["unedited"][1], lw=1.25, label="Original"))
fig.legend(
    handles=handles,
    loc="lower center",
    bbox_to_anchor=(0.56, 0.005),
    ncol=2,
    frameon=False,
    fontsize=8,
    handlelength=3.8,
    columnspacing=1.7,
)
fig.subplots_adjust(left=0.145, right=0.98, bottom=0.29, top=0.83)

os.makedirs("../figures", exist_ok=True)
plt.savefig("../figures/S9E_swap_flip_combined.svg", bbox_inches="tight")
plt.show()
