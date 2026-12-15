import math
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

INSIDE_file = "../data/INSIDE_orientation.out"

gen_add = 0

score_dict = {}

with open(INSIDE_file) as file:
    for line in file:
        line = line.strip()

        if "NEW_FILE" in line:
            gen_add += 1
            continue

        if "Gen:" not in line:
            continue

        cell = line.split("\t")

        gen = int(cell[0].split("Gen:")[-1]) + gen_add
        sample = cell[1]
        score = math.sqrt(float(cell[3]))

        if sample not in score_dict:
            score_dict[sample] = {}

        if gen not in score_dict[sample]:
            score_dict[sample][gen] = []

        score_dict[sample][gen].append(score)

display_score = {}

for sample in score_dict:
    gens = sorted(score_dict[sample])
    display_score[sample] = [np.mean(score_dict[sample][gen]) for gen in gens]


def set_style(ax):
    ax.spines[["right", "top"]].set_visible(False)
    ax.spines["bottom"].set_linewidth(1.5)
    ax.spines["left"].set_linewidth(1.5)
    ax.tick_params(axis="both", width=1.5, length=4, labelsize=9)


rep_colors = {
    "line256rep6": "#c03830",
    "line256rep28": "#9cd7a4",
    "line256rep3": "#7192BE",
}

rep_labels = {
    "line256rep6": "Rep 6",
    "line256rep28": "Rep 28",
    "line256rep3": "Rep 3",
}

# markers every 32 generations, offset by 8 generations

change_styles = {
    "leftRC": {
        "linestyle": "-",
        "marker": "<",
        "label": "Left RC",
        "marker_offset": 0,
    },
    "rightRC": {
        "linestyle": "-",
        "marker": ">",
        "label": "Right RC",
        "marker_offset": 8,
    },
    "swap": {
        "linestyle": "-",
        "marker": "x",
        "label": "Swap",
        "marker_offset": 16,
    },
    "bothRC": {
        "linestyle": "-",
        "marker": "D",
        "label": "Both RC",
        "marker_offset": 24,
    },
}

default_style = {
    "linestyle": "-",
    "marker": None,
    "label": "Reference",
    "marker_offset": 0,
}

fig, ax = plt.subplots(figsize=(5, 4))

for sample, scores in display_score.items():
    parts = sample.split("_")
    rep = parts[0]
    change = parts[-1]

    if rep not in rep_colors:
        continue

    style = change_styles.get(change, default_style)

    # stagger markers so symbols do not overlap at the same x-position
    marker_step = 32
    markevery = (style["marker_offset"], marker_step)

    ax.plot(
        range(len(scores)),
        scores,
        color=rep_colors[rep],
        linestyle=style["linestyle"],
        marker=style["marker"],
        linewidth=2,
        markersize=6,
        markeredgewidth=1,
        markevery=markevery,
        alpha=0.75,
        zorder=2,
    )

rep_handles = [
    Line2D([0], [0], color=rep_colors["line256rep6"], linewidth=2.5, linestyle="-", label="Rep 6"),
    Line2D([0], [0], color=rep_colors["line256rep28"], linewidth=2.5, linestyle="-", label="Rep 28"),
    Line2D([0], [0], color=rep_colors["line256rep3"], linewidth=2.5, linestyle="-", label="Rep 3"),
]

rep_legend = ax.legend(
    handles=rep_handles,
    title="Replicate",
    loc="upper left",
    bbox_to_anchor=(0.00, 1.00),
    frameon=False,
    fontsize=8,
    title_fontsize=8,
    handlelength=2.4,
    handletextpad=0.5,
    labelspacing=0.25,
    borderaxespad=0.2,
)

ax.add_artist(rep_legend)


change_handles = [
    Line2D(
        [0],
        [0],
        color="black",
        linewidth=2,
        linestyle="-",
        marker="<",
        markersize=6,
        label="Left RC",
    ),
    Line2D(
        [0],
        [0],
        color="black",
        linewidth=2,
        linestyle="-",
        marker=">",
        markersize=6,
        label="Right RC",
    ),
    Line2D(
        [0],
        [0],
        color="black",
        linewidth=2,
        linestyle="-",
        marker="x",
        markersize=6,
        label="Swap",
    ),
    Line2D(
        [0],
        [0],
        color="black",
        linewidth=2,
        linestyle="-",
        marker="D",
        markersize=6,
        label="Both RC",
    ),
]

ax.legend(
    handles=change_handles,
    title="Orientation",
    loc="upper left",
    bbox_to_anchor=(0.23, 1.00),
    frameon=False,
    fontsize=8,
    title_fontsize=8,
    handlelength=2.8,
    handletextpad=0.5,
    labelspacing=0.25,
    borderaxespad=0.2,
)

ax.set_xlabel("Generation", fontsize=10)
ax.set_ylabel("Score", fontsize=10)

set_style(ax)

plt.tight_layout()
plt.savefig("../figures/S9E_flip_swap_predictions.svg")
plt.show()
