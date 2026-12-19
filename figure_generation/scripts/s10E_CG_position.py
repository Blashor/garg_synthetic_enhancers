import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import INSIDE_1000_enhs
import random
from scipy.ndimage import gaussian_filter1d


# =========================
# STYLE
# =========================
def set_style():
    ax = plt.gca()
    ax.spines[["right", "top"]].set_visible(False)
    ax.spines["bottom"].set_linewidth(1.5)
    ax.spines["left"].set_linewidth(1.5)
    ax.tick_params(axis="both", width=2)


# =========================
# SETTINGS
# =========================
inside_path = "../data/INSIDE_jun13.txt"

n_enhs = 40
n_gens = 300
seq_len = 512

selected_gens = [0, 50, 100, 150, 299]

dinuc_sets = {
    "CG": {"CG"},
    "GC": {"GC"},
    "CC": {"CC"},
    "GG": {"GG"},
}

normalize = True  # True = frequency per sequence, False = raw count


# =========================
# LOAD SEQUENCES
# enh_strings[enh_num][gen_num][0/1]
# =========================
enh_strings = np.zeros([n_enhs, n_gens, 2]).tolist()

with open(inside_path) as file:
    for line in file:
        if "Gen:" not in line:
            continue
        cell = line.rstrip("\n").split("\t")

        enh_num = int(cell[1].split("rep")[1]) - 1
        gen_num = int(cell[0].split(": ")[-1]) - 1

        if gen_num < n_gens:
            e1 = cell[2][:512]
            e2 = cell[2][512:]

            enh_strings[enh_num][gen_num][0] = e1
            enh_strings[enh_num][gen_num][1] = e2


# =========================
# COUNT POSITIONAL DINUCS
# counts[name][gen] = np array of length 511
# =========================
counts = {name: {gen: np.zeros(seq_len - 1, dtype=np.int64) for gen in selected_gens} for name in dinuc_sets}

totals = {gen: 0 for gen in selected_gens}

for gen in selected_gens:
    for e in enh_strings:
        seq_1 = e[gen][0]
        seq_2 = e[gen][1]

        for seq in [seq_1, seq_2]:
            if seq == 0:
                continue

            seq = seq.upper()

            if len(seq) != seq_len:
                continue

            totals[gen] += 1

            for i in range(seq_len - 1):
                dinuc = seq[i : i + 2]

                for name, dinucs in dinuc_sets.items():
                    if dinuc in dinucs:
                        counts[name][gen][i] += 1


# =========================
# PLOT 2x2 SUBFIGURES
# =========================
fig, axes = plt.subplots(4, 1, figsize=(12, 8), sharex=True, sharey=True)

axes = axes.flatten()

for ax, name in zip(axes, dinuc_sets):
    # style
    ax.spines[["right", "top"]].set_visible(False)
    ax.spines["bottom"].set_linewidth(1.5)
    ax.spines["left"].set_linewidth(1.5)
    ax.tick_params(axis="both", width=2)

    # plot selected generations
    for gen in selected_gens:
        y = counts[name][gen].astype(float)
        y0 = counts[name][0].astype(float)
        if normalize:
            y = y / totals[gen]
            y0 = y0 / totals[0]
        y = gaussian_filter1d(y, sigma=2)
        y0 = gaussian_filter1d(y0, sigma=2)
        ax.plot(np.arange(seq_len - 1), y - y0, linewidth=2, label=f"Gen {gen}", alpha=(gen + 50) / 350, color="black")

    ax.set_title(name, fontsize=14)
    ax.set_xlabel("Position")
    ax.set_ylabel("Frequency" if normalize else "Count")

# one shared legend
handles, labels = axes[0].get_legend_handles_labels()

fig.legend(handles, labels, loc="upper center", ncol=len(selected_gens), frameon=False, bbox_to_anchor=(0.5, 1.02))

plt.tight_layout()
plt.savefig("../figures/S10E_CG_position.svg")
plt.show()
