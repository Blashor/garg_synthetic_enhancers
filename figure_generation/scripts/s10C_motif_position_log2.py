import re
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import Normalize

plt.rcParams["svg.fonttype"] = "none"

NAME_RE = re.compile(r"^(?P<rep>line256rep\d+)_" r"(?P<motif>.+)_" r"(?P<original>-?\d+)_" r"(?P<slide>-?\d+)$")


SELECTED_MOTIFS = {
    "line256rep3": (
        ("NANOG", 105, "OSN1"),
        ("NANOG", 389, "OSN2"),
        ("SP3", 429, "SP3"),
        ("MYOG", 907, "MYOG"),
        ("RFX3", 927, "RFX3"),
    ),
    "line256rep6": (
        ("NANOG", 122, "OSN1"),
        ("NANOG", 613, "OSN2"),
        ("NANOG", 945, "OSN3"),
        ("ZIC3", 660, "Zic3"),
    ),
}


data = {}
with open("../data/INSIDE_motifSlide.out") as file:
    for line in file:
        cell = line.split()
        name = next((s for s in cell if s.startswith("line256rep")), "")
        match = NAME_RE.match(name)
        if not match:
            continue
        rep, motif, original, position = match.groups()
        if rep not in SELECTED_MOTIFS:
            continue
        try:
            score = float(cell[-1])
        except ValueError:
            continue
        key = (rep, motif, int(original))
        data.setdefault(key, {}).setdefault(int(position), []).append(score)

for rep, motifs in SELECTED_MOTIFS.items():
    rows = {}
    labels = []
    for motif, original, label in motifs:
        (key,) = [k for k in data if k[0] == rep and k[2] == original and re.split(r"[_.-]", k[1].upper())[0] == motif]
        scores = {p: np.mean(values) for p, values in data[key].items()}
        baseline = scores[original]
        with np.errstate(invalid="raise", divide="raise"):
            ref = np.log2(baseline)
            rows[motif, original] = {p: np.log2(s) - ref if s else -np.inf for p, s in scores.items()}
        labels.append(label)

    row_labels = list(rows)
    positions = sorted({p for scores in rows.values() for p in scores})
    first, last = positions[0], positions[-1]
    matrix = np.full((len(row_labels), last - first + 1), np.nan)
    for i, row in enumerate(row_labels):
        for position, value in rows[row].items():
            matrix[i, position - first] = value

    limit = 2
    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad("#ededed")
    fig, ax = plt.subplots(figsize=(9.0, 1.45 + 0.43 * len(row_labels)), constrained_layout=True)
    display_matrix = np.ma.masked_invalid(np.clip(matrix, -limit, limit))
    image = ax.imshow(
        display_matrix,
        aspect="auto",
        interpolation="nearest",
        cmap=cmap,
        norm=Normalize(vmin=-limit, vmax=limit, clip=True),
        extent=(first - 0.5, last + 0.5, len(row_labels) - 0.5, -0.5),
    )
    ax.set_title(f"Rep{rep.removeprefix('line256rep')}", fontsize=11)
    ax.set_xlabel("Position (bp)", fontsize=9)
    ax.set_ylabel("Motif", fontsize=9)
    ax.set_yticks(range(len(row_labels)), labels, fontsize=9)
    ticks = sorted({first, last} | set(range(((first + 99) // 100) * 100, last + 1, 100)))
    ax.set_xticks(ticks)
    ax.tick_params(axis="x", labelsize=8)
    for i, row in enumerate(row_labels):
        original = row[1]
        ax.add_patch(
            plt.Rectangle((original - 0.5, i - 0.5), 1, 1, fill=False, linewidth=0.8, linestyle="--", edgecolor="black")
        )
    cbar = fig.colorbar(image, ax=ax, fraction=0.035, pad=0.025)
    cbar.set_ticks([-2, -1, 0, 1, 2])
    cbar.ax.tick_params(labelsize=8)
    cbar.set_label("Log2 fold change", fontsize=9)
    fig.savefig(f"../figures/S10C_{rep}_log2.svg", bbox_inches="tight", pad_inches=0.03)
    plt.close(fig)
