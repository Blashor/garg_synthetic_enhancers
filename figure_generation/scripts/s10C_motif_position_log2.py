# log2(new / original), use only if input scores are not already logged

import csv
import re
import os

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import Normalize

plt.rcParams["svg.fonttype"] = "none"

input_file = "../data/INSIDE_motifSlide.out"
output_dir = "../figures"
metric = "log2"
annotate = False
show = True

name_re = re.compile(r"^(?P<rep>line256rep\d+)_" r"(?P<motif>.+)_" r"(?P<original>-?\d+)_" r"(?P<slide>-?\d+)$")

selected_motifs = {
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


def select_rows(data):
    selected = {}
    for rep, motifs in selected_motifs.items():
        selected[rep] = {}
        for motif, position, label in motifs:
            matches = [
                row
                for row in data.get(rep, {})
                if get_original_position(row) == position
                and re.split(r"[_.-]", row.rsplit("_", 1)[0].upper())[0] == motif
            ]
            (row,) = matches
            selected[rep][row] = data[rep][row]
    return selected


def row_display_label(rep, row_label):
    position = get_original_position(row_label)
    return next(label for motif, pos, label in selected_motifs[rep] if pos == position)


def natural_key(text):
    return [int(part) if part.isdigit() else part.lower() for part in re.split(r"(\d+)", text)]


def parse_file(path):
    data = {}
    with open(path) as file:
        for line in file:
            cell = line.split()
            for name in cell:
                if name.startswith("line256rep"):
                    break
            else:
                continue
            match = name_re.match(name)
            if match:
                try:
                    score = float(cell[-1])
                except ValueError:
                    continue
                rep, motif, original, slide = match.groups()
                row = f"{motif}_{int(original)}"
                if rep not in data:
                    data[rep] = {}
                if row not in data[rep]:
                    data[rep][row] = {}
                pos = int(slide)
                if pos not in data[rep][row]:
                    data[rep][row][pos] = []
                data[rep][row][pos].append(score)

    for rep in data:
        for row in data[rep]:
            for pos, scores in data[rep][row].items():
                data[rep][row][pos] = float(np.mean(scores))
    return data


def get_original_position(row_label):
    return int(row_label.rsplit("_", 1)[1])


def normalize_rows(data, metric="log2"):
    normalized = {}
    for rep, rows in data.items():
        normalized[rep] = {}
        for row_label, position_scores in rows.items():
            original_position = get_original_position(row_label)
            baseline = position_scores[original_position]
            scores = np.array(list(position_scores.values()))
            if baseline <= 0 or not np.isfinite(scores).all() or min(scores) < 0:
                raise ValueError(row_label)
            if metric == "log2":
                normalized[rep][row_label] = {
                    position: float(np.log2(score) - np.log2(baseline)) if score > 0 else -np.inf
                    for position, score in position_scores.items()
                }
            elif metric == "percent":
                normalized[rep][row_label] = {
                    position: 100.0 * (baseline - score) / baseline for position, score in position_scores.items()
                }
            else:
                raise ValueError(metric)
    return normalized


def write_values(raw_data, normalized_data, path, metric="log2"):
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            (
                "replicate",
                "motif",
                "source_row",
                "original_position",
                "slide_position",
                "original_score",
                "score",
                "log2_fold_change" if metric == "log2" else "percent_loss",
            )
        )
        for rep, rows in normalized_data.items():
            for row, positions in rows.items():
                original = get_original_position(row)
                baseline = raw_data[rep][row][original]
                for position, value in sorted(positions.items()):
                    writer.writerow(
                        (
                            rep,
                            row_display_label(rep, row),
                            row,
                            original,
                            position,
                            baseline,
                            raw_data[rep][row][position],
                            value,
                        )
                    )


def make_heatmap(rep, rows, output_dir, annotate=False, show=False, metric="log2"):
    row_labels = list(rows)
    positions = sorted({p for scores in rows.values() for p in scores})
    first, last = positions[0], positions[-1]
    matrix = np.full((len(row_labels), last - first + 1), np.nan)
    for i, row in enumerate(row_labels):
        for position, value in rows[row].items():
            matrix[i, position - first] = value

    log2_mode = metric == "log2"
    limit = 2 if log2_mode else 100
    cmap = plt.get_cmap("RdBu_r" if log2_mode else "RdBu").copy()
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
    ax.set_title(f"Rep{rep.removeprefix("line256rep")}", fontsize=11)
    ax.set_xlabel("Position (bp)", fontsize=9)
    ax.set_ylabel("Motif", fontsize=9)
    ax.set_yticks(range(len(row_labels)), [row_display_label(rep, row) for row in row_labels], fontsize=9)
    ticks = sorted({first, last} | set(range(((first + 99) // 100) * 100, last + 1, 100)))
    ax.set_xticks(ticks)
    ax.tick_params(axis="x", labelsize=8)
    for i, row in enumerate(row_labels):
        original = get_original_position(row)
        ax.add_patch(
            plt.Rectangle(
                (original - 0.5, i - 0.5), 1, 1, fill=False, linewidth=0.8, linestyle="--", edgecolor="black"
            )
        )
    cbar = fig.colorbar(image, ax=ax, fraction=0.035, pad=0.025)
    if log2_mode:
        cbar.set_ticks([-2, -1, 0, 1, 2])
    else:
        cbar.set_ticks([-100, -50, 0, 50, 100], labels=["100% gain", "50% gain", "0%", "50% loss", "100% loss"])
        cbar.ax.invert_yaxis()
    cbar.ax.tick_params(labelsize=8)
    cbar.set_label("Log2 fold change" if log2_mode else "Change from original-position score", fontsize=9)
    if annotate:
        for i, row in enumerate(row_labels):
            for position, value in rows[row].items():
                ax.text(
                    position,
                    i,
                    (f"{value:.2f}" if log2_mode else f"{value:.0f}%"),
                    ha="center",
                    va="center",
                    fontsize=6,
                )
    suffix = "log2_fold_change" if log2_mode else "percent_change"
    png_path = f"{output_dir}/{rep}_{suffix}_actual_position_heatmap.png"
    svg_path = f"{output_dir}/{rep}_{suffix}_actual_position_heatmap.svg"
    fig.savefig(png_path, dpi=300, bbox_inches="tight", pad_inches=0.03)
    fig.savefig(svg_path, bbox_inches="tight", pad_inches=0.03)
    if show:
        plt.show()
    plt.close(fig)
    return png_path, svg_path, len(row_labels), len(positions)


def main():
    data = parse_file(input_file)
    averaged = select_rows(data)
    normalized = normalize_rows(averaged, metric)
    os.makedirs(output_dir, exist_ok=True)
    suffix = "log2_fold_change" if metric == "log2" else "percent_change"
    write_values(averaged, normalized, f"{output_dir}/selected_motif_{suffix}.tsv", metric)
    for rep in normalized:
        make_heatmap(rep, normalized[rep], output_dir, annotate, show, metric)


main()
