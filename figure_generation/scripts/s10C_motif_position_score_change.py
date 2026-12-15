# scores minus original-position score; x is actual position

import re
import os

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import TwoSlopeNorm

input_file = "../data/INSIDE_motifSlide.out"
output_dir = "../figures"
annotate = False
shared_scale = False
show = True

name_re = re.compile(r"^(?P<rep>line256rep\d+)_" r"(?P<motif>.+)_" r"(?P<original>-?\d+)_" r"(?P<slide>-?\d+)$")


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


def subtract_row_baselines(data):
    normalized = {}
    missing_baselines = []

    for rep, rows in data.items():
        normalized[rep] = {}

        for row_label, position_scores in rows.items():
            original_position = get_original_position(row_label)

            if original_position not in position_scores:
                missing_baselines.append((rep, row_label, original_position))
                continue

            baseline_score = position_scores[original_position]

            normalized[rep][row_label] = {
                slide_position: score - baseline_score for slide_position, score in position_scores.items()
            }

    return normalized, missing_baselines


def symmetric_limit(rows):
    values = [
        abs(value) for position_scores in rows.values() for value in position_scores.values() if np.isfinite(value)
    ]

    if not values:
        return 1.0

    limit = max(values)
    return limit if limit > 0 else 1.0


def make_heatmap(
    rep,
    rows,
    output_dir,
    annotate,
    show,
    shared_limit,
):
    row_labels = sorted(rows, key=natural_key)

    slide_positions = sorted({position for position_scores in rows.values() for position in position_scores})

    matrix = np.full(
        (len(row_labels), len(slide_positions)),
        np.nan,
        dtype=float,
    )

    row_index = {row_label: row_number for row_number, row_label in enumerate(row_labels)}
    column_index = {position: column_number for column_number, position in enumerate(slide_positions)}

    for row_label, position_scores in rows.items():
        for slide_position, value in position_scores.items():
            matrix[
                row_index[row_label],
                column_index[slide_position],
            ] = value

    masked = np.ma.masked_invalid(matrix)

    limit = shared_limit if shared_limit is not None else symmetric_limit(rows)

    norm = TwoSlopeNorm(
        vmin=-limit,
        vcenter=0.0,
        vmax=limit,
    )

    figure_width = max(
        5.5,
        0.26 * len(slide_positions) + 2.8,
    )
    figure_height = max(
        2.8,
        0.22 * len(row_labels) + 1.6,
    )

    fig, ax = plt.subplots(
        figsize=(figure_width, figure_height),
        constrained_layout=True,
    )

    image = ax.imshow(
        masked,
        aspect="auto",
        interpolation="nearest",
        norm=norm,
        cmap="RdBu_r",
    )

    ax.set_title(
        f"{rep}: score change from each motif's original position",
        fontsize=10,
        pad=4,
    )
    ax.set_xlabel(
        "Actual slide position",
        fontsize=8,
        labelpad=3,
    )
    ax.set_ylabel(
        "Motif_original position",
        fontsize=8,
        labelpad=3,
    )

    ax.set_xticks(np.arange(len(slide_positions)))
    ax.set_xticklabels(
        slide_positions,
        fontsize=6,
    )

    ax.set_yticks(np.arange(len(row_labels)))
    ax.set_yticklabels(
        row_labels,
        fontsize=6,
    )

    ax.tick_params(
        axis="both",
        length=2,
        pad=1,
    )

    if len(slide_positions) > 18:
        plt.setp(
            ax.get_xticklabels(),
            rotation=90,
            ha="center",
        )
    elif len(slide_positions) > 10:
        plt.setp(
            ax.get_xticklabels(),
            rotation=45,
            ha="right",
        )

    for row_number, row_label in enumerate(row_labels):
        original_position = get_original_position(row_label)

        if original_position in column_index:
            column_number = column_index[original_position]

            rectangle = plt.Rectangle(
                (column_number - 0.5, row_number - 0.5),
                1,
                1,
                fill=False,
                linewidth=0.8,
                linestyle="--",
            )
            ax.add_patch(rectangle)

    colorbar = fig.colorbar(
        image,
        ax=ax,
        fraction=0.03,
        pad=0.015,
    )
    colorbar.set_label(
        "Score minus original-position score",
        fontsize=7,
    )
    colorbar.ax.tick_params(labelsize=6)

    if annotate:
        annotation_size = 5 if len(slide_positions) <= 20 else 4

        for row_number in range(matrix.shape[0]):
            for column_number in range(matrix.shape[1]):
                value = matrix[row_number, column_number]

                if np.isfinite(value):
                    ax.text(
                        column_number,
                        row_number,
                        f"{value:.1f}",
                        ha="center",
                        va="center",
                        fontsize=annotation_size,
                    )

    png_path = f"{output_dir}/{rep}_baseline_subtracted_actual_position_heatmap.png"
    svg_path = f"{output_dir}/{rep}_baseline_subtracted_actual_position_heatmap.svg"
    plt.show()
    fig.savefig(
        png_path,
        dpi=300,
        bbox_inches="tight",
        pad_inches=0.02,
    )
    fig.savefig(
        svg_path,
        bbox_inches="tight",
        pad_inches=0.02,
    )

    if show:
        plt.show()

    plt.close(fig)

    return png_path, svg_path, len(row_labels), len(slide_positions)


def main():
    data = parse_file(input_file)
    normalized_data, missing_baselines = subtract_row_baselines(data)
    normalized_data = {rep: rows for rep, rows in normalized_data.items() if rows}
    if not normalized_data:
        raise ValueError("no original-position scores")
    if missing_baselines:
        print(missing_baselines)
    os.makedirs(output_dir, exist_ok=True)
    shared_limit = None
    if shared_scale:
        all_rows = {}
        for rep in normalized_data:
            for row in normalized_data[rep]:
                all_rows[f"{rep}:{row}"] = normalized_data[rep][row]
        shared_limit = symmetric_limit(all_rows)
    for rep in sorted(normalized_data, key=natural_key):
        make_heatmap(rep, normalized_data[rep], output_dir, annotate, show, shared_limit)


main()
