#!/usr/bin/env python3
import os
import math
import subprocess
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection, LineCollection
from matplotlib.colors import PowerNorm
from matplotlib.font_manager import fontManager
from matplotlib.patches import Rectangle

hic_file = "../data/4DNFI6HG4GP3.hic"
fire_file = "../data/bin128f_fire_mm10.short"
fire_bb = "../data/fire_bb"
experimental_bw = "../data/bin128_fire_max.bw"
predicted_bw = "../data/4_3_predict.h5.bw"
outdir = "../figures"
panels = {"Klf4": "S5C", "Prdm11": "S5D", "Sox2": "2D+S5E"}

hic_resolution = 1000
hic_percentile = 85
fire_gamma = 0.4
hic_norm = "NONE"
prediction_label = "Predicted Odds Ratio"
loci = [
    ("Klf4", "chr4:55440999-55468000"),
    ("Prdm11", "chr2:93048999-93079000"),
    ("Sox2", "chr3:34747999-34762000"),
]  # chr3:34,748,000-34,762,000
plt.rcParams.update({"font.family": "DejaVu Sans", "svg.fonttype": "none"})


def region_coords(region):
    chrom, span = region.split(":")
    start, end = map(int, span.split("-"))
    return chrom, start, end


def short_to_small(filename, regions, resolution=128):
    windows = [region_coords(region) for region in regions]
    matrices, counts = [], []
    for chrom, start, end in windows:
        n = math.ceil((end - start) / resolution)
        matrices.append(np.zeros((n, n)))
        counts.append(np.zeros((n, n)))
    with open(filename) as file:
        for line in file:
            if not line.strip() or line.startswith("#"):
                continue
            cell = line.split()
            for k, (chrom, start, end) in enumerate(windows):
                if cell[1] != chrom or cell[5] != chrom:
                    continue
                a, b, value = int(cell[2]), int(cell[6]), float(cell[8])
                if start <= a < end and start <= b < end:
                    if not np.isfinite(value) or value < 0:
                        raise ValueError("Invalid short-file value")
                    i, j = sorted(((a - start) // resolution, (b - start) // resolution))
                    matrices[k][i, j] += value
                    counts[k][i, j] += 1
    for matrix, count in zip(matrices, counts):
        np.divide(matrix, count, out=matrix, where=count > 0)
    return matrices


def read_microc(hic, region):
    chrom, start, end = region_coords(region)
    chromosomes = {c.name for c in hic.getChromosomes()}
    chrom = chrom if chrom in chromosomes else chrom.removeprefix("chr")
    origin = start // hic_resolution * hic_resolution
    stop = math.ceil(end / hic_resolution) * hic_resolution
    matrix = np.zeros(((stop - origin) // hic_resolution,) * 2)
    data = hic.getMatrixZoomData(chrom, chrom, "observed", hic_norm, "BP", hic_resolution)
    for record in data.getRecords(origin, stop - 1, origin, stop - 1):
        i, j = sorted(((record.binX - origin) // hic_resolution, (record.binY - origin) // hic_resolution))
        if 0 <= i < len(matrix) and 0 <= j < len(matrix) and np.isfinite(record.counts):
            matrix[i, j] = record.counts
    if not np.any(matrix > 0):
        raise ValueError(f"No Micro-C data: {region}")
    return matrix, origin


def read_bigwig(filename, region):
    import pyBigWig

    chrom, start, end = region_coords(region)
    with pyBigWig.open(filename) as bw:
        chrom = chrom if chrom in bw.chroms() else chrom.removeprefix("chr")
        records = list(bw.intervals(chrom, start, end) or [])
    if not records:
        raise ValueError(f"No bigWig data: {filename}, {region}")
    for i, (a, b, value) in enumerate(records):
        if a % 128 or b % 128 or a >= b or not np.isfinite(value):
            raise ValueError(f"Invalid 128-bp interval: {filename}, {a}-{b}")
        if i and a < records[i - 1][1]:
            raise ValueError(f"Overlapping bigWig intervals: {filename}")
    return records


def triangle_max(matrix, percentile=100):
    values = matrix[np.triu(np.isfinite(matrix) & (matrix > 0))]
    return max(1, math.ceil(float(np.percentile(values, percentile)))) if len(values) else 1


def short_to_fire_triangle(ax, matrix, region, resolution, maximum, origin=None, gamma=1):
    chrom, start, end = region_coords(region)
    edge = (start if origin is None else origin) + np.arange(len(matrix) + 1) * resolution
    if origin is None:
        edge = np.minimum(edge, end)
    (background,) = ax.fill(
        [start, (start + end) / 2, end], [0, (end - start) / 2, 0], color=plt.get_cmap("Reds")(0), lw=0
    )
    vertices, values = [], []
    for i in range(len(matrix)):
        for j in range(i, len(matrix)):
            if not np.isfinite(matrix[i, j]) or matrix[i, j] <= 0:
                continue
            corners = [(edge[i], edge[j]), (edge[i + 1], edge[j]), (edge[i + 1], edge[j + 1]), (edge[i], edge[j + 1])]
            vertices.append([((a + b) / 2, (b - a) / 2) for a, b in corners])
            values.append(matrix[i, j])
    image = PolyCollection(
        vertices,
        array=np.array(values),
        cmap="Reds",
        norm=PowerNorm(gamma=gamma, vmin=0, vmax=maximum),
        edgecolors="none",
    )
    ax.add_collection(image)
    image.set_clip_path(background)
    ax.set(xlim=(start, end), ylim=(0, (end - start) / 2))
    ax.axis("off")
    return image


def bed_rows(filename):
    with open(filename) as file:
        for line in file:
            if line.strip() and not line.startswith(("#", "track", "browser")):
                yield line.rstrip().split("\t")


def read_fibers(name, region):
    chrom, start, end = region_coords(region)
    cache = "../data/extracted_FIRE"
    os.makedirs(cache, exist_ok=True)
    files = []
    for track in ["fire-fibers", "fire-fiber-decorators", "FDR-FIRE-peaks"]:
        path = os.path.join(cache, f"{name}.{track}.bed")
        subprocess.run(
            ["bigBedToBed", f"{fire_bb}/{track}.bb", path, f"-chrom={chrom}", f"-start={start}", f"-end={end}"],
            check=True,
        )
        files.append(path)
    fibers, targets, names = [], {}, {}
    for cell in bed_rows(files[0]):
        fiber = dict(start=int(cell[1]), end=int(cell[2]), name=cell[3], blocks=[])
        fibers.append(fiber)
        target = f"{cell[0]}:{cell[1]}-{cell[2]}:{cell[3]}"
        targets.setdefault(target, []).append(fiber)
        names.setdefault(cell[3], []).append(fiber)
    colors = ["139,0,0", "175,0,0", "200,0,0", "225,0,0", "255,0,0", "255,140,0"]
    for cell in bed_rows(files[1]):
        if cell[3].upper() != "FIRE" or ",".join(cell[8].split(",")[:3]) not in colors:
            continue
        parents = next((targets[t] for t in cell[12:] if t in targets), None)
        if parents is None:
            parents = next((names[t] for t in cell[12:] if t in names and len(names[t]) == 1), None)
        if parents is None:
            raise ValueError("Unmatched FIRE decorator")
        sizes = [int(v) for v in cell[10].rstrip(",").split(",")]
        offsets = [int(v) for v in cell[11].rstrip(",").split(",")]
        if len(sizes) != int(cell[9]) or len(offsets) != len(sizes):
            raise ValueError("Invalid FIRE blocks")
        blocks = [(int(cell[1]) + off, int(cell[1]) + off + size) for off, size in zip(offsets, sizes) if size > 0]
        for fiber in parents:
            if any(a < fiber["start"] or b > fiber["end"] for a, b in blocks):
                raise ValueError("FIRE block outside fiber")
            fiber["blocks"].extend(blocks)
    peaks = [(int(c[1]), int(c[2])) for c in bed_rows(files[2])]
    return fibers, peaks


def plot_locus(region, fire, microc, origin, fibers, peaks, experimental, predicted, output):
    chrom, start, end = region_coords(region)
    ends = []
    for fiber in sorted(fibers, key=lambda f: (max(start, f["start"]), -min(end, f["end"]), f["name"])):
        a, b = max(start, fiber["start"]), min(end, fiber["end"])
        row = next((i for i, right in enumerate(ends) if right + 120 <= a), len(ends))
        if row == len(ends):
            ends.append(b)
        else:
            ends[row] = b
        fiber["row"] = row
    width = 2005
    plot_left = 425
    height = 1577 + max(1, len(ends)) * 18
    fig = plt.figure(figsize=(width / 100, height / 100), facecolor="white")

    def axis(top, size):
        ax = fig.add_axes([plot_left / width, 1 - (top + size) / height, 1300 / width, size / height])
        ax.set_xlim(start, end)
        ax.axis("off")
        return ax

    # contact maps
    for title, matrix, resolution, maximum, matrix_origin, gamma, top, bar_top, bar_title in [
        ("Micro-C", microc, hic_resolution, triangle_max(microc, hic_percentile), origin, 1, 36, 180, "Contacts"),
        ("Fiber-seq", fire, 128, triangle_max(fire), None, fire_gamma, 636, 780, "Co-accessibility"),
    ]:
        fig.text(12/width, 1-(top+29)/height, title, fontsize=25*0.72, va="baseline")
        image = short_to_fire_triangle(
            axis(top, 550), matrix, region, resolution, maximum, matrix_origin, gamma
        )
        ax = fig.add_axes([1780/width, 1-(bar_top+250)/height, 18/width, 250/height])
        extend = "max" if np.any(image.get_array() > image.norm.vmax) else "neither"
        ticks = [0, image.norm.vmax]
        if image.norm.gamma != 1:
            ticks = sorted(set(ticks + [round(float(image.norm.inverse(0.5)))]))
        bar = fig.colorbar(image, cax=ax, extend=extend, ticks=ticks, format="%.0f")
        bar.ax.tick_params(labelsize=12.96, width=0.75, length=3)
        bar.set_label(bar_title, fontsize=14.4, labelpad=9)
        bar.outline.set_linewidth(0.75)

    fig.text(plot_left/width, 1-1260/height, f'Chr {chrom.removeprefix("chr")}: {start+1:,} - {end:,}',
             fontsize=29*0.72, va="baseline")
    ax = axis(1200, 25)
    ax.plot([start, end], [0, 0], color="#555555", lw=1)
    step = 5000 if end - start <= 20000 else 10000
    for p in range(math.ceil(start / step) * step, end, step):
        ax.text(p, 0.25, f"{p//1000:,} kb", ha="center", fontsize=17.28)
    ax.set_ylim(-0.2, 1)
    fig.text(12/width, 1-1320/height, "FIRE", fontsize=25*0.72, va="baseline")
    ax = axis(1300, 24)
    ax.set_ylim(0, 1)
    for a, b in peaks:
        ax.add_patch(Rectangle((max(a, start), 0.2), min(b, end) - max(a, start), 0.46, color="#14141e", lw=0))
    available_fonts = {font.name for font in fontManager.ttflist}
    track_font = next(font for font in ["Arial", "Liberation Sans", "DejaVu Sans"] if font in available_fonts)
    track_fontsize = 21 if track_font == "DejaVu Sans" else 23
    for records, top, title, color in [
        (experimental, 1348, "Experimental Odds Ratio", "#660914"),
        (predicted, 1404, prediction_label, "#b27c83"),
    ]:
        fig.text(
            12 / width, 1 - (top + 24.5) / height, title, fontsize=track_fontsize, fontfamily=track_font, va="center"
        )
        ax = axis(top, 49)
        ax.axis("on")
        values = [v for a, b, v in records]
        low, high = math.floor(min(0, min(values))), math.ceil(max(0, max(values)))
        if high <= low:
            high = low + 1
        ax.set_ylim(low, high)
        ticks = sorted(set([low, 0, high]))
        ax.set_yticks(ticks, [f"{v:,}" for v in ticks])
        ax.set_xticks([])
        ax.tick_params(axis="y", labelsize=14.4, width=0.5, length=2, pad=1)
        ax.spines[["top", "right", "bottom"]].set_visible(False)
        ax.spines["left"].set_position(("outward", 4))
        ax.spines["left"].set_linewidth(0.5)
        for value, tick in zip(ticks, ax.get_yticklabels()):
            tick.set_fontfamily(track_font)
            if value == high:
                tick.set_va("top")
            elif value == low:
                tick.set_va("bottom")
        ax.axhline(0, color="#d6d6d6", lw=0.4, zorder=0)
        vertices = [[(max(a, start), 0), (max(a, start), v), (min(b, end), v), (min(b, end), 0)] for a, b, v in records]
        ax.add_collection(PolyCollection(vertices, facecolors=color, edgecolors="none"))
    fig.text(12/width, 1-1509/height, "Fibers", fontsize=25*0.72, va="baseline")
    ax = axis(1497, max(1, len(ends)) * 18)
    ax.set_ylim(max(1, len(ends)) - 0.5, -0.5)
    lines, blocks = [], []
    for fiber in fibers:
        y = fiber["row"]
        lines.append([(max(start, fiber["start"]), y), (min(end, fiber["end"]), y)])
        for a, b in sorted(set(fiber["blocks"])):
            a, b = max(a, start), min(b, end)
            if a < b:
                blocks.append([(a, y - 0.22), (b, y - 0.22), (b, y + 0.22), (a, y + 0.22)])
    ax.add_collection(LineCollection(lines, colors="#14141e", linewidths=0.65))
    ax.add_collection(PolyCollection(blocks, facecolors="#14141e", edgecolors="none"))
    fig.savefig(output, format="svg", metadata={"Date": None})
    plt.close(fig)


if __name__ == "__main__":
    import hicstraw

    hic = hicstraw.HiCFile(hic_file)
    if hic_resolution not in hic.getResolutions():
        raise ValueError(f"Micro-C resolutions: {hic.getResolutions()}")
    regions = [region for name, region in loci]
    fire = short_to_small(fire_file, regions)
    for k, (name, region) in enumerate(loci):
        if not np.any(fire[k] > 0):
            raise ValueError(f"No Fiber-seq triangle data: {region}")
        microc, origin = read_microc(hic, region)
        fibers, peaks = read_fibers(name, region)
        experimental = read_bigwig(experimental_bw, region)
        predicted = read_bigwig(predicted_bw, region)
        output = os.path.join(outdir, f"{panels[name]}_{name}_microC_FIRE.svg")
        plot_locus(region, fire[k], microc, origin, fibers, peaks, experimental, predicted, output)
