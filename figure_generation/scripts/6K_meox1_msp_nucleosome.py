import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import os
import numpy as np

script_dir = os.path.dirname(os.path.abspath(__file__))
directory = os.path.join(script_dir, "../data/meox1/")
output_dir = os.path.join(script_dir, "../figures/")
size_threshold = 150
regions = [(1000, 1319), (1402, 1872)]

filter_entries = [
    "meox_0_mar15.bam.msp.bed",
    "meox_10_mar15.bam.msp.bed",
    "meox_50_mar15.bam.msp.bed",
]


def intersect(region1, region2):
    start1, end1 = region1
    start2, end2 = region2

    start = max(start1, start2)
    end = min(end1, end2)

    if start <= end:
        return (start, end)
    else:
        return None


def set_style(ax):
    # fig = plt.figure(figsize=figsize)
    # ax = fig.add_subplot(111)  # 111 means 1 row, 1 column, 1st subplot
    ax.spines[["right", "top", "bottom"]].set_visible(False)
    # ax.spines["bottom"].set_linewidth(1.5)  # Bottom (x-axis) spine
    ax.spines["left"].set_linewidth(1.5)  # Left (y-axis) spine
    # ax.tick_params(axis="both", width=2)
    ax.tick_params(axis="x", width=0, labelbottom=False)
    ax.tick_params(axis="y", width=2, labelsize=6)


def odds_ratio(f):
    a = b = c = 0
    with open(f) as file:
        for line in file:
            if not line.strip() or line.startswith(("#", "track ", "browser ")):
                continue
            cell = line.rstrip("\r\n").split("\t")
            sizes = cell[10].split(",")
            starts = cell[11].split(",")
            p1intersect = False
            p2intersect = False
            for size, start in zip(sizes, starts):
                if not size or not start:
                    continue
                size = int(size)
                if size > size_threshold:
                    block_start = int(cell[1]) + int(start)
                    block_end = block_start + size
                    p1 = intersect(regions[0], (block_start, block_end))
                    p2 = intersect(regions[1], (block_start, block_end))
                    if p1 is not None:
                        p1intersect = True
                    if p2 is not None:
                        p2intersect = True
            if p1intersect and p2intersect:
                a += 1
            elif p1intersect:
                b += 1
            elif p2intersect:
                c += 1
    return round((2 * a / (b + c)) ** 2, 2) if b + c else float("nan")


def string_diff(a, b):
    diffs = []

    for i in range(len(a)):
        if a[i] != b[i]:
            if a[i] in {"A", "T"}:
                if b[i] in {"G", "C"}:
                    change = (0.13, 0.47, 0.71, 1.0)
                else:
                    change = (0.98, 0.60, 0.60, 1.0)
            elif a[i] in {"G", "C"}:
                if b[i] in {"A", "T"}:
                    change = (0.85, 0.37, 0.01, 1.0)
                else:
                    change = (0.55, 0.75, 0.95, 1.0)

            diffs.append((i, change))

    return diffs


enh_dict = {}
with open(os.path.join(script_dir, "../data/INSIDE_genome_sep12_75gens.txt")) as file:
    for line in file:
        cell = line.split("\t")
        if cell[1] not in enh_dict:
            enh_dict[cell[1]] = {1: "", 10: "", 50: ""}
        if cell[0] == "Gen: 1":
            enh_dict[cell[1]][1] = cell[2]
        if cell[0] == "Gen: 10":
            enh_dict[cell[1]][10] = cell[2]
        if cell[0] == "Gen: 50":
            enh_dict[cell[1]][50] = cell[2]
if "Meox1_rep1" not in enh_dict:
    raise ValueError("Missing Meox1_rep1 in INSIDE_genome_sep12_75gens.txt")
for enh in enh_dict:
    if enh == "Meox1_rep1":
        for gen in (1, 10, 50):
            if not enh_dict[enh][gen]:
                raise ValueError(f"Missing Meox1_rep1 Gen: {gen} in INSIDE_genome_sep12_75gens.txt")
        if len({len(enh_dict[enh][gen]) for gen in (1, 10, 50)}) != 1:
            raise ValueError("Meox1 sequence lengths do not match")
        diff50 = string_diff(enh_dict[enh][1], enh_dict[enh][50])
        diff10 = string_diff(enh_dict[enh][1], enh_dict[enh][10])
        print("Meox1 mutations relative to Gen: 1: G10", len(diff10), "| G50", len(diff50))


#


os.makedirs(output_dir, exist_ok=True)

# MSP
f_n = len(filter_entries)
fig, ax = plt.subplots(2 * f_n, 1, gridspec_kw={"height_ratios": [2, 1] * f_n}, figsize=(4, f_n), sharex=True)
for fei, f in enumerate(filter_entries):
    f_name = f.split(".")[0]
    f = os.path.join(directory, f)
    set_style(ax[2 * fei])
    set_style(ax[2 * fei + 1])
    # get coverage
    fiber5000 = np.ones([5000])
    coverage5000 = np.zeros([5000])

    with open(f) as file:
        for line in file:
            if not line.strip() or line.startswith(("#", "track ", "browser ")):
                continue
            cell = line.rstrip("\r\n").split("\t")
            sizes = cell[10]
            starts = cell[11]
            for i in range(int(cell[1]), int(cell[2])):
                if i < 5000:
                    fiber5000[i - 1] += 1
            for size, start in zip(sizes.split(","), starts.split(",")):
                if not size or not start:
                    continue
                size = int(size)
                start = int(start)

                if size > size_threshold:
                    block_start = start + int(cell[1])
                    block_end = block_start + size
                    for i in range(block_start, block_end):
                        if i < 5000:
                            coverage5000[i - 1] += 1
    coverage5000 = coverage5000 / fiber5000
    ax[2 * fei].set_ylim(0, 1)
    ax[2 * fei].set_yticks([1])
    alpha = 0.5
    if fei == 1:
        alpha = 0.75
    if fei == 2:
        alpha = 1.00
    stat = odds_ratio(f)
    ax[2 * fei].text(1.1, 0, f"{stat}", transform=ax[2 * fei].transAxes, ha="center", va="center", fontsize=8)
    ax[2 * fei].bar(range(5000), coverage5000, width=1.0, color="#B794D6", alpha=alpha)
    ax[2 * fei].set_ylabel(f_name, rotation=0, fontsize="12")
    ax[2 * fei].yaxis.set_label_coords(-0.33, -0.5)
    rect = Rectangle(
        (1000, 0),
        319,
        1000,
        edgecolor="grey",
        facecolor="grey",
        alpha=0.15,
        linewidth=0.05,
    )
    ax[2 * fei].add_patch(rect)
    rect = Rectangle(
        (1402, 0),
        1872 - 1402,
        1000,
        edgecolor="grey",
        facecolor="grey",
        alpha=0.15,
        linewidth=0.05,
    )
    ax[2 * fei].add_patch(rect)
    # get coverage
    fibers = []
    with open(f) as file:
        fi = 0
        for qi, line in enumerate(file):
            if not line.strip() or line.startswith(("#", "track ", "browser ")):
                continue
            cell = line.rstrip("\r\n").split("\t")
            sizes = cell[10].split(",")
            starts = cell[11].split(",")
            fiber_len = int(cell[2]) - int(cell[1])
            if fiber_len < 500:
                continue
            fi += 1
            msp_amt = 0
            for size in sizes:
                if size:
                    msp_amt += int(size)
            fibers.append([msp_amt, (int(cell[1]), fiber_len, sizes, starts)])
        fibers = fibers[:100]
        fibers.sort(key=lambda x: x[0], reverse=False)
        for fi, fiber in enumerate(fibers):
            rect = Rectangle(
                (fiber[1][0], fi),
                fiber[1][1],
                1,
                edgecolor="#f0f0f0",
                facecolor="#f0f0f0",
                alpha=1,
                linewidth=1.00,
            )
            ax[2 * fei + 1].add_patch(rect)
            for size, start in zip(fiber[1][2], fiber[1][3]):
                if not size or not start:
                    continue
                if int(size) > size_threshold:
                    rect = Rectangle(
                        (fiber[1][0] + int(start), fi),
                        int(size),
                        1,
                        edgecolor="#B794D6",
                        facecolor="#B794D6",
                        alpha=1,
                        linewidth=1.5,
                    )
                    ax[2 * fei + 1].add_patch(rect)
    ax[2 * fei + 1].spines["left"].set_linewidth(0)
    ax[2 * fei + 1].set_xlim(1000 - 200, 1872 + 200)

    # Set y-axis ticks to just the maximum
    ax[2 * fei + 1].set_yticks([])
    ax[2 * fei + 1].set_ylim(0, fi)
plt.subplots_adjust(hspace=0.2)
plt.savefig(os.path.join(output_dir, "6K_Meox1_MSP.svg"))
plt.close(fig)


# Nucleosome occupancy
f_n = len(filter_entries)
fig, ax = plt.subplots(2 * f_n, 1, gridspec_kw={"height_ratios": [2, 1] * f_n}, figsize=(4, f_n), sharex=True)
for fei, f in enumerate(filter_entries):
    f_name = f.split(".")[0]
    f = os.path.join(directory, f)
    set_style(ax[2 * fei])
    set_style(ax[2 * fei + 1])
    # get coverage
    fiber2034 = np.ones([2034])
    coverage2034 = np.zeros([2034])

    with open(f) as file:
        for line in file:
            if not line.strip() or line.startswith(("#", "track ", "browser ")):
                continue
            cell = line.rstrip("\r\n").split("\t")
            sizes = cell[10]
            starts = cell[11]
            for i in range(int(cell[1]), int(cell[2])):
                if i < 2034:
                    fiber2034[i - 1] += 1.0
            for size, start in zip(sizes.split(","), starts.split(",")):
                if not size or not start:
                    continue
                size = int(size)
                start = int(start)

                if size > size_threshold:
                    block_start = start + int(cell[1])
                    block_end = block_start + size
                    for i in range(block_start, block_end):
                        if i < 2034:
                            coverage2034[i - 1] += 1.0
    coverage2034 = (fiber2034 - coverage2034) / fiber2034
    ax[2 * fei].set_ylim(0, 1.0)
    ax[2 * fei].set_yticks([1.0])
    alpha = 0.5
    if fei == 1:
        alpha = 0.75
    if fei == 2:
        alpha = 1.00
    # stat = odds_ratio(f)
    ax[2 * fei].bar(range(2034), coverage2034, width=1.0, color="#B794D6", alpha=alpha)
    ax[2 * fei].set_ylabel(f_name, rotation=0, fontsize="12")
    ax[2 * fei].yaxis.set_label_coords(-0.33, -0.5)
    rect = Rectangle(
        (1000, 0),
        319,
        1000,
        edgecolor="grey",
        facecolor="grey",
        alpha=0.15,
        linewidth=0.05,
    )
    ax[2 * fei].add_patch(rect)
    rect = Rectangle(
        (1402, 0),
        1872 - 1402,
        1000,
        edgecolor="grey",
        facecolor="grey",
        alpha=0.15,
        linewidth=0.05,
    )
    ax[2 * fei].add_patch(rect)
    # get coverage
    fibers = []
    with open(f) as file:
        fi = 0
        for qi, line in enumerate(file):
            if not line.strip() or line.startswith(("#", "track ", "browser ")):
                continue
            cell = line.rstrip("\r\n").split("\t")
            sizes = cell[10].split(",")
            starts = cell[11].split(",")
            fiber_len = int(cell[2]) - int(cell[1])
            print(fiber_len)
            if fiber_len < 500:
                continue
            fi += 1
            msp_amt = 0
            for size in sizes:
                if size:
                    msp_amt += int(size)
            fibers.append([msp_amt, (int(cell[1]), fiber_len, sizes, starts)])
        fibers = fibers[:100]
        fibers.sort(key=lambda x: x[0], reverse=True)
        for fi, fiber in enumerate(fibers):

            rect = Rectangle(
                (fiber[1][0], fi),
                fiber[1][1],
                1,
                edgecolor="#B794D6",
                facecolor="#B794D6",
                alpha=1,
                linewidth=1.0,
            )
            ax[2 * fei + 1].add_patch(rect)
            for size, start in zip(fiber[1][2], fiber[1][3]):
                if not size or not start:
                    continue
                if int(size) > size_threshold:
                    rect = Rectangle(
                        (fiber[1][0] + int(start), fi),
                        int(size),
                        1,
                        edgecolor="#f0f0f0",
                        facecolor="#f0f0f0",
                        alpha=1,
                        linewidth=1.5,
                    )
                    ax[2 * fei + 1].add_patch(rect)

    ax[2 * fei + 1].spines["left"].set_linewidth(0)
    ax[2 * fei + 1].set_xlim(1000 - 200, 1872 + 200)

    # Set y-axis ticks to just the maximum
    ax[2 * fei + 1].set_yticks([])
    ax[2 * fei + 1].set_ylim(0, fi)
for diff in diff10:
    d, color = diff
    if d < 319:
        ax[2].axvline(d + 1000, linestyle="--", color=color, alpha=1, linewidth=0.6)
    else:
        d = d - 319
        ax[2].axvline(d + 1402, linestyle="--", color=color, alpha=1, linewidth=0.6)
for diff in diff50:
    d, color = diff
    if d < 319:
        ax[4].axvline(d + 1000, linestyle="--", color=color, alpha=1, linewidth=0.6)
    else:
        d = d - 319
        ax[4].axvline(d + 1402, linestyle="--", color=color, alpha=1, linewidth=0.6)
plt.subplots_adjust(hspace=0.2)
plt.savefig(os.path.join(output_dir, "6K_Meox1_nucleosome.svg"))
plt.close(fig)
