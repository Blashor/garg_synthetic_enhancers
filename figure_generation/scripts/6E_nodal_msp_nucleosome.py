import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
import os
from ast import literal_eval
import numpy as np

script_dir = os.path.dirname(os.path.abspath(__file__))
directory = os.path.join(script_dir, "../data/nodal/")
output_dir = os.path.join(script_dir, "../figures/")
size_threshold = 150
regions = [(711, 1045), (1412, 1645)]

filter_entries = [
    "002_2_Nodal_g0_CloneC_reads.bam.msp.bed",
    "004_4_Nodal_g25_CloneB_reads.bam.msp.bed",
]

labels = [
    "0",
    "25",
]

diff_colors = {
    "AT>GC": "#2178B5",
    "AT>AT": "#FA9999",
    "GC>AT": "#D95E03",
    "GC>GC": "#8CBFF2",
}


def string_diff(a, b, regions):
    lengths = [end - start for start, end in regions]
    if [len(seq) for seq in a] != lengths or [len(seq) for seq in b] != lengths:
        raise ValueError("Sequence lengths do not match enhancer boundaries")
    positions = [p for start, end in regions for p in range(start, end)]
    diffs = []
    for i, (old, new) in enumerate(zip("".join(a), "".join(b))):
        if old != new:
            change = ("AT" if old in "AT" else "GC") + ">" + ("AT" if new in "AT" else "GC")
            diffs.append((positions[i], change))
    return diffs


with open(os.path.join(script_dir, "../data/INSIDE_REV7884091 (1).tsv")) as file:
    file.readline()
    enh_dict = literal_eval(file.readline())
    initial = literal_eval(file.readline())
    g0 = initial[list(enh_dict).index("Nodal_rep11.0")][0]
    for line in file:
        cell = line.rstrip("\r\n").split("\t")
        if cell[:2] == ["Gen: 25", "Nodal_rep11.0"]:
            g25 = literal_eval(cell[2])
            break
    else:
        raise ValueError("Gen25 survivor missing for Nodal_rep11.0")

diffs = string_diff(g0, g25, regions)

color = "#7EA8BE"


def read_fibers(f):
    fibers = []
    with open(f) as file:
        for line in file:
            if not line.strip() or line.startswith(("#", "track ", "browser ")):
                continue
            cell = line.rstrip("\r\n").split("\t")
            start = int(cell[1])
            end = int(cell[2])
            sizes = [int(size) for size in cell[10].split(",") if size]
            starts = [int(offset) for offset in cell[11].split(",") if offset]
            if len(sizes) != len(starts) or len(sizes) != int(cell[9]):
                raise ValueError(f"Invalid BED12 blocks in {f}")
            blocks = [(start + offset, start + offset + size) for size, offset in zip(sizes, starts)]
            fibers.append((start, end, blocks))
    return fibers


def odds_ratio(fibers):
    a = b = c = 0
    for _, _, blocks in fibers:
        msps = [(lo, hi) for lo, hi in blocks if hi - lo > size_threshold]
        p1 = any(max(lo, regions[0][0]) < min(hi, regions[0][1]) for lo, hi in msps)
        p2 = any(max(lo, regions[1][0]) < min(hi, regions[1][1]) for lo, hi in msps)
        if p1 and p2:
            a += 1
        elif p1:
            b += 1
        elif p2:
            c += 1
    return (2 * a / (b + c)) ** 2 if b + c else float("nan")


os.makedirs(output_dir, exist_ok=True)

plt.rcParams["svg.fonttype"] = "none"
left = max(0, regions[0][0] - 190)
right = regions[-1][1] + 190
positions = np.arange(left, right)
f_n = len(filter_entries)
fig, ax = plt.subplots(2 * f_n, 2, figsize=(7.2, f_n * 1.3),
                       squeeze=False, gridspec_kw={"height_ratios": (3, 1) * f_n})

for fei, f in enumerate(filter_entries):
    f_name = labels[fei]
    f = os.path.join(directory, f)
    samples = read_fibers(f)
    stat = odds_ratio(samples)
    fiber_depth = np.zeros(right - left + 1)
    msp_depth = np.zeros(right - left + 1)
    fibers = []
    for start, end, blocks in samples:
        lo, hi = max(start, left), min(end, right)
        if lo < hi:
            fiber_depth[lo - left] += 1
            fiber_depth[hi - left] -= 1
        msps = [(a, b) for a, b in blocks if b - a > size_threshold]
        for a, b in msps:
            lo, hi = max(a, left), min(b, right)
            if lo < hi:
                msp_depth[lo - left] += 1
                msp_depth[hi - left] -= 1
        if end - start >= 500 and start < right and end > left:
            fibers.append((start, end, msps))

    depth = np.cumsum(fiber_depth[:-1])
    denom = depth
    profile = np.divide(np.cumsum(msp_depth[:-1]), denom, out=np.zeros_like(depth), where=denom > 0)
    profile = np.clip(profile, 0, 1)

    fibers = sorted(fibers[:100], key=lambda fiber: sum(b - a for a, b in fiber[2]))
    reads = [((a, y), (b, y)) for y, (a, b, _) in enumerate(fibers)]
    patches = [((a, y), (b, y)) for y, (_, _, blocks) in enumerate(fibers) for a, b in blocks]

    ymax = 1.0
    for column in (0, 1):
        occupancy = column == 1
        top, bottom = ax[2 * fei : 2 * fei + 2, column]
        values = np.where(depth > 0, 1 - profile, 0) if occupancy else profile
        top.fill_between(positions, values, step="post", color=color, alpha=0.75, linewidth=0)
        for lo, hi in regions:
            top.axvspan(lo, hi, color="0.5", alpha=0.19, linewidth=0, zorder=-1)
        if occupancy and f_name == "25":
            for position, mutation in diffs:
                top.axvline(position + 0.5, color=diff_colors[mutation], linestyle="--", linewidth=0.55)
        top.set_ylim(0, ymax)
        top.set_yticks([ymax], [f"{ymax:g}"], fontsize=7)
        top.set_ylabel(f_name, rotation=0, ha="right", va="center", fontsize=7)
        if not occupancy:
            top.text(0.98, 0.93, f"OR: {stat:.2f}", transform=top.transAxes, va="top", ha="right", fontsize=8)
        if fei == 0:
            panel_title = "PEP Nucleosome Occupancy" if occupancy else "PEP Methylation Sensitive Patches"
            top.set_title(f"Nodal {panel_title}", fontsize=8)

        bottom.add_collection(LineCollection(reads, colors=color if occupancy else "0.92", linewidths=0.52))
        bottom.add_collection(LineCollection(patches, colors="0.96" if occupancy else color, linewidths=0.63))
        bottom.set_ylim(0, max(1, len(fibers)))
        bottom.set_yticks([])
        for axis in (top, bottom):
            axis.set_xlim(left, right)
            axis.set_xticks([])
            for spine in ("right", "top", "bottom"):
                axis.spines[spine].set_visible(False)
        bottom.spines["left"].set_visible(False)

fig.subplots_adjust(left=0.12, right=0.98, hspace=0.16, wspace=0.43)
plt.savefig(os.path.join(output_dir, "6E_Nodal.svg"), bbox_inches="tight")
plt.close(fig)
