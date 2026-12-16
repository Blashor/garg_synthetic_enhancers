import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import os
import numpy as np

output_dir = "../figures"
size_threshold = 125
min_fiber_length = 500
max_fibers = 100

qk_files = [
    "../data/nodal_qk/003_QK_g0_1A_reads.bam.msp.bed",
    "../data/nodal_qk/001_1_QK_g25_1B_reads.bam.msp.bed",
]

nodal_files = [
    "../data/nodal_qk/001_1_Nodal_g0_CloneA_reads.bam.msp.bed",
    "../data/nodal_qk/002_2_Nodal_g0_CloneC_reads.bam.msp.bed",
    "../data/nodal_qk/003_3_Nodal_g25_CloneA_reads.bam.msp.bed",
    "../data/nodal_qk/004_4_Nodal_g25_CloneB_reads.bam.msp.bed",
]

rep3_files = [
    "../data/nodal_qk/005_5_r3g_reads.bam.msp.bed",
    "../data/nodal_qk/006_6_r3g90_reads.bam.msp.bed",
    # "../data/nodal_qk/007_7_r3GCmask_2B_reads.bam.msp.bed",
    "../data/nodal_qk/007_7_r3GCmask_2B_reads3.bam.msp.bed",
    # "../data/nodal_qk/008_8_r3dinuc_reads.bam.msp.bed",
    "../data/nodal_qk/008_8_r3dinuc_reads3.bam.msp.bed",
]

# BED coordinates: start included, end excluded.
qk_regions = [(749, 957), (1141, 1351)]
nodal_regions = [(711, 1045), (1412, 1645)]
rep3_regions = [(2452, 2964), (2964, 3476)]

diff_colors = {"AT>GC": "#2178B5", "AT>AT": "#FA9999", "GC>AT": "#D95E03", "GC>GC": "#8CBFF2"}

# qk/Nodal Gen25 sequences are the first INSIDE survivor.
qk_g0 = (
    "AGAGCGGGACAGAACAAAGAGCACACATCCTTTGCCAACAGTCTTCGGAAACAGGCTCAGTCCGCTCATGCGCAGGAAGAAGGCCGGCCCGGGATAGTGT"
    "GGGCAGGAACAGGCAGAATGACCCCCGGGGATCACGGGTTTGTTGGAGTTTCCAGCACCTTTCATCCTTTGTCCCCACTTCTGATTCACATGCATATTAC"
    "CCTGACCAGGAAGAAAGCGGGGAGGATGAAGGGAGGAGAAGCTGTTGTCAGGAGAGAAACAAACGGTCGGGCTACACAAAAGAAAGAACAGAGTTCCATC"
    "TTTGCCCGCTGGAGCGCTCTGGAGCGGGTAGGAATGTGCGTGAGGCAGGGGAGTAACTCGCCCGATTCCCAAGTCGGAAATGAGTTTCCTAGGAGACAAA"
    "GAACCTACCCGCATTTTC"
)

qk_g25 = (
    "AGAGCTGAGCATAACAAAGACCACACATCCTTTGTCAACAGTCTTCGGAAACAGGCTCAGTCCGCTCATTTGCATGAAAAAGGCCTCCGCAGGAGAGTTT"
    "GGTCGGGAACAGGCGGAATGACCGCCGGGGATCACGGGTTTGTTTGAGTTTCCAGCGCCTTTCATCCTTTGTCCCCACTGCTGATTCACATGCAAATTAC"
    "CCTGACGAGGAACAAAGCGGTGAGGATGAAGGGAGGAGGAGCTATTGTCAGGAGAGAAACAAAAGGTCGGGCTACACAAAAGAAACAACAGAATTCCGTC"
    "GTTGCCCGCTGGGGCGCTATTGAGCGGTTAGGAATGTGCGCTCCGCAGGGGAGTTTCTCGCCCGATTCCGAAGTCGGAAATTAGTTTCCTAGGAGACAAA"
    "GGACCTTCCCGCATTGTC"
)

nodal_g0 = (
    "TTCAGAGCCTCCCATGCACTTCAGCTTTAAGTGGGTAGGAGGAGATCTCGCCAGCTGTTTTACTGGGGACACATCCTACTAGGTAACTTGGCCCACCCAG"
    "GTTTCCAAAGCCTTCAGATAAGAACCCCTGGGGTGCTCGATGAATATGTAGATAGCCACGCCCTCTCTCCAAATTCCACTTCTGAAGTCCGGAGGGAATT"
    "TTGGGGCTTAACAAACAGTTCAGGAGACAGCGTCCTTGGGCAAGTCCACACAAGTGCTCTGCACTGTTGTGGGCGTGGGGCTGGGGCTGGGGCTGGGGCT"
    "CAATTCCTATTGTTTTTACTTAGCACGCAGGAGACCCAAGTGGGTAAAGTACCCAGCACATAGTAGGTGTTCAGTAAATGTTAGGCAGCTGCTAATGTGC"
    "TAGTTGGAGGCTTGAAGGGGGCAGGGTGGGGGTGGGGAGTAACTAAGAGAAAACTAGTCATGGAGGAGGAAAACATGGGGGCGGACTTTGGGACAGGAAT"
    "TTACATTTCTTTAAAGGTAATTTCTATCCCGCCTTCCCTTTTGAAAACACAAAGGCTAGGATCTTTC"
)

nodal_g25 = (
    "TTCAGAGCCTCCCATGCACTTCAGCTTTAAGTCGGTAGGAGGAGATCTCGCCAGCTGCTTTACTGGGGACACATCCTACTAGGGAACTTGGCCCACCCAG"
    "GTTTCCAAAGCCTTCAGACAACACCCCCTGGGGTGCTCGATGAATATGCAAATAGCCTCGCCCTCGCTCCAAATTCCACTTCGGAAGCCCGGCGGGACCT"
    "TTGTGGCTTAACAAAGAGTTCAGGAGACAGCGACCTAGGGCGAGTCCACAAAAGACCTCTGCATTGTTGTGCGCGTGGGGCTGGGGCTGGGGCTGGGGCT"
    "CAATTCCTATTGTTTTTACTTAGCACGCAGGAGACCCAAGCGGGTAAATTAACCAGCACACAGCAGGAGTTCAGTCATTGTTATGCAGCTGCTAATGTGC"
    "TAGTTGGAGGCTTGAAAGGGGCAGGGTGGGGGTGGGGAGTGACTAAGAGAAAACTAGTCATTGTGGAGGAAAGCATGCGGGCGGACCTTGGGACAGGAAT"
    "TTGCATTTCTATAGAGGTCATTTCAATCCCGCCTTCCCTTTTAACAACACAAAGGCGAGGATCTTTT"
)

rep3_g1 = (
    "ACTGTTTTTACGTGGGTGGCTGATATCAATAGTTAGGTGTGACAATTACGGTGGTGTGCGAGGGCTGGAGGACGCAATTGCACCATATGCCAATCTGCTA"
    "ATTAGTCTCGAACGCCTCAAAGTGAAGAGCCGCAGTCAACGCGAATGACAGTCGCCTATCTCTGCCGCCCCACATTTGCGGCAGTACGATGCGCGCATCC"
    "AGGGCCGAACATCTGTATGAGCCCCCCTGAAGCTCTTGGAACAACAGAGAGGGACAAAGTGCTGCTGGAAGCGTCGACATCTTGCCCAGGAATAAATAAC"
    "TGGGGGGTATCGCACGGCATTACTTTGCTGTGTGAGTAGTCCGACAGTGCGAGGGGGTTCTTGACCGCATTAGCCATATCCCTGATTTAATATGAACGCT"
    "ATTTAACCATAGACGCGTATCGTGGGATATGGTCCGGAGGCGTTTACGAAGAAGCTCGGATTGATTCGCGGGGTCGACTTCATAGATTGGTGTCCTTGTT"
    "TCCAACTCAGTTAGGCACGCGCAAGTGTAGTCTGCAAGATTGTCCCTTCCGGATCGCTATACTTAGATCACGGCCTTAACCCACGCCAAGAGGACGAAGC"
    "CGCGTCAGGTTGGGGTTGGTCATCGAACCTCGCGCTATACTATGTAGATTGGAGAACAAACCGAGTCTATTAGCCGAACCTCGAGGGAGTGATGTTAATA"
    "AACTTTTGGCGCTTAAGCTGTCCCCACTCTCGTACGCTTAGCAGTACAAGTCTCTGGTTGTCGGGATGGGTGTGACATCATGGTAGTATCCGAAGCATAT"
    "TCGGCCGAAAACCAACGTGCCTACGTCGCACTCCATGAGAAGAGTCTTCGGAGGAACGTTCGTGGCGGGCCGGACCGGATAGCGAAAGAGTAGACCACAC"
    "ATATAGCTGTCCTTGGAGACTGGCCATACTAACTGTGCTATTCTGGGTATCTCTCAGTTCCCCACGTGCCCTGACAAGGGCCTTTTTTGTAGTTTAGCAA"
    "CTTCCTGAGTGAGTTACTTCCGAT"
)

rep3_g90 = (
    "GCTTTGTTTACGTGGGTGGCTGCTATCAATAGTTGGGCGTGACCAGTCCGGTGGTGTGCGAGGGCTGGAGGTCGCAATTGCACCACCCGCCGAGCGGCTA"
    "TTGAGTTGCTAATGCCTCCCAGTGGGGCGCCGCAGTCAATGCCAATGACAGCCGCCTAGCGGTGCCGGCCGACATTCGCGGCAGCAGGATGCGCGCATCC"
    "CGAGCCAAACCTCGGTTTGAGCCCGCCGGAAGCTCTTCGAACAATAGAGAGGGACAACGCCCTGCTGGGAGCGTCGCCATTGTGCTCATGAATAGATAAC"
    "TGGGCGGCCCCGCACGGCGGTCCTTTGTTGTCTGATTAGTCCGCCAGCGGGAGGGGCTTGTTGACCGCATTCGCCACCCCCCTATTGTGATGCAAAAGCT"
    "GTTTAACAATAGACGCGAACGGCGGGGGAGGGGCAGGAGGCGTTTCCGAACAAGCTCGGATTGATTCGCGCGGTCGACTGCATTGATTGGTGTCTTTGTT"
    "TCCAACTCCCTTAGGCACGCGCAAGTCTAGTCTGCAGGATTGTCCCTTCCGGATTGTTATGCTTAGATCACGGCCGGAAGCCACGCCCAGAGGTCGAAGC"
    "CGCGTCCGGTTGGGGTTGGTCCGCGAACCTCCCGCTGTGCTATGTAGATTGGAGAACAAACCGCCTCTACTAGGCGAACCTCCAGGGAGTGGTGCTAAGA"
    "CGCTTTTGGCGCTAACGCTGTCCCCACTCTCGAACGCGTAGTAGTACAAGTCGCTGGTTGTCGCGATGGGTCCGACATCATGGTCGTATCCGAAGAACTT"
    "TCGGCCGGGACCGAACGTGCCTACGTCGCACTCCACGAGAAGACTGTTCGGCGGAAGGTTCGGGGCGGGCCGGACCGGATAGCGAAGGAGTAGACCCCGC"
    "CTACAGCTGTCCTTGGAGAGTCGCCATAGCAACTGTGCTAGTCTGGGTATCTCTCAGTTCCCCGCGTGCCCTGACAATGGCCTTGTTTGTAGTTTAGCAA"
    "CTTCCTGAGTGAGTTACTTCCGAT"
)

rep3_gc_v2 = (
    "GCTATGTAATGGTCGGAGCGTGCATTCATTTGTAGGGGCTCTGCACAGGGGACCACAGCGAGGCCACCAGCTGCGAAATCCTCGTCCGGGCGTCGCCGAA"
    "TTGTGTACCAAAACGCACGCTCAGCGGCCGGCGTGAGAATCCCAATCTCTCCCCCGTTCGCGAGCCGGCCCAGAATCGGCGGAGGAGGTAGGCCCCAACC"
    "CGACCGATTCCAGCGATAGTGGCCCGCGCTTGCTGTAGCATGTATACTGTCGGACAACCCGGTCCTGGGTGCGACGGCTAAGTCCTGTTGAAATCTTTAC"
    "AGCCGCGGGGGGGTGCCCCGACCAATGAAGACACAATTGTCGGCCACCGGGTCGGCGTTGAAGTGCCGTATCGGGTCCCGCGTATAGAGAAGCTAAACCA"
    "GATAATGATTTGACCGCAAGCCGCCGGCTGCGGCTGGTGGCGTATGGGTACAAGGTCGGTTACAAACCGCGGCTCCTGTCGTTTGTTAGCAGTGTTTGAA"
    "TCGAAGACCGAATCGCACCCGGTAGTCAACACACCAGCTATGTCGGTTGCCCAATGTATTCCAATGTTGAGGCGCGGATGGGTGGGGCTCTGCACCTACC"
    "GCCCAGGGCAAGGCGTTCGAGGCGCTTGGTCGCCCTGTGGTATGTTGTATGCTGAAGTATGGCCCAGTACTTGCGCAAGGTCGAGGCTGACCAGGTAACT"
    "CCCAAAAGCCCCTTAGCCTGTGCCGAGACTGGATGCGGATCTACAAGAAGTCGGTGGAAGACCGCTTGGGTCGCTGTTGAAGGTGGTAACCGTAGTACTA"
    "TGGGCGCCGACGGTACGAGGCATGGACCCACACGTCGACTTCAGACTACCGCGGTTGCAAGCGCCGGGGGGCGTCCCCTTTGGCTAGGACATCTGCGCCC"
    "GTAGACCACTGGATGGTCTCAGCCCAAACGTTCAGTGGTTCAGACCCATAGAGAGACTAGCCCGCCTGGGGTGTCTTACCGGATGATTCTACTAAACCTT"
    "GATCGTGAGTCTCTATCAACCCAA"
)

rep3_gc_v3 = (
    "GGATTCTAATGGAGGGACCGACGAAAGATTTGTTCCCCGAGACCACAGGGCAGGTCTGCGAGCCGACCTGCACGGATATGGTGCTGCCGCCCACGCGGAA"
    "ATCTCAAGCTAATCGCACGGTCACCGCGCCCGCTCTCAAACGCTATCTGACCCCGCTTGCCGACGCGGCCCTCTTTGCGGCGAGGTGGTACCGCCCATGC"
    "GCTGGCATAGCTGGCTAACAGCGCGGCGGATGCACAACCTAGAAAACTGTGCCTCAACCCCGTGGTGCCTGGGACGCGATTGTCCTGTTGAAAACATTTG"
    "TCGGGGGCCGCGGTGGGCCCAGGTTTGAAGTCTGTATTCAGCCGCTCGCCGACGGCGAAGAAGACGGCAATCCGCTCCGGCGAAATGTGATGCTATAGGA"
    "GATATTCTATTCAGCGGTTCGCGGGCGCTCCGCGTGCACGGGTATGCGATCATGGAGGGAATGTTAGCCGGGCAGCACTCCTTAGTTTGGACTCTATCAA"
    "AGCATCACGCTAAGCGAGGGCCTACTGTTGAGTCCTGCATTCAGCGATCCCCTTTCTTTTCGTATGAACTGGCGGCGTACGCTGCCCCTCTCGAGGTAGC"
    "GGGGTGCGGATGGCCTACGAGGCGGTTCGTCCGCGAGAGGTATGTTCAATCGACTAGTTAGGCGCTGTAGAACGGCTACCAGGAGCGTCAGCTGGATTCA"
    "GGCATATGCGGCATTCGCTCACCCGTGTGACGTTCGGGTAGATCTTGATGACCCACGATGTCGGCAAGGGTGCCTCTACTAGCTGCATACCCTTGTTCAA"
    "AGGGGCGCCTCCGAACCACGCATCCAGGCTGACGTGCAGATCAGAGATGCCCGCTTGGAACCGGCGGCGCGGGTGGGGTAACCCAAGCACTACACGGGCC"
    "GTACTGCACAGGATCGACTGTGGCCAATCGATGAGAGCATGTGACGGTAACACAGTCATCCGGGGCACCCGACAGAATCCGGATGAAACTTCTATTGGAT"
    "CTTCGTCAGACTGTTAGATGCCAT"
)

rep3_dinuc_v2 = (
    "GACACGAGAGAGGTCTTCCTTGGCGCGCTCTTGGTGGTCAAGGCTGACGGCGCCGCTTGTGACCTGGGCGAGCGGGTTTGCGGGGGGGGTGGTCCCCGAG"
    "ACTAAGGATAGTCGGGCCCCTTCGCCGGGCCGGTGAGCTGTGCTGGACCCCACCCGTGACTTTCGAGAAGCCGGTAAGTGCCTATGTTAGAGGCGCGGGT"
    "ACGGTATTCACGATAGGGCCTCTATGGACTCGGTAAACGACCGGAAACTCCGCCGGAAGAGCCAGGGCTCGTGCTCATCGCACATTAACCCATGTGAACT"
    "GGGAGGTCAATCCGGGCAGCATCGTCGACGTCAGTAGAATTGGCCGCATCCAATGCCCTCCCCGCTGCGAATGCCACAATAGCGCACACCTGACAGCAAG"
    "TGAGGCACGCAGAAAAGCCGACCCCCCATAAGGGGAATCCCGTTTCGGTGGCGAGCGATGTCGGCCCCGTCGTGGAATGATTGGAGAGGGATCACAAAAT"
    "GATTACGATAGGCGGGTTGGAGGCGAAGGATTGTGCTGGCGCATTGCCGTCCTGCTCGCTTGGAAGCCCGCTTTGCCACCTGGCCCTGCCTAGTTGCCGG"
    "TTGCCGCGACATGTTGGTAGGTCCGACCGGTGGCACGCATGTAACATTCTTCGTTGTTGATGCAGTAGTCGGGTTCCCGAGCCGTAATAGGACATGTTGA"
    "GCGAGGTTCGTCTCAGAAAGTTGCCGGCCTCCACGTAGTAATGTTCGGGAGCCTAGAACTGTTCCCTCGCGCGTGTCAACGGACCTTCTTTTTACCCACG"
    "AGTGTGGCTTACCAAGCGCGACGCTGGTGTTTTAGCTTGCTTGCCGAAATCGGGTGTTTGCGGCAGCCCGCGAAGCGCTTCGCCGTGACGCTTCAGCCGC"
    "AGGCTCCTGTACAGGCCAGCTAAATTCGTGCCAATATCTCATGGCCTCTTCCAGTACGGCTGGCCGCTAACTGAGTTTCTACTTCGTATCCAGAGAGTAG"
    "CACTTCGTTGCGAGACTACTTTCT"
)

rep3_dinuc_v3 = (
    "GACCAGCCCGTGCGAGACTACGGGCACAAATGCCAACGCAGCTAGGTCTTTCCGAGCGCCCGCTACCGCAGAACGCCCGGCGCTGGTCTGAACCTCCCGG"
    "ACTTGTGCTTTCGGTTCCCGGGCAGGGTCGGGCCTGGGATAGCTACGCGAGCTTGTCACCGCGGTGCTATGGGCTGGCTGTGGAACAGCTTGCCGCGACG"
    "TCTTGATGGCTCCGATAGAGTGGCTTTCGTGGGGAAACTGCTCCCATTCCGTGAGGGTTGAACGAAGCAGACCGCGGCGTGACAGGGCTCAAGAGTGACA"
    "ACTCGCAGATAGCGCTGCAGAACAAATGGGGTCGTCTCCGAAGTCCGTCCAGATGCGAATGAGTTGAGGCACCGGGGGACAGCGTGGGTCTATCAGGTAC"
    "ACATGAAATCCGCTCCATCGGCCGCCGGCCACTGCAAGGGAGTTGAAGCCTATACTATGGCCAGTCGTCCGCTGTGCCAGGCGAAGGTGCCAGCACTATC"
    "TCGAAGAATATAGAGCGAACGGTGGTAGATGACACCCGAGCGCGATTGTGCCATGCGCCGGTGACTTCGGGCTACGGTCCACGGTGTACCCGCCGTGACG"
    "ACACCTTGGCGCCACTGCTATCGAAGCCGCTAAGTAGTCGGCTTTATTCTGTTGTATGGCCCGACCGTTTCGGACCAAGTCCCGAAACGAGGTGTCTTCC"
    "GCCTGGCTCCCCTTGCGTTCAGGCAATGGTGTTTTTAGATAAACGACAGCGGAGCTATCGTTGGTCCTGTCCTAGGCTCCATTTGCACCGTGTTAGAATT"
    "CGCCAGAGGGTTCCCGCCCCGTTGGAGGTTTCTTAACCGCTCTACGCCGATTGGATTGGGTTGGGCGATCGTGGCGCGGCTTTGCCCGTGGGTCGCGAAG"
    "ATTTAGTATGTTGTTCAGCAGACTCCAATTTGGTCGCTTGGAAGGCATGTGAGGTAAAGTCGCTTGCTAAGAGGCCTCCTTTGCCCGGCCAATCGTCGTT"
    "TTAGCACCCCTAGAGGGCCCAATT"
)

rep3_diff_base = rep3_g90


def string_diff(a, b, regions):
    positions = [p for start, end in regions for p in range(start, end)]
    if len(a) != len(b) or len(a) != len(positions):
        raise ValueError("Sequence lengths do not match enhancer boundaries")
    diffs = []
    for i, (old, new) in enumerate(zip(a, b)):
        if old != new:
            change = ("AT" if old in "AT" else "GC") + ">" + ("AT" if new in "AT" else "GC")
            diffs.append((positions[i] + 0.5, diff_colors[change]))
    return diffs


def read_fibers(path):
    fibers = []
    chromosomes = set()
    with open(path) as file:
        for line in file:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            cell = line.rstrip("\r\n").split("\t")
            start, end = int(cell[1]), int(cell[2])
            sizes = [int(x) for x in cell[10].split(",") if x]
            starts = [int(x) for x in cell[11].split(",") if x]
            if start < 0 or end <= start or len(sizes) != len(starts) or len(sizes) != int(cell[9]):
                raise ValueError(path)
            blocks = []
            for size, offset in sorted(zip(sizes, starts), key=lambda x: x[1]):
                if size < 0 or offset < 0 or offset + size > end - start:
                    raise ValueError(path)
                if size > size_threshold:
                    a, b = start + offset, start + offset + size
                    if blocks and a <= blocks[-1][1]:
                        blocks[-1] = (blocks[-1][0], max(b, blocks[-1][1]))
                    else:
                        blocks.append((a, b))
            chromosomes.add(cell[0])
            fibers.append((start, end, blocks))
    (chrom,) = chromosomes
    return fibers, chrom


def coverage(fibers, left, right):
    depth = np.zeros(right - left + 1)
    msp = np.zeros(right - left + 1)
    for start, end, blocks in fibers:
        a, b = max(start, left), min(end, right)
        if a < b:
            depth[a - left] += 1
            depth[b - left] -= 1
        for start, end in blocks:
            a, b = max(start, left), min(end, right)
            if a < b:
                msp[a - left] += 1
                msp[b - left] -= 1
    depth = np.cumsum(depth[:-1])
    msp = np.cumsum(msp[:-1])
    values = np.full(len(depth), np.nan)
    np.divide(msp, depth, out=values, where=depth > 0)
    return values


def odds_ratio(fibers, regions):
    a = b = c = d = 0
    for start, end, blocks in fibers:
        p1 = any(max(start, regions[0][0]) < min(end, regions[0][1]) for start, end in blocks)
        p2 = any(max(start, regions[1][0]) < min(end, regions[1][1]) for start, end in blocks)
        if p1 and p2:
            a += 1
        elif p1:
            b += 1
        elif p2:
            c += 1
        else:
            d += 1
    actual = a * d / (b * c) if b * c else (np.inf if a * d else np.nan)
    legacy = a**2 / ((b + c) / 2) ** 2 if b + c else (np.inf if a else np.nan)
    return {"a": a, "b": b, "c": c, "d": d, "odds_ratio": actual, "legacy": legacy}


def set_style(ax):
    ax.spines[["right", "top", "bottom"]].set_visible(False)
    ax.spines["left"].set_linewidth(1.5)
    ax.tick_params(axis="x", width=0, labelbottom=False)
    ax.tick_params(axis="y", width=2, labelsize=6)


def plot_group(name, files, labels, sequences, baselines, regions, color, ax, row_start):
    left = max(0, regions[0][0] - 200)
    right = regions[-1][1] + 200
    data = [read_fibers(path) for path in files]
    if len({chrom for fibers, chrom in data}) != 1:
        raise ValueError(name)
    profiles = [coverage(fibers, left, right) for fibers, chrom in data]
    diffs = [string_diff(base, seq, regions) for base, seq in zip(baselines, sequences)]
    stats = [odds_ratio(fibers, regions) for fibers, chrom in data]
    for fei, (fibers, chrom) in enumerate(data):
        shown = [f for f in fibers if f[1] - f[0] >= min_fiber_length and f[0] < right and f[1] > left][:max_fibers]
        shown.sort(key=lambda f: sum(max(0, min(b, right) - max(a, left)) for a, b in f[2]))
        for mi, mode in enumerate(("msp", "msp_complement")):
            row = 2 * (row_start + fei)
            top, bottom = ax[row, mi], ax[row + 1, mi]
            if mi == 1:
                top.sharex(ax[row, 0])
            bottom.sharex(ax[row, 0])
            set_style(top)
            set_style(bottom)
            values = profiles[fei] if mode == "msp" else 1 - profiles[fei]
            top.bar(
                np.arange(left, right),
                values,
                width=1.0,
                align="edge",
                color=color,
                alpha=min(0.5 + 0.25 * fei, 1.0),
            )
            top.set_ylim(0, 1)
            top.set_yticks([1])
            if mode == "msp_complement":
                top.text(
                    1.1,
                    0,
                    str(round(stats[fei]["legacy"], 2)),
                    transform=top.transAxes,
                    ha="center",
                    va="center",
                    fontsize=8,
                )
            if mode == "msp":
                top.set_ylabel(f"{name}\n{labels[fei]}", rotation=0, fontsize=12)
                top.yaxis.set_label_coords(-0.33, -0.5)
            for start, end in regions:
                top.add_patch(
                    Rectangle(
                        (start, 0),
                        end - start,
                        1000,
                        edgecolor="grey",
                        facecolor="grey",
                        alpha=0.15,
                        linewidth=0.05,
                    )
                )
            if mode == "msp_complement":
                for position, change_color in diffs[fei]:
                    top.axvline(position, linestyle="--", color=change_color, linewidth=0.6)
            for fi, (start, end, blocks) in enumerate(shown):
                background = "#f0f0f0" if mode == "msp" else color
                foreground = color if mode == "msp" else "#f0f0f0"
                bottom.add_patch(
                    Rectangle((start, fi), end - start, 1, edgecolor=background, facecolor=background, linewidth=1)
                )
                for start, end in blocks:
                    bottom.add_patch(
                        Rectangle(
                            (start, fi), end - start, 1, edgecolor=foreground, facecolor=foreground, linewidth=1.5
                        )
                    )
            bottom.spines["left"].set_visible(False)
            bottom.set_yticks([])
            bottom.set_ylim(0, max(1, len(shown)))
            if mode == "msp_complement":
                bottom.invert_yaxis()
            bottom.set_xlim(left, right)


def main():
    plt.rcParams.update({"svg.fonttype": "none", "font.family": "DejaVu Sans"})
    os.makedirs(output_dir, exist_ok=True)
    groups = [
        ("Qk", qk_files, ["g0", "g25"], [qk_g0, qk_g25], [qk_g0, qk_g0], qk_regions, "#95BF74"),
        (
            "Nodal",
            nodal_files,
            ["g0 Clone A", "g0 Clone C", "g25 Clone A", "g25 Clone B"],
            [nodal_g0, nodal_g0, nodal_g25, nodal_g25],
            [nodal_g0] * 4,
            nodal_regions,
            "#7EA8BE",
        ),
        (
            "Rep3",
            rep3_files,
            ["G1", "G90", "GC mask v3", "Dinuc v3"],
            [rep3_g1, rep3_g90, rep3_gc_v3, rep3_dinuc_v3],
            [rep3_g1, rep3_g1, rep3_diff_base, rep3_diff_base],
            rep3_regions,
            "#7392BE",
        ),
    ]
    f_n = sum(len(group[1]) for group in groups)
    fig, ax = plt.subplots(2 * f_n, 2, figsize=(8, f_n), gridspec_kw={"height_ratios": [2, 1] * f_n})
    ax[0, 0].set_title("MSP", fontsize=12)
    ax[0, 1].set_title("Nucleosome", fontsize=12)
    row_start = 0
    for group in groups:
        plot_group(*group, ax=ax, row_start=row_start)
        row_start += len(group[1])
    fig.subplots_adjust(hspace=0.2, wspace=0.3)
    for extension in ("svg", "png"):
        path = os.path.join(output_dir, f"6E+6H_nodal_qk_rep3_combined.{extension}")
        fig.savefig(path, dpi=300, bbox_inches="tight")

    plt.close(fig)


main()
