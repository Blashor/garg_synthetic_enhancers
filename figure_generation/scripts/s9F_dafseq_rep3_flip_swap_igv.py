# msp > 150

import csv
import math
import os
import subprocess
import shutil

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np

fastq_dir = "/vast/palmer/pi/garg/blake/daf_seq/fastq"
output_dir = "/vast/palmer/pi/garg/blake/daf_seq/rep3_flip_swap"
# set bed_dir to the corrected msp beds if already aligned
bed_dir = None
prepare_only = False
minimap2 = "minimap2"
ft = "ft"
samtools = "samtools"
directory = "../data/rep3"
nuc_cmd = [ft, "add-nucleosomes", "-n", "60", "-c", "70", "--min-distance-added", "15", "-d", "10"]
extensions = ["_reads.fastq", "_reads.fastq.gz", ".fastq", ".fastq.gz", "_reads.fq", "_reads.fq.gz"]
sample_names = [
    ("003_3_rep3_g90_flip", "Gen90", "SS_3_1_G90.fasta"),
    ("002_2_rep3_flip_e2_e1", "E2 / E1", "rep3_flip_e2_e1.fasta"),
    ("006_6_rep3_flip_e1_e2rc", "E1 / E2RC", "rep3_flip_e1_e2rc.fasta"),
    ("004_4_rep3_flip_e1rc__e2", "E1RC / E2", "rep3_flip_e1rc__e2.fasta"),
    ("005_5_rep3_flip_e1rc__e2rc", "E1RC / E2RC", "rep3_flip_e1rc__e2rc.fasta"),
    ("001_1_r3g1_rep3_flip", "Gen1", "SS_3_1_G1.fasta"),
]
changed = {"004_4_rep3_flip_e1rc__e2", "005_5_rep3_flip_e1rc__e2rc", "006_6_rep3_flip_e1_e2rc"}
panel_color = "#7392BE"
size_threshold = 150
regions = [
    (2452, 2964),  # full E1
    (2964, 3476),  # full E2
]
shade_regions = [
    (2452 + 128, 2964 - 128),
    (2964 + 128, 3476 - 128),
]
rep3_swap_expected = {
    "003_3_rep3_g90_flip": (341, 146, 55, 1335),
    "002_2_rep3_flip_e2_e1": (145, 47, 86, 1398),
    "006_6_rep3_flip_e1_e2rc": (100, 38, 99, 4375),
    "004_4_rep3_flip_e1rc__e2": (191, 60, 92, 5862),
    "005_5_rep3_flip_e1rc__e2rc": (49, 26, 9, 1912),
    "001_1_r3g1_rep3_flip": (40, 102, 91, 2597),
}
rep3_swap_labels = [
    "Gen90\nreference",
    "E2 / E1\nswap",
    "E1 / E2RC",
    "E1RC / E2",
    "E1RC / E2RC",
    "Gen1\nreference",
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
    ax.spines[["right", "top", "bottom"]].set_visible(False)
    ax.spines["left"].set_linewidth(1.5)
    ax.tick_params(axis="x", width=0, labelbottom=False)
    ax.tick_params(axis="y", width=2, labelsize=6)


def get_fibers(f, size_threshold, count_regions):
    fiber5000 = np.ones([5000])
    coverage5000 = np.zeros([5000])
    counts = {"a": 0, "b": 0, "c": 0, "d": 0}
    fibers = {"a": [], "b": [], "c": [], "d": []}
    with open(f) as file:
        for line in file:
            cell = line.split("\t")
            start, end = int(cell[1]), int(cell[2])
            sizes = cell[10].split(",")
            starts = cell[11].split(",")
            p1intersect = False
            p2intersect = False
            for i in range(start, min(end, 5000)):
                fiber5000[i - 1] += 1
            for size, offset in zip(sizes, starts):
                if size == "" or offset == "":
                    continue
                if int(size) > size_threshold:
                    block_start = start + int(offset)
                    block_end = block_start + int(size)
                    for i in range(block_start, min(block_end, 5000)):
                        coverage5000[i - 1] += 1
                    if intersect(count_regions[0], (block_start, block_end)) is not None:
                        p1intersect = True
                    if intersect(count_regions[1], (block_start, block_end)) is not None:
                        p2intersect = True
            if p1intersect:
                cls = "a" if p2intersect else "b"
            else:
                cls = "c" if p2intersect else "d"
            counts[cls] += 1
            if end - start >= 500:
                msp_amt = sum(int(size) for size in sizes if size != "")
                fibers[cls].append([cls, msp_amt, (start, end - start, sizes, starts)])
    return counts, coverage5000 / fiber5000, fibers


def odds_ratio(counts):
    a, b, c, d = [counts[k] for k in "abcd"]
    stat1 = -1
    if b and c:
        stat1 = round(a**2 / ((b + c) / 2) ** 2, 2)
    return a, b, c, d, stat1


def evenly_take(items, n):
    if n <= 0:
        return []
    if n >= len(items):
        return list(items)
    idx = np.rint(np.linspace(0, len(items) - 1, n)).astype(int)
    return [items[i] for i in idx]


def proportional_quotas(counts, target):
    if target <= 0 or sum(counts.values()) == 0:
        return {k: 0 for k in "abc"}
    raw = {k: target * counts[k] / sum(counts.values()) for k in "abc"}
    q = {k: min(counts[k], int(raw[k])) for k in "abc"}
    order = sorted("abc", key=lambda k: (raw[k] - int(raw[k]), counts[k] - q[k]), reverse=True)
    left = target - sum(q.values())
    while left > 0:
        for k in order:
            if q[k] < counts[k]:
                q[k] += 1
                left -= 1
                if left == 0:
                    break
    return q


def select_fibers(fibers, counts, max_fraction=0.75, max_fibers=100):
    a, b, c, d = [counts[k] for k in "abcd"]
    n = a + b + c
    total = n + d
    display_n = min(max_fibers, math.ceil(n * 3.0)) if n else min(10, len(fibers["d"]))
    display_n = min(display_n, sum(len(fibers[k]) for k in "abcd"))
    on = 0
    if n:
        on = min(n, display_n, max(1, round(display_n * min(max_fraction, 3.0 * n / total))))
    off = min(d, display_n - on)
    on += min(n - on, display_n - on - off)
    off += min(d - off, display_n - on - off)
    quotas = proportional_quotas({"a": a, "b": b, "c": c}, on)
    quotas["d"] = off
    selected = []
    for k in "abcd":
        selected.extend(evenly_take(fibers[k], quotas[k]))
    return sorted(selected, key=lambda x: x[1])


def IUPAC_codes(s, s2, fa):
    import pysam

    sam_file = pysam.AlignmentFile(s, "r")
    out = pysam.AlignmentFile(s2, "wb", template=sam_file)
    fasta = pysam.FastaFile(fa)
    for read in sam_file.fetch():
        if read.is_unmapped:
            continue
        if read.query_sequence != None:
            y_list = list(read.query_sequence)
            r_list = list(read.query_sequence)
            Y = 0
            R = 0
            for query_pos, ref_pos in read.get_aligned_pairs(matches_only=True):
                sam_n = read.query_sequence[query_pos].upper()
                fasta_n = fasta.fetch(read.reference_name, ref_pos, ref_pos + 1).upper()
                if fasta_n == "C" and sam_n == "T":
                    y_list[query_pos] = "Y"
                    Y += 1
                if fasta_n == "G" and sam_n == "A":
                    r_list[query_pos] = "R"
                    R += 1
            denom = Y + R
            if denom != 0:
                y_prop = Y / denom
                if y_prop > 0.9:
                    read.query_sequence = "".join(y_list)
                elif y_prop < 0.1:
                    read.query_sequence = "".join(r_list)
            out.write(read)
    out.close()
    sam_file.close()
    fasta.close()


def align_sample(sample, fastq, reference, directory):
    import pysam

    os.makedirs(directory)
    name = f"{directory}/{sample}"
    sam = name + ".sam"
    iupac = name + ".iupac.bam"
    m6a = name + ".m6a.bam"
    bam = name + ".bam"
    pysam.faidx(reference)
    with open(sam, "w") as file:
        subprocess.run(
            [minimap2, "--MD", "-Y", "-a", "-y", "-x", "map-pb", reference, fastq], stdout=file, check=True
        )
    IUPAC_codes(sam, iupac, reference)
    subprocess.run([ft, "ddda-to-m6a", iupac, m6a], check=True)
    with open(bam, "wb") as file:
        subprocess.run(nuc_cmd + [m6a], stdout=file, check=True)
    subprocess.run([samtools, "sort", bam, "-o", bam + ".sorted.bam"], check=True)
    subprocess.run([samtools, "index", bam + ".sorted.bam"], check=True)
    for feature in ["m6a", "msp", "nuc"]:
        subprocess.run([ft, "extract", bam, "--" + feature, f"{bam}.{feature}.bed"], check=True)
    return bam + ".msp.bed"


def write_table(path, rows):
    with open(path, "w") as stream:
        writer = csv.DictWriter(stream, list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def write_references(output):
    old = f"{output}/references/original"
    fixed = f"{output}/references/corrected"
    os.makedirs(old)
    os.makedirs(fixed)
    for sample, label, name in sample_names:
        for folder in [old, fixed]:
            shutil.copyfile(f"{directory}/references/{name}", f"{folder}/{name}")
    with open(f"{old}/SS_3_1_G90.fasta") as file:
        base = "".join(line.strip() for line in file if not line.startswith(">")).upper()
    e1, e2 = base[2452:2964], base[2964:3476]
    rc = lambda seq: seq.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]
    mids = {
        "rep3_flip_e1_e2rc.fasta": e1 + rc(e2),
        "rep3_flip_e1rc__e2.fasta": rc(e1) + e2,
        "rep3_flip_e1rc__e2rc.fasta": rc(e1) + rc(e2),
    }
    for name in mids:
        seq = base[:2452] + mids[name] + base[3476:]
        assert len(seq) == len(base) == 6941
        with open(f"{fixed}/{name}", "w") as file:
            file.write(">chr1\n" + seq + "\n")
    return old, fixed


output = output_dir
os.makedirs(output)
old_refs, new_refs = write_references(output)
beds = {}
for sample, label, name in sample_names:
    if sample not in changed:
        beds[sample] = f"{directory}/controls/{sample}.bed"

if not prepare_only:
    rows = []
    audit = []
    fiber_data = []
    for sample, label, name in sample_names:
        if sample in changed:
            if bed_dir is None:
                fastq = next(
                    f"{fastq_dir}/{sample}{ext}"
                    for ext in extensions
                    if os.path.isfile(f"{fastq_dir}/{sample}{ext}")
                )
                old_bed = align_sample(
                    sample, fastq, f"{old_refs}/{name}", f"{output}/old_reference_rerun/{sample}"
                )
                beds[sample] = align_sample(
                    sample, fastq, f"{new_refs}/{name}", f"{output}/corrected_reference/{sample}"
                )
            else:
                files = [
                    f"{bed_dir}/{sample}_reads.bam.msp.bed",
                    f"{bed_dir}/{sample}.bam.msp.bed",
                    f"{bed_dir}/{sample}/{sample}.bam.msp.bed",
                ]
                (beds[sample],) = [f for f in files if os.path.isfile(f)]

        data = get_fibers(beds[sample], size_threshold, regions)
        fiber_data.append(data)
        new_count = odds_ratio(data[0])
        historical = rep3_swap_expected[sample]
        if sample not in changed and new_count[:4] != historical:
            raise ValueError(sample)
        if bed_dir is None:
            old_count = new_count
            if sample in changed:
                old_count = odds_ratio(get_fibers(old_bed, size_threshold, regions)[0])
            a, b, c, d = historical
            rows.append(
                dict(
                    condition=label,
                    original_reference_OR=old_count[4],
                    corrected_reference_OR=new_count[4],
                    change=round(new_count[4] - old_count[4], 2),
                )
            )
            audit.append(
                dict(
                    condition=label,
                    historical_original_OR=round(a**2 / ((b + c) / 2) ** 2, 2),
                    original_reference_rerun_OR=old_count[4],
                    historical_counts_reproduced=old_count[:4] == historical,
                    historical_abcd=",".join(map(str, historical)),
                    original_rerun_abcd=",".join(map(str, old_count[:4])),
                    corrected_abcd=",".join(map(str, new_count[:4])),
                )
            )

    if bed_dir is None:
        write_table(f"{output}/original_vs_fixed_ORs.tsv", rows)
        write_table(f"{output}/historical_baseline_check.tsv", audit)

    labels = rep3_swap_labels
    coverage_ymax = 0.3 if max(np.nanmax(data[1]) for data in fiber_data) <= 0.3 else 0.9
    f_n = len(fiber_data)

    fig, ax = plt.subplots(2 * f_n, 1, gridspec_kw={"height_ratios": [2, 1] * f_n}, figsize=(4, f_n), sharex=True)

    for fei in range(f_n):
        set_style(ax[2 * fei])
        set_style(ax[2 * fei + 1])

        ax[2 * fei].set_ylim(0, coverage_ymax)
        ax[2 * fei].set_yticks([coverage_ymax])

        alpha = 0.85
        if fei == f_n - 1:
            alpha = 0.35

        counts, coverage5000, fiber_groups = fiber_data[fei]
        stat = odds_ratio(counts)[-1]

        ax[2 * fei].text(1, 0, f"{stat}", transform=ax[2 * fei].transAxes, ha="center", va="center", fontsize=8)

        ax[2 * fei].bar(range(5000), coverage5000, width=1.0, color=panel_color, alpha=alpha)

        ax[2 * fei].set_ylabel(labels[fei], rotation=0, fontsize=9, ha="right", va="center")
        ax[2 * fei].yaxis.set_label_coords(-0.28, -0.5)

        for region_start, region_end in shade_regions:
            rect = Rectangle(
                (region_start, 0),
                region_end - region_start,
                1000,
                edgecolor="grey",
                facecolor="grey",
                alpha=0.15,
                linewidth=0.05,
            )
            ax[2 * fei].add_patch(rect)

        fibers = select_fibers(fiber_groups, counts, 0.75)

        for fi, fiber in enumerate(fibers):
            data = fiber[2]

            rect = Rectangle(
                (data[0], fi), data[1], 1, edgecolor="#f0f0f0", facecolor="#f0f0f0", alpha=1, linewidth=1.00
            )
            ax[2 * fei + 1].add_patch(rect)

            for size, start in zip(data[2], data[3]):
                if size == "" or start == "":
                    continue

                if int(size) > size_threshold:
                    rect = Rectangle(
                        (data[0] + int(start), fi),
                        int(size),
                        1,
                        edgecolor=panel_color,
                        facecolor=panel_color,
                        alpha=1,
                        linewidth=1.5,
                    )
                    ax[2 * fei + 1].add_patch(rect)

        ax[2 * fei + 1].spines["left"].set_linewidth(0)
        ax[2 * fei + 1].set_xlim(2448 - 103 * 2.5, 3481 + 102 * 3)
        ax[2 * fei + 1].set_yticks([])
        ax[2 * fei + 1].yaxis.set_label_coords(-0.28, 0.5)

        ax[2 * fei + 1].set_ylim(0, max(1, len(fibers)))

    plt.subplots_adjust(hspace=0.2, left=0.30)
    plt.savefig(f"{output}/S9F_rep3_swap_msp150.svg")
    plt.savefig(f"{output}/S9F_rep3_swap_msp150.png", dpi=220)
    plt.close()
