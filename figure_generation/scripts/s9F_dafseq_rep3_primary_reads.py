# rep3, primary reads only

import csv
import math
import os
import subprocess
from collections import Counter

fastq_dir = "/vast/palmer/pi/garg/blake/daf_seq/fastq"
# fastq_dir = "/home/bmt26/garg/blake/daf_seq/fastq"
output = "/vast/palmer/pi/garg/blake/daf_seq/rep3_dafseq_primary"
threads = 4
check_reads = 500
min_check_spanning = 10
minimap2 = "minimap2"
ft = "ft"
keep_intermediates = False
prepare_only = False
E1 = (2452, 2964)
E2 = (2964, 3476)

extensions = ["_reads.fastq.gz", "_reads.fq", "_reads.fq.gz", ".fastq", ".fastq.gz", ".fq", ".fq.gz"]
align = [minimap2, "--MD", "-Y", "-a", "-y", "-x", "map-pb", "-t", str(threads)]
nuc_cmd = [ft, "add-nucleosomes", "-n", "60", "-c", "70", "--min-distance-added", "15", "-d", "10"]
sample_names = [
    ("003_3_rep3_g90_flip", "Gen90", "E1_E2"),
    ("002_2_rep3_flip_e2_e1", "E2 / E1", "E2_E1"),
    ("006_6_rep3_flip_e1_e2rc", "E1 / E2RC", "E1_E2RC"),
    ("004_4_rep3_flip_e1rc__e2", "E1RC / E2", "E1RC_E2"),
    ("005_5_rep3_flip_e1rc__e2rc", "E1RC / E2RC", "E1RC_E2RC"),
    ("001_1_r3g1_rep3_flip", "Gen1", "GEN1"),
]


def reverse_complement(sequence):
    return sequence.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def build_designs():
    original = {}
    for name in ["GEN90", "GEN1"]:
        with open(f"../data/rep3/primary/{name}.fasta") as file:
            original[name] = "".join(line.strip() for line in file if not line.startswith(">"))
    seq = original["GEN90"]
    e1 = seq[E1[0] : E1[1]]
    e2 = seq[E2[0] : E2[1]]
    designs = {"GEN1": original["GEN1"]}
    parts = {"E1": e1, "E2": e2, "E1RC": reverse_complement(e1), "E2RC": reverse_complement(e2)}
    for first, second in [("E1", "E2"), ("E2", "E1")]:
        for a in [first, first + "RC"]:
            for b in [second, second + "RC"]:
                designs[f"{a}_{b}"] = seq[: E1[0]] + parts[a] + parts[b] + seq[E2[1] :]
    return designs


def write_table(path, rows):
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with open(path, "w") as stream:
        writer = csv.DictWriter(stream, fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def alignment_metrics(path):
    import pysam

    counts = Counter(
        reads=0,
        mapped_primary=0,
        spans_insert=0,
        spans_flanks=0,
        aligned_query_bases=0,
        total_query_bases=0,
        matches_minus_edits=0,
    )
    seen, supplementary = set(), set()
    with pysam.AlignmentFile(str(path), "r") as stream:
        for read in stream.fetch(until_eof=True):
            if read.is_secondary:
                continue
            if read.is_supplementary:
                supplementary.add(read.query_name)
                continue
            if read.query_name in seen:
                raise ValueError(read.query_name)
            seen.add(read.query_name)
            counts["reads"] += 1
            counts["total_query_bases"] += read.query_length or 0
            if read.is_unmapped:
                continue
            counts["mapped_primary"] += 1
            counts["aligned_query_bases"] += read.query_alignment_length or 0
            errors = read.get_tag("NM") if read.has_tag("NM") else 0
            counts["matches_minus_edits"] += (read.query_alignment_length or 0) - errors
            counts["spans_insert"] += int(read.reference_start <= E1[0] and read.reference_end >= E2[1])
            counts["spans_flanks"] += int(read.reference_start <= 1600 and read.reference_end >= 3590)
    counts["reads_with_supplementary"] = len(supplementary)
    return dict(counts)


def check_samples(samples, references):
    import pysam

    directory = f"{output}/design_check"
    os.makedirs(directory)
    rows = []
    for sample in samples:
        name = sample["sample"]
        fastq = f"{directory}/{name}.fastq"
        with pysam.FastxFile(sample["fastq"]) as reads, open(fastq, "w") as file:
            for i, read in enumerate(reads):
                if i == check_reads:
                    break
                file.write(str(read) + "\n")

        scores = {}
        designs = ["GEN1"] if sample["design"] == "GEN1" else sorted(k for k in references if k != "GEN1")
        for design in designs:
            sam = f"{directory}/check.sam"
            with open(sam, "w") as file:
                subprocess.run(align + [references[design], fastq], stdout=file, check=True)
            counts = alignment_metrics(sam)
            scores[design] = (counts["spans_flanks"], counts["matches_minus_edits"])
            rows.append(dict(sample=name, expected_design=sample["design"], tested_design=design, **counts))
            os.remove(sam)

        best = max(scores.values())
        sample["audit_best_designs"] = ",".join(k for k in scores if scores[k] == best)
        sample["audit_expected_spans_flanks"] = scores[sample["design"]][0]
        if not keep_intermediates:
            os.remove(fastq)

    write_table(f"{output}/design_audit.tsv", rows)
    write_table(f"{output}/sample_reference_map.tsv", samples)
    for sample in samples:
        if (
            sample["audit_best_designs"] != sample["design"]
            or sample["audit_expected_spans_flanks"] < min_check_spanning
        ):
            raise ValueError(sample["sample"])


def convert_iupac(sam, dest, reference):
    import pysam

    counts = Counter()
    pysam.faidx(str(reference))
    with (
        pysam.AlignmentFile(str(sam), "r") as inp,
        pysam.AlignmentFile(str(dest), "wb", template=inp) as out,
        pysam.FastaFile(str(reference)) as fasta,
    ):
        refseq = fasta.fetch("chr1").upper()
        for read in inp.fetch(until_eof=True):
            if read.is_unmapped or read.is_secondary or read.is_supplementary:
                continue
            sequence = read.query_sequence.upper()
            ct, ga = [], []
            for q, p in read.get_aligned_pairs(matches_only=True):
                if refseq[p] == "C" and sequence[q] == "T":
                    ct.append(q)
                elif refseq[p] == "G" and sequence[q] == "A":
                    ga.append(q)
            denominator = len(ct) + len(ga)
            fraction = len(ct) / denominator if denominator else None
            edited = list(sequence)
            if fraction is not None and fraction > 0.9:
                for q in ct:
                    edited[q] = "Y"
                counts["CT_reads"] += 1
            elif fraction is not None and fraction < 0.1:
                for q in ga:
                    edited[q] = "R"
                counts["GA_reads"] += 1
            else:
                counts["ambiguous_or_no_conversion_reads"] += 1
            qualities = read.query_qualities
            read.query_sequence = "".join(edited)
            if qualities is not None:
                read.query_qualities = qualities
            for tag in ["MD", "NM"]:
                if read.has_tag(tag):
                    read.set_tag(tag, None)
            out.write(read)
            counts["retained_primary_reads"] += 1
    return dict(counts)


def process_sample(sample):
    import pysam

    name = sample["sample"]
    directory = f"{output}/work/{name}"
    os.makedirs(directory)
    sam = f"{directory}/raw.sam"
    iupac = f"{directory}/primary.iupac.bam"
    m6a = f"{directory}/primary.m6a.bam"
    nuc = f"{directory}/primary.nucleosomes.bam"
    bam = f"{output}/bam/{name}_reads.bam"

    with open(sam, "w") as file:
        subprocess.run(align + [sample["reference"], sample["fastq"]], stdout=file, check=True)
    counts = dict(sample=name, label=sample["label"], design=sample["design"])
    counts.update(alignment_metrics(sam))
    counts.update(convert_iupac(sam, iupac, sample["reference"]))

    subprocess.run([ft, "ddda-to-m6a", iupac, m6a], check=True)
    with open(nuc, "wb") as file:
        subprocess.run(nuc_cmd + [m6a], stdout=file, check=True)
    pysam.sort("-@", str(threads), "-o", bam, nuc)
    pysam.index(bam)
    for feature in ["msp", "m6a", "nuc"]:
        bed = f"{output}/beds/{name}_reads.bam.{feature}.bed"
        subprocess.run([ft, "extract", bam, "--" + feature, bed], check=True)
    sample["msp_bed"] = f"{output}/beds/{name}_reads.bam.msp.bed"
    if not keep_intermediates:
        for f in [sam, iupac, m6a, nuc]:
            os.remove(f)
    return counts


def parse_bed(path):
    records, seen = [], set()
    with open(path) as file:
        for line in file:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            cell = line.rstrip("\n").split("\t")
            name = cell[3]
            if name in seen:
                raise ValueError(name)
            seen.add(name)
            start, end = int(cell[1]), int(cell[2])
            sizes = [int(x) for x in cell[10].split(",") if x]
            starts = [int(x) for x in cell[11].split(",") if x]
            if len(sizes) != len(starts) or len(sizes) != int(cell[9]):
                raise ValueError(name)
            msps = [(start + offset, start + offset + size) for offset, size in zip(starts, sizes) if size > 150]
            first = any(a < E1[1] and b > E1[0] for a, b in msps)
            second = any(a < E2[1] and b > E2[0] for a, b in msps)
            category = "a" if first and second else "b" if first else "c" if second else "d"
            records.append(dict(name=name, start=start, end=end, msps=msps, amount=sum(sizes), category=category))
    return records


def legacy_stat(counts):
    denominator = (counts["b"] + counts["c"]) / 2
    return round(counts["a"] ** 2 / denominator**2, 2) if denominator else None


def select_display(records):
    import numpy as np

    eligible = [r for r in records if r["end"] - r["start"] >= 500]
    groups = {key: [r for r in eligible if r["category"] == key] for key in "abcd"}
    counts = Counter(r["category"] for r in records)
    accessible = sum(counts[k] for k in "abc")
    total = len(records)
    n = min(100, math.ceil(3 * accessible) if accessible else 10, len(eligible))
    if not n:
        return []
    on = min(accessible, n, max(1, round(n * min(0.75, 3 * accessible / total)))) if accessible else 0
    on = min(on, sum(len(groups[k]) for k in "abc"))
    off = min(len(groups["d"]), n - on)
    on = min(sum(len(groups[k]) for k in "abc"), n - off)
    available = sum(len(groups[k]) for k in "abc")
    raw = {k: on * len(groups[k]) / available if available else 0 for k in "abc"}
    quotas = {k: min(len(groups[k]), int(raw[k])) for k in "abc"}
    order = sorted("abc", key=lambda k: raw[k] - int(raw[k]), reverse=True)
    remaining = on - sum(quotas.values())
    while remaining:
        for k in order:
            if quotas[k] < len(groups[k]):
                quotas[k] += 1
                remaining -= 1
                if not remaining:
                    break
    quotas["d"] = off
    chosen = []
    for k in "abcd":
        count = quotas[k]
        if count:
            indices = np.rint(np.linspace(0, len(groups[k]) - 1, count)).astype(int)
            chosen.extend(groups[k][i] for i in indices)
    return sorted(chosen, key=lambda r: r["amount"])


def plot_dafseq(samples, output):
    import numpy as np
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection

    loaded, coverage, summary = [], [], []
    for sample in samples:
        records = parse_bed(sample["msp_bed"])
        if not records:
            raise ValueError(sample["sample"])
        depth = np.zeros(6942, dtype=np.int64)
        signal = np.zeros(6942, dtype=np.int64)
        counts = Counter(r["category"] for r in records)
        complete = Counter(r["category"] for r in records if r["start"] <= E1[0] and r["end"] >= E2[1])
        for read in records:
            a, b = max(0, read["start"]), min(6941, read["end"])
            if a < b:
                depth[a] += 1
                depth[b] -= 1
            # merge overlapping blocks per molecule to avoid double depth.
            merged = []
            for a, b in sorted(read["msps"]):
                a, b = max(0, a, read["start"]), min(6941, b, read["end"])
                if a >= b:
                    continue
                if merged and a <= merged[-1][1]:
                    merged[-1] = (merged[-1][0], max(merged[-1][1], b))
                else:
                    merged.append((a, b))
            for a, b in merged:
                signal[a] += 1
                signal[b] -= 1
        depth, signal = np.cumsum(depth)[:-1], np.cumsum(signal)[:-1]
        values = np.full(6941, np.nan)
        np.divide(signal, depth, out=values, where=depth > 0)
        loaded.append(records)
        coverage.append(values)
        summary.append(
            {
                "sample": sample["sample"],
                "label": sample["label"],
                "primary_molecules": len(records),
                **{k: counts[k] for k in "abcd"},
                "legacy_stat1": legacy_stat(counts),
                "spans_both_enhancers": sum(complete.values()),
                "spanning_only_stat1": legacy_stat(complete),
            }
        )
    write_table(f"{output}/dafseq_summary.tsv", summary)
    fig, axes = plt.subplots(12, 1, figsize=(5.4, 9), sharex=True, gridspec_kw={"height_ratios": [2, 1] * 6})
    finite = [np.nanmax(x) for x in coverage if np.any(np.isfinite(x))]
    observed = max(finite, default=0)
    ymax = 0.3 if observed <= 0.3 else max(0.9, observed * 1.03)
    for i, (sample, records, values, stats) in enumerate(zip(samples, loaded, coverage, summary)):
        top, bottom = axes[2 * i : 2 * i + 2]
        alpha = 0.35 if sample["design"] == "GEN1" else 0.85
        x = np.arange(len(values))
        top.fill_between(x, values, 0, color="#7392BE", alpha=alpha, linewidth=0)
        for a, b in [(2580, 2836), (3092, 3348)]:
            top.axvspan(a, b, color="grey", alpha=0.15, linewidth=0)
        top.set_ylim(0, ymax)
        top.set_yticks([ymax])
        top.tick_params(axis="y", labelsize=7)
        top.set_ylabel(sample["label"], rotation=0, ha="right", va="center", fontsize=9, labelpad=20)
        number = stats["legacy_stat1"]
        top.text(1.025, 0.05, "NA" if number is None else f"{number:.2f}", transform=top.transAxes, fontsize=9)
        chosen = select_display(records)
        grey, blue = [], []
        for j, r in enumerate(chosen):
            grey.append([(r["start"], j), (r["end"], j), (r["end"], j + 1), (r["start"], j + 1)])
            for a, b in r["msps"]:
                blue.append([(a, j), (b, j), (b, j + 1), (a, j + 1)])
        bottom.add_collection(PolyCollection(grey, facecolors="#f0f0f0", edgecolors="none"))
        bottom.add_collection(PolyCollection(blue, facecolors="#7392BE", edgecolors="none"))
        bottom.set_ylim(0, max(1, len(chosen)))
        bottom.set_yticks([])
        for ax in [top, bottom]:
            ax.spines[["top", "right", "bottom"]].set_visible(False)
            ax.tick_params(axis="x", bottom=False, labelbottom=False)
        top.spines["left"].set_linewidth(1.5)
        bottom.spines["left"].set_visible(False)
    axes[-1].set_xlim(2190.5, 3787)
    fig.subplots_adjust(left=0.27, right=0.88, top=0.97, bottom=0.06, hspace=0.22)
    fig.text(0.54, 0.015, "Rep3 DAF-seq; MSP >150 bp; right-hand values: legacy stat1", ha="center", fontsize=8)
    png, svg = f"{output}/rep3_dafseq_primary.png", f"{output}/rep3_dafseq_primary.svg"
    fig.savefig(png, dpi=220)
    fig.savefig(svg)
    plt.close(fig)


os.makedirs(output)
os.makedirs(f"{output}/references")
references = {}
for name, seq in build_designs().items():
    references[name] = f"{output}/references/{name}.fasta"
    with open(references[name], "w") as file:
        file.write(">chr1\n")
        for i in range(0, len(seq), 80):
            file.write(seq[i : i + 80] + "\n")

if not prepare_only:
    samples = []
    for name, label, design in sample_names:
        fastq = f"{fastq_dir}/{name}_reads.fastq"
        if not os.path.isfile(fastq):
            files = [f"{fastq_dir}/{name}{ext}" for ext in extensions if os.path.isfile(f"{fastq_dir}/{name}{ext}")]
            (fastq,) = files
        samples.append(dict(sample=name, label=label, design=design, fastq=fastq, reference=references[design]))

    check_samples(samples, references)
    os.makedirs(f"{output}/bam")
    os.makedirs(f"{output}/beds")
    rows = []
    for sample in samples:
        rows.append(process_sample(sample))
    write_table(f"{output}/alignment_qc.tsv", rows)
    write_table(f"{output}/sample_reference_map.tsv", samples)
    plot_dafseq(samples, output)
