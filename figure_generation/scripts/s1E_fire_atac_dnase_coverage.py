# no downsampling; venn is exclusive genomic bp coverage
# bedtools and matplotlib-venn required

import subprocess
import tempfile
from collections import Counter
import os

import matplotlib.pyplot as plt

from matplotlib_venn import venn3

fire_bed = "../data/3runs-FDR-FIRE-peaks.bed"
dnase_bed = "../data/SRX188657.05_DNASE.bed"
atac_bed = "../data/SRX4401197.05_ATAC.bed"
outdir = "../figures"
min_fire_fraction = 0


def run(command, output):
    with open(output, "w") as handle:
        subprocess.run(command, check=True, stdout=handle, text=True)


def clean_bed(source, destination, keep_columns=3):
    count = 0
    with open(source) as infile, open(destination, "w") as outfile:
        for line in infile:
            stripped = line.strip()
            if not stripped or stripped.startswith(("#", "track", "browser")):
                continue

            fields = stripped.split("\t")
            outfile.write("\t".join(fields[:keep_columns]) + "\n")
            count += 1
    return count


def sort_and_merge(source, sorted_path, merged_path):
    run(["bedtools", "sort", "-i", str(source)], output=sorted_path)
    run(["bedtools", "merge", "-i", str(sorted_path)], output=merged_path)


def annotate_fire(
    fire_sorted,
    dnase_merged,
    atac_merged,
    min_fire_fraction,
    temporary_dir,
    output_path,
):
    dnase_counts = f"{temporary_dir}/fire_with_dnase_count.bed"

    for a, b, dest in [(fire_sorted, dnase_merged, dnase_counts), (dnase_counts, atac_merged, output_path)]:
        command = ["bedtools", "intersect", "-c", "-a", a, "-b", b]
        if min_fire_fraction > 0:
            command.extend(["-f", str(min_fire_fraction)])
        run(command, dest)

    categories = Counter()
    with open(output_path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            dnase_hit = int(fields[-2]) > 0
            atac_hit = int(fields[-1]) > 0
            if dnase_hit and atac_hit:
                categories["Both"] += 1
            elif dnase_hit:
                categories["DNase only"] += 1
            elif atac_hit:
                categories["ATAC only"] += 1
            else:
                categories["Neither"] += 1
    return categories


def basepair_venn_counts(
    fire_merged,
    dnase_merged,
    atac_merged,
    output_path,
):
    run(
        [
            "bedtools",
            "multiinter",
            "-i",
            str(fire_merged),
            str(dnase_merged),
            str(atac_merged),
        ],
        output=output_path,
    )

    counts = Counter()
    with open(output_path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            length = int(fields[2]) - int(fields[1])
            membership = "".join(fields[-3:])
            counts[membership] += length
    return counts


def plot_fire_support(categories, output_path):
    order = ["Neither", "DNase only", "ATAC only", "Both"]
    values = [categories[label] for label in order]
    colors = ["#BDBDBD", "#4C78A8", "#F58518", "#6F4E7C"]
    total = sum(values)

    fig, ax = plt.subplots(figsize=(7, 4.8))
    bars = ax.bar(order, values, color=colors, width=0.72)
    for bar, value in zip(bars, values):
        percentage = 100 * value / total if total else 0
        ax.text(
            bar.get_x() + bar.get_width() / 2,
            bar.get_height(),
            f"{value:,}\n({percentage:.1f}%)",
            ha="center",
            va="bottom",
            fontsize=9,
        )

    ax.set_ylabel("Number of FIRE intervals")
    ax.set_title("Accessibility support among FIRE peaks\n(no downsampling)")
    ax.spines[["right", "top"]].set_visible(False)
    ax.grid(axis="y", alpha=0.2)
    ax.margins(y=0.18)
    fig.tight_layout()
    fig.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_basepair_venn(counts, output_path):
    # matplotlib-venn tuple order: A, B, AB, C, AC, BC, ABC.
    subset_keys = ["100", "010", "110", "001", "101", "011", "111"]
    values_mb = [counts[key] / 1_000_000 for key in subset_keys]

    fig, ax = plt.subplots(figsize=(7, 7))
    diagram = venn3(
        subsets=tuple(values_mb),
        set_labels=("FIRE", "DNase", "ATAC"),
        ax=ax,
    )
    for subset_id, value in zip(subset_keys, values_mb):
        label = diagram.get_label_by_id(subset_id)
        if label is not None:
            label.set_text(f"{value:.2f} Mb")
    ax.set_title("Exclusive genomic coverage (mm10)\n(no interval-count matching)")
    fig.tight_layout()
    fig.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def write_summary(
    path,
    input_counts,
    categories,
    venn_counts,
):
    with open(path, "w") as handle:
        handle.write("section\tcategory\tvalue\tunit\n")
        for label, value in input_counts.items():
            handle.write(f"input\t{label}\t{value}\tintervals\n")
        for label in ["Neither", "DNase only", "ATAC only", "Both"]:
            handle.write(f"FIRE_support\t{label}\t{categories[label]}\tintervals\n")
        for membership in ["100", "010", "110", "001", "101", "011", "111"]:
            handle.write(f"exclusive_coverage\t{membership}\t{venn_counts[membership]}\tbp\n")


def main():
    os.makedirs(outdir, exist_ok=True)
    with tempfile.TemporaryDirectory() as directory:
        input_counts = {}
        merged = {}
        sorted_beds = {}
        for name, f in [("FIRE", fire_bed), ("DNase", dnase_bed), ("ATAC", atac_bed)]:
            clean = f"{directory}/{name}.bed"
            sorted_bed = f"{directory}/{name}.sorted.bed"
            merged_bed = f"{directory}/{name}.merged.bed"
            input_counts[name] = clean_bed(f, clean)
            sort_and_merge(clean, sorted_bed, merged_bed)
            sorted_beds[name] = sorted_bed
            merged[name] = merged_bed
        categories = annotate_fire(
            sorted_beds["FIRE"],
            merged["DNase"],
            merged["ATAC"],
            min_fire_fraction,
            directory,
            f"../data/FIRE_accessibility_annotations.bed",
        )
        venn_counts = basepair_venn_counts(
            merged["FIRE"], merged["DNase"], merged["ATAC"], f"../data/exclusive_coverage_multiinter.bed"
        )
    plot_fire_support(categories, f"{outdir}/FIRE_accessibility_support.png")
    plot_basepair_venn(venn_counts, f"{outdir}/FIRE_DNase_ATAC_coverage_venn.png")
    write_summary(f"{outdir}/FIRE_DNase_ATAC_summary.tsv", input_counts, categories, venn_counts)


main()
