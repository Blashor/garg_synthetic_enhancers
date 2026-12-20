import csv
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

try:
    import pybigtools
except ImportError as e:
    raise ImportError(
        "This script requires pybigtools. Install it in your Spyder/Anaconda environment with: python -m pip install pybigtools"
    ) from e

SCRIPT_DIR = Path(__file__).resolve().parent if '__file__' in globals() else Path.cwd()
BIGWIG_DIR = SCRIPT_DIR
OUTPUT_DIR = SCRIPT_DIR

SAMPLES = [
    ("Gen0", "01_Gen0"),
    ("Gen90", "02_Gen90"),
    ("GC_match", "05_GC_matched_2"),
    ("CpG_dinuc", "07_CG_dinuc_2"),
]

# Preserve established reporter intervals, including AgeI/SalI-inclusive coordinates.
REGIONS = [(2448, 3481), (2448, 2964), (2964, 3482)]
REGION_LABELS = ["Both Enhancers", "Enhancer 1", "Enhancer 2"]
EPSILON = 0.1
HEATMAP_LIMIT = 3.0  # observed values range from ~0 to +2.60 relative to Gen0
REFERENCE_LABEL = "Gen0"


def find_bw_file(prefix: str) -> Path:
    matches = sorted(BIGWIG_DIR.glob(f"{prefix}*.bw"))
    if not matches:
        raise FileNotFoundError(f"Could not find a .bw file starting with '{prefix}' in {BIGWIG_DIR}")
    return matches[0]


def detect_chrom_name(bw) -> str:
    chroms = bw.chroms()
    names = list(chroms.keys()) if isinstance(chroms, dict) else list(chroms)
    for name in ("reporter", "chr1"):
        if name in names:
            return name
    if len(names) == 1:
        return names[0]
    raise ValueError(f"Could not determine chromosome name. Available chromosomes: {names}")


def get_region_values(bw_path: Path, chrom: str, start: int, end: int) -> np.ndarray:
    with pybigtools.open(str(bw_path)) as bw:
        values = bw.values(chrom, start, end)
    cleaned = [0.0 if (v is None or (isinstance(v, float) and np.isnan(v))) else float(v) for v in values]
    return np.array(cleaned, dtype=float)


def build_heatmap_matrix():
    file_paths = [find_bw_file(prefix) for _, prefix in SAMPLES]
    labels = [label for label, _ in SAMPLES]

    with pybigtools.open(str(file_paths[0])) as ref_bw:
        chrom = detect_chrom_name(ref_bw)

    ref_file = file_paths[0]
    heatmap_matrix = []
    for path in file_paths:
        row = []
        for start, end in REGIONS:
            sample_data = get_region_values(path, chrom, start, end)
            ref_data = get_region_values(ref_file, chrom, start, end)
            log2_diff = np.log2((sample_data + EPSILON) / (ref_data + EPSILON))
            row.append(float(np.mean(log2_diff)))
        heatmap_matrix.append(row)
    return np.array(heatmap_matrix, dtype=float), labels


def save_csv(matrix: np.ndarray, labels):
    out_csv = OUTPUT_DIR / "suppdel_heatmap_values.csv"
    with open(out_csv, "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["Sample"] + REGION_LABELS)
        for label, row in zip(labels, matrix):
            writer.writerow([label] + [f"{value:.12f}" for value in row])


def plot_heatmap(matrix: np.ndarray, labels, annotate: bool, out_png: Path, out_svg: Path):
    fig_h = len(labels) * 0.5 + 2
    fig, ax = plt.subplots(figsize=(4.8, fig_h), facecolor="white")
    im = ax.imshow(matrix, aspect="auto", cmap="coolwarm", vmin=-HEATMAP_LIMIT, vmax=HEATMAP_LIMIT)
    ax.set_xticks(range(len(REGION_LABELS)))
    ax.set_xticklabels(REGION_LABELS)
    ax.set_yticks(range(len(labels)))
    ax.set_yticklabels(labels)
    ax.set_xticks(np.arange(-0.5, matrix.shape[1], 1), minor=True)
    ax.set_yticks(np.arange(-0.5, matrix.shape[0], 1), minor=True)
    ax.grid(which="minor", color="white", linestyle="-", linewidth=1.0)
    ax.tick_params(which="minor", bottom=False, left=False)
    if annotate:
        for i in range(matrix.shape[0]):
            for j in range(matrix.shape[1]):
                value = matrix[i, j]
                text_color = "white" if abs(value) > 1.3 else "black"
                ax.text(j, i, f"{value:.2f}", ha="center", va="center", color=text_color, fontsize=9)
    cbar = fig.colorbar(im, ax=ax)
    cbar.set_label("Mean log2(sample / Gen0)")
    plt.tight_layout()
    fig.savefig(out_png, dpi=300, facecolor="white", bbox_inches="tight")
    fig.savefig(out_svg, facecolor="white", bbox_inches="tight")
    plt.close(fig)


def main():
    matrix, labels = build_heatmap_matrix()
    save_csv(matrix, labels)
    plot_heatmap(matrix, labels, True, OUTPUT_DIR / "suppdel.png", OUTPUT_DIR / "suppdel.svg")
    plot_heatmap(matrix, labels, False, OUTPUT_DIR / "suppdel_no_numbers.png", OUTPUT_DIR / "suppdel_no_numbers.svg")
    print("Done. Wrote 5 output files to:", OUTPUT_DIR)


if __name__ == "__main__":
    main()
