"""Corrected Replicate 3 mESC GC/CpG series — ATAC-seq bigWig heatmaps vs Gen0.

Usage:
    1. Put this file in the same folder as the four bigWigs.
    2. Install: python -m pip install pybigtools numpy matplotlib
    3. Run the file in Spyder (F5).

Produces 5 files in the same folder:
    suppdel.png / suppdel.svg                 (annotated)
    suppdel_no_numbers.png / .svg             (no cell numbers)
    suppdel_heatmap_values.csv                (full-precision matrix)

Established regions are intentionally unchanged and include the cloning-site
sequences (AgeI / SalI) used throughout the study.
"""

from pathlib import Path
import csv
import numpy as np
import matplotlib.pyplot as plt

try:
    import pybigtools
except ImportError as exc:
    raise ImportError(
        'pybigtools is required. In Anaconda Prompt, run: '
        'python -m pip install pybigtools'
    ) from exc

SCRIPT_DIR = Path(__file__).resolve().parent if '__file__' in globals() else Path.cwd()

# (Plot label, beginning of input bigWig filename), in qPCR sample order.
# Prefix matching accommodates upload suffixes such as '(4)' on Gen0/Gen90.
SAMPLES = [
    ('Gen0', '01_Gen0'),
    ('Gen90', '02_Gen90'),
    ('GC_match', '04_GC_matched_1'),
    ('CpG_dinuc', '12_CG_dinuc_2'),
]

# 0-based half-open coordinates, EXACTLY preserved from prior analyses:
REGIONS = [
    (2448, 3481),  # Both Enhancers: 1,033 bases
    (2448, 2964),  # Enhancer 1: 516 bases
    (2964, 3482),  # Enhancer 2: 518 bases
]
REGION_LABELS = ['Both Enhancers', 'Enhancer 1', 'Enhancer 2']
REFERENCE_LABEL = 'Gen0'
EPSILON = 0.1
COLOR_LIMIT = 3.0  # observed range: 0.00 to +2.773, Gen0 reference


def find_bw(prefix):
    matches = sorted(SCRIPT_DIR.glob(prefix + '*.bw'))
    if not matches:
        raise FileNotFoundError('Missing bigWig starting with %r in %s' % (prefix, SCRIPT_DIR))
    if len(matches) > 1:
        raise ValueError('Ambiguous files for %r: %s. Keep one matching bigWig per sample.' %
                         (prefix, ', '.join(str(x.name) for x in matches)))
    return matches[0]


def chrom_for(bw):
    available = bw.chroms()
    for preferred in ('reporter', 'chr1'):
        if preferred in available:
            return preferred
    if len(available) == 1:
        return next(iter(available))
    raise ValueError('Cannot identify reporter chromosome among: ' + repr(available))


def get_signal(bw, chrom, start, end):
    # pybigtools reads base-resolution values by default, with no binning.
    val = np.asarray(bw.values(chrom, start, end), dtype=np.float64)
    if val.shape != (end - start,):
        raise ValueError('Unexpected signal array length for %s:%s-%s' % (chrom, start, end))
    return np.nan_to_num(val, nan=0.0, posinf=0.0, neginf=0.0)


def calculate_matrix(paths):
    # Each file can independently use 'reporter' or 'chr1'.
    all_signals = []
    for label, _ in SAMPLES:
        path = paths[label]
        with pybigtools.open(str(path)) as bw:
            chrom = chrom_for(bw)
            print('%-10s  %s  [%s]' % (label, path.name, chrom))
            signals = [get_signal(bw, chrom, s, e) for s, e in REGIONS]
            all_signals.append(signals)

    reference_signals = all_signals[0]  # Gen0
    matrix = np.empty((len(SAMPLES), len(REGIONS)), dtype=float)
    for i, signals in enumerate(all_signals):
        for j, sample in enumerate(signals):
            reference = reference_signals[j]
            # Preserve prior method: mean of per-base log2 ratios,
            # NOT log2 of the ratio of region mean signals.
            matrix[i, j] = np.mean(np.log2((sample + EPSILON) /
                                             (reference + EPSILON)))
    return matrix


def write_csv(matrix):
    output = SCRIPT_DIR / 'suppdel_heatmap_values.csv'
    with output.open('w', newline='', encoding='utf-8') as fh:
        writer = csv.writer(fh)
        writer.writerow(['Sample'] + REGION_LABELS)
        for (label, _), row in zip(SAMPLES, matrix):
            writer.writerow([label] + [format(value, '.12f') for value in row])
    return output


def save_heatmap(matrix, annotate):
    labels = [label for label, _ in SAMPLES]
    fig, ax = plt.subplots(figsize=(5.2, 4.1), facecolor='white')
    image = ax.imshow(matrix, cmap='coolwarm', vmin=-COLOR_LIMIT,
                      vmax=COLOR_LIMIT, aspect='auto', interpolation='nearest')
    ax.set_xticks(np.arange(len(REGION_LABELS)))
    ax.set_xticklabels(REGION_LABELS)
    ax.set_yticks(np.arange(len(labels)))
    ax.set_yticklabels(labels)
    ax.set_xticks(np.arange(-0.5, matrix.shape[1], 1), minor=True)
    ax.set_yticks(np.arange(-0.5, matrix.shape[0], 1), minor=True)
    ax.grid(which='minor', color='white', linewidth=1.25)
    ax.tick_params(axis='both', which='minor', bottom=False, left=False)
    if annotate:
        for i in range(matrix.shape[0]):
            for j in range(matrix.shape[1]):
                value = matrix[i, j]
                color = 'white' if abs(value) > 1.4 else 'black'
                ax.text(j, i, f'{value:.2f}', ha='center', va='center',
                        fontsize=10, color=color)
    cbar = fig.colorbar(image, ax=ax, fraction=0.045, pad=0.06)
    cbar.set_label('Mean log2(signal / Gen0)')
    cbar.set_ticks([-3, -2, -1, 0, 1, 2, 3])
    fig.tight_layout()
    stem = 'suppdel' if annotate else 'suppdel_no_numbers'
    svg = SCRIPT_DIR / (stem + '.svg')
    png = SCRIPT_DIR / (stem + '.png')
    fig.savefig(svg, facecolor='white', bbox_inches='tight')
    fig.savefig(png, dpi=300, facecolor='white', bbox_inches='tight')
    plt.close(fig)
    return svg, png


def main():
    plt.rcParams['svg.fonttype'] = 'none'  # keep SVG text editable
    paths = {label: find_bw(prefix) for label, prefix in SAMPLES}
    matrix = calculate_matrix(paths)
    write_csv(matrix)
    save_heatmap(matrix, annotate=True)
    save_heatmap(matrix, annotate=False)
    print('\nGen0-referenced ATAC-seq log2 heatmap values:')
    for (label, _), row in zip(SAMPLES, matrix):
        print('%-10s: %s' % (label, ', '.join(f'{x:+.4f}' for x in row)))
    print('\nSaved 5 files to', SCRIPT_DIR)


if __name__ == '__main__':
    main()
