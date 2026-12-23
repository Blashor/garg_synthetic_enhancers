"""Rep6 FEATURES ATAC-seq bigWig heatmaps — Windows / Spyder / Anaconda.

Put this Python script in the SAME DIRECTORY as all nine bigWig (.bw) files.
All five output files will be saved in that same directory.

Install the required packages into Spyder's Python environment:
    python -m pip install pybigtools numpy matplotlib seaborn

Samples, in the established Rep6 features order:
    Gen0, Gen90, O1-D, O2-D, O3-D, Z-D, 4M-D, GC-R, M-I.
Reference: Gen90.

The original quantitative method is deliberately retained:
    mean_base[log2((sample_signal + 0.1) / (Gen90_signal + 0.1))]
Missing bases are set to zero before taking ratios. Controls are reported
for QC only; they are NOT used for extra normalization.
Coordinates are 0-based and end-exclusive. Each file's chromosome name is
resolved independently ('chr1' in eight inputs, 'reporter' in M-I).

Observed signal range (these nine uploaded tracks): -2.344 to +0.719.
Heatmap color limits: -2.5 / +2.5, centered at zero.

Outputs:
    suppdel.svg                     annotated SVG heatmap
    suppdel.png                     annotated PNG heatmap (300 dpi)
    suppdel_heatmap_values.csv      numerical heatmap matrix
    suppdel_no_numbers.svg          unannotated SVG heatmap
    suppdel_no_numbers.png          unannotated PNG heatmap (300 dpi)
"""

from pathlib import Path
import csv
import sys

import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import pybigtools


# ---------------------------- SETTINGS ---------------------------------
# Same folder as script for inputs AND outputs.
SCRIPT_DIR = Path(__file__).resolve().parent if '__file__' in globals() else Path.cwd()
BIGWIG_DIR = SCRIPT_DIR
OUTPUT_DIR = SCRIPT_DIR
OUTPUT_STEM = 'suppdel'

# Regions from the original ATAC bigWig quantification script; do NOT
# adjust endpoints when switching between 'chr1' and 'reporter'.
REGIONS = [(2448, 3481), (2448, 2964), (2964, 3482)]
REGION_LABELS = ['Both Enhancers', 'Enhancer 1', 'Enhancer 2']
CONTROL_REGIONS = [(1112, 1343), (3890, 4120)]

# Order from Rep6 features plots in "Debug R Scaling Error".
# File alternatives handle '(1)' being appended to duplicate download names.
# The first existing filename for each sample is used.
SAMPLES = [
    ('Gen0', ('Gen0.bw',)),
    ('Gen90', ('Gen90.bw',)),
    ('O1-D', ('OSN1-Del.bw',)),
    ('O2-D', ('OSN2-Del.bw',)),
    ('O3-D', ('OSN3-Del.bw',)),
    ('Z-D', ('Zic3-Del.bw',)),
    ('4M-D', ('4Motif-Deletion(1).bw', '4Motif-Deletion.bw')),
    ('GC-R', ('GC-Rev(1).bw', 'GC-Rev.bw')),
    ('M-I', ('03_Motif-Insertion(1).bw', '03_Motif-Insertion.bw')),
]
REFERENCE_LABEL = 'Gen90'
EPSILON = 0.1
COLOR_RANGE = 2.5  # symmetric around zero: [-2.5, +2.5]
# -------------------------- END SETTINGS --------------------------------


def resolve_files():
    """Resolve each sample to exactly one input bigWig, preserving order."""
    found = []
    for label, candidates in SAMPLES:
        path = next((BIGWIG_DIR / name for name in candidates
                     if (BIGWIG_DIR / name).is_file()), None)
        if path is None:
            raise FileNotFoundError(
                f'Missing {label}: expected one of {candidates} '
                f'in directory {BIGWIG_DIR}'
            )
        found.append((label, path))
    if len({str(p.resolve()) for _, p in found}) != len(found):
        raise ValueError('The same bigWig is assigned to more than one sample.')
    return found


def detect_chromosome(chrom_sizes, filename):
    """Resolve variable chromosome naming across files with a clear log."""
    candidates = [c for c in ('reporter', 'chr1') if c in chrom_sizes]
    if len(candidates) != 1:
        raise ValueError(
            f'{filename}: expected exactly one of reporter or chr1; '
            f'found: {list(chrom_sizes)[:15]}'
        )
    return candidates[0]


def read_values(reader, chrom_sizes, chrom, filename, region):
    """Return full-resolution, per-base bigWig values (gaps become zeros)."""
    start, end = region
    if not (0 <= start < end <= chrom_sizes[chrom]):
        raise ValueError(
            f'{filename}: invalid interval {chrom}:{start}-{end} '
            f'(chromosome length {chrom_sizes[chrom]})'
        )
    # No 'bins' argument: exact unbinned per-base values.
    a = np.asarray(reader.values(chrom, start, end), dtype=np.float64)
    if a.shape != (end - start,):
        raise ValueError(
            f'{filename}: got shape {a.shape} at {chrom}:{start}-{end}; '
            f'expected {(end - start,)}'
        )
    a[np.isnan(a)] = 0.0
    if not np.isfinite(a).all():
        raise ValueError(f'{filename}: infinite bigWig value found')
    return a


def save_heatmap(matrix, labels, png_path, svg_path, show_numbers):
    """Save annotated or unannotated identical heatmaps, with white bg."""
    fig, ax = plt.subplots(figsize=(5.3, len(labels) * 0.5 + 2))
    sns.heatmap(
        matrix,
        yticklabels=labels,
        xticklabels=REGION_LABELS,
        center=0.0,
        vmin=-COLOR_RANGE,
        vmax=COLOR_RANGE,
        cmap='coolwarm',
        annot=show_numbers,
        fmt='.2f',
        cbar=True,
        ax=ax,
    )
    fig.tight_layout()
    fig.savefig(svg_path, bbox_inches='tight', facecolor='white')
    fig.savefig(png_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.close(fig)


def main():
    print('Python:', sys.version.split()[0])
    print('Python executable:', sys.executable)
    print('Input/output folder:', SCRIPT_DIR)
    if len(REGIONS) != len(REGION_LABELS):
        raise ValueError('REGIONS and REGION_LABELS lengths disagree')

    files = resolve_files()
    labels = [label for label, _ in files]
    if REFERENCE_LABEL not in labels:
        raise ValueError('Reference sample is not present')

    signals = {}
    control_means = {}
    for label, path in files:
        with pybigtools.open(str(path)) as bw:
            chrom_sizes = bw.chroms()
            chrom = detect_chromosome(chrom_sizes, path.name)
            print(f'  {label:6s} -> {path.name} [{chrom}]')
            signals[label] = [
                read_values(bw, chrom_sizes, chrom, path.name, region)
                for region in REGIONS
            ]
            control_means[label] = float(np.mean([
                np.mean(read_values(bw, chrom_sizes, chrom, path.name, region))
                for region in CONTROL_REGIONS
            ]))

    reference_signals = signals[REFERENCE_LABEL]
    matrix = np.empty((len(labels), len(REGIONS)), dtype=np.float64)
    for i, label in enumerate(labels):
        for j, reference in enumerate(reference_signals):
            sample = signals[label][j]
            if np.any(sample + EPSILON <= 0) or np.any(reference + EPSILON <= 0):
                raise ValueError(f'Invalid pseudocount-adjusted signal for {label}')
            # Average of per-base log2 ratios (NOT log2 of average signal).
            matrix[i, j] = float(np.mean(np.log2(
                (sample + EPSILON) / (reference + EPSILON)
            )))

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    paths = [
        OUTPUT_DIR / f'{OUTPUT_STEM}.svg',
        OUTPUT_DIR / f'{OUTPUT_STEM}.png',
        OUTPUT_DIR / f'{OUTPUT_STEM}_heatmap_values.csv',
        OUTPUT_DIR / f'{OUTPUT_STEM}_no_numbers.svg',
        OUTPUT_DIR / f'{OUTPUT_STEM}_no_numbers.png',
    ]

    with paths[2].open('w', newline='', encoding='utf-8') as fh:
        writer = csv.writer(fh)
        writer.writerow(['Sample'] + REGION_LABELS)
        for label, row in zip(labels, matrix):
            writer.writerow([label] + [f'{v:.8g}' for v in row])

    print('\nControl-region mean (QC ONLY; NOT used in normalization):')
    for label in labels:
        print(f'  {label:6s}: {control_means[label]:.6f}')
    print(f'\nMean per-base log2(signal+0.1) ratios vs {REFERENCE_LABEL}:')
    for label, row in zip(labels, matrix):
        print(f'  {label:6s}: ' + ', '.join(f'{v:+.5f}' for v in row))
    print(f'\nObserved range: {matrix.min():+.3f} to {matrix.max():+.3f}')
    if matrix.min() < -COLOR_RANGE or matrix.max() > COLOR_RANGE:
        print('WARNING: some values lie beyond the chosen color limits')

    save_heatmap(matrix, labels, paths[1], paths[0], show_numbers=True)
    save_heatmap(matrix, labels, paths[4], paths[3], show_numbers=False)

    print('\nSaved five outputs:')
    for path in paths:
        print(' ', path)
    return matrix


if __name__ == '__main__':
    main()
