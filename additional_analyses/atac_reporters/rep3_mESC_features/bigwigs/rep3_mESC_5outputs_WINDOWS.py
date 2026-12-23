"""Rep3 mESC ATAC-seq bigWig heatmaps — native Windows / Spyder / Anaconda.

Put this .py file in the SAME FOLDER as the eight input .bw files.
All five output files will be saved in that folder. Run the script with F5.

Install once into Spyder's Python environment (using Anaconda Prompt):
    python -m pip install pybigtools numpy matplotlib seaborn

Established sample order from "Debug R Scaling Error":
    Gen0, Gen90, ON-D, OSN-D, 2M-D, 4M-D, GC-R, M-I.
    2M-D is the 400-900 deletion construct.
Reference: Gen90.

Quantification is unchanged from the prior heatmaps:
    mean over genomic bases of log2((sample_signal + 0.1) /
                                    (Gen90_signal  + 0.1))
Each missing genomic base is represented as zero before taking ratios.
Control intervals are evaluated for QC, NOT used for normalization.
Coordinates are zero-based with end-exclusive ends.
Chromosome name is detected independently for each bigWig ('reporter' or 'chr1').

Observed values in eight uploaded bigWigs: -2.873 to +0.322.
Heatmap color limits: -3 / +3, centered at zero.

Output files:
    suppdel.svg                     annotated SVG heatmap
    suppdel.png                     annotated PNG heatmap (300 dpi)
    suppdel_heatmap_values.csv      numerical matrix, full precision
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


# ----------------------------- SETTINGS --------------------------------
# Input and output folders: always the folder containing this script.
SCRIPT_DIR = Path(__file__).resolve().parent if '__file__' in globals() else Path.cwd()
BIGWIG_DIR = SCRIPT_DIR
OUTPUT_DIR = SCRIPT_DIR
OUTPUT_STEM = 'suppdel'

# Preserve the previous enhancer coordinates and column order exactly.
REGIONS = [(2448, 3481), (2448, 2964), (2964, 3482)]
REGION_LABELS = ['Both Enhancers', 'Enhancer 1', 'Enhancer 2']
CONTROL_REGIONS = [(1112, 1343), (3890, 4120)]

# Match the Rep3 mESC sequence from "Debug R Scaling Error".
# The (1) alternatives account for duplicate-filename suffixes on uploads.
# The first existing candidate for each sample is selected.
SAMPLES = [
    ('Gen0',  ('01_Gen0(1).bw', '01_Gen0.bw')),
    ('Gen90', ('02_Gen90(1).bw', '02_Gen90.bw')),
    ('ON-D',  ('03_ONDel.bw',)),
    ('OSN-D', ('04_OSNDel.bw',)),
    ('2M-D',  ('05_2Motif-Deletion.bw',)),  # 400-900 deletion
    ('4M-D',  ('06_4Motif-Deletion.bw',)),
    ('GC-R',  ('07_GC-reversion.bw',)),
    ('M-I',   ('08_Motif-Insertion.bw',)),
]
REFERENCE_LABEL = 'Gen90'
EPSILON = 0.1
COLOR_RANGE = 3.0             # symmetric limits [-3, +3]
# --------------------------- END SETTINGS ------------------------------


def resolve_files():
    """Match each label to a unique file in the declared row order."""
    resolved = []
    for label, candidates in SAMPLES:
        path = next((BIGWIG_DIR / name for name in candidates
                     if (BIGWIG_DIR / name).is_file()), None)
        if path is None:
            raise FileNotFoundError(
                f'Missing {label}; expected one of {candidates} in {BIGWIG_DIR}'
            )
        resolved.append((label, path))
    if len({str(path.resolve()) for _, path in resolved}) != len(resolved):
        raise ValueError('One bigWig file was assigned to multiple samples.')
    return resolved


def detect_chromosome(chrom_sizes, filename):
    """Handle either naming convention without altering genomic positions."""
    matches = [c for c in ('reporter', 'chr1') if c in chrom_sizes]
    if len(matches) != 1:
        raise ValueError(
            f'{filename}: need exactly one of reporter or chr1, found '
            f'{list(chrom_sizes)[:15]}'
        )
    return matches[0]


def get_region_values(bw, chrom_sizes, chrom, filename, region):
    """Read exact per-base signal and replace bigWig gaps (NaN) with 0."""
    start, end = region
    if not (0 <= start < end <= chrom_sizes[chrom]):
        raise ValueError(
            f'{filename}: region {chrom}:{start}-{end} is outside chromosome '
            f'length {chrom_sizes[chrom]}'
        )
    # No 'bins' argument: return exact values for every genomic base.
    values = np.asarray(bw.values(chrom, start, end), dtype=np.float64)
    if values.shape != (end - start,):
        raise ValueError(
            f'{filename}: unexpected signal shape {values.shape} at '
            f'{chrom}:{start}-{end}'
        )
    values[np.isnan(values)] = 0.0
    if not np.isfinite(values).all():
        raise ValueError(f'{filename}: infinite values in {chrom}:{start}-{end}')
    return values


def save_heatmap(matrix, labels, svg_path, png_path, show_numbers):
    """Export visually equivalent heatmaps, with or without cell numbers."""
    fig, ax = plt.subplots(figsize=(5.3, len(labels) * 0.5 + 2), facecolor='white')
    sns.heatmap(
        matrix,
        yticklabels=labels,
        xticklabels=REGION_LABELS,
        vmin=-COLOR_RANGE,
        vmax=COLOR_RANGE,
        center=0.0,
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
    print('Executable:', sys.executable)
    print('Folder:', SCRIPT_DIR)
    if len(REGIONS) != len(REGION_LABELS):
        raise ValueError('REGIONS and REGION_LABELS must match in length.')

    files = resolve_files()
    labels = [label for label, _ in files]
    if REFERENCE_LABEL not in labels:
        raise ValueError('Gen90 reference was not found in SAMPLES.')

    signals = {}
    control_means = {}
    for label, path in files:
        with pybigtools.open(str(path)) as bw:
            chrom_sizes = bw.chroms()
            chrom = detect_chromosome(chrom_sizes, path.name)
            print(f'  {label:6s} <- {path.name} [{chrom}]')
            signals[label] = [
                get_region_values(bw, chrom_sizes, chrom, path.name, region)
                for region in REGIONS
            ]
            control_means[label] = float(np.mean([
                np.mean(get_region_values(bw, chrom_sizes, chrom, path.name, region))
                for region in CONTROL_REGIONS
            ]))

    reference = signals[REFERENCE_LABEL]
    matrix = np.empty((len(labels), len(REGIONS)), dtype=np.float64)
    for row_idx, label in enumerate(labels):
        for col_idx, ref_signal in enumerate(reference):
            sample_signal = signals[label][col_idx]
            if np.any(sample_signal + EPSILON <= 0) or np.any(ref_signal + EPSILON <= 0):
                raise ValueError(f'{label}: signal plus pseudocount is not positive.')
            # IMPORTANT: mean(log2(per-base ratio)); NOT log2(mean signals).
            matrix[row_idx, col_idx] = float(np.mean(np.log2(
                (sample_signal + EPSILON) / (ref_signal + EPSILON)
            )))

    paths = [
        OUTPUT_DIR / f'{OUTPUT_STEM}.svg',
        OUTPUT_DIR / f'{OUTPUT_STEM}.png',
        OUTPUT_DIR / f'{OUTPUT_STEM}_heatmap_values.csv',
        OUTPUT_DIR / f'{OUTPUT_STEM}_no_numbers.svg',
        OUTPUT_DIR / f'{OUTPUT_STEM}_no_numbers.png',
    ]
    with paths[2].open('w', newline='', encoding='utf-8') as handle:
        writer = csv.writer(handle)
        writer.writerow(['Sample'] + REGION_LABELS)
        for label, row in zip(labels, matrix):
            writer.writerow([label] + [f'{v:.12g}' for v in row])

    print('\nControl means (QC ONLY; not used for normalization):')
    for label in labels:
        print(f'  {label:6s} = {control_means[label]:.6f}')
    print(f'\nMean per-base log2 ratios to {REFERENCE_LABEL}:')
    for label, row in zip(labels, matrix):
        print(f'  {label:6s}: ' + ', '.join(f'{v:+.5f}' for v in row))
    print(f'\nObserved range: {matrix.min():+.3f} to {matrix.max():+.3f}')
    if np.max(np.abs(matrix)) > COLOR_RANGE:
        print('WARNING: heatmap has values beyond configured color limits.')

    save_heatmap(matrix, labels, paths[0], paths[1], show_numbers=True)
    save_heatmap(matrix, labels, paths[3], paths[4], show_numbers=False)

    print('\nSaved five output files:')
    for path in paths:
        print(' ', path)
    return matrix


if __name__ == '__main__':
    main()
