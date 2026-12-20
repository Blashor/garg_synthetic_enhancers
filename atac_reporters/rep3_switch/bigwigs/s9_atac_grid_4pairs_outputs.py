"""ATAC-seq reporter bigWig comparison heatmap: Windows / Anaconda / Spyder.

Install from Anaconda Prompt (in the same environment as Spyder):
    python -m pip install pybigtools

The numerical calculation is preserved from s9_atac_grid_suppdel.py:
    mean_over_bases(log2((sample_signal + 0.1) / (90_90_signal + 0.1)))

Uncovered bases (NaN in a bigWig) are treated as signal=0, as in the
original script. Control-region means are printed for QC but are NOT used
to normalize the heatmap, matching the original uncommented code.

These four supplied tracks all contain a chromosome called "reporter"
(length 6,941 bp). Coordinates are zero-based, end-exclusive.
The heatmap display limits [-3.5, +3.5] were chosen after inspecting
the four supplied files (lowest observed value: approximately -3.42).
"""

from pathlib import Path
import csv
import sys

import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import pybigtools


# ---------------------- EDIT THIS SECTION -------------------------------
# Place this .py file in the SAME folder as the .bw files.
# All five output files are also saved into that same folder.
# In Spyder, run the full file (F5), rather than a selected code block.
SCRIPT_DIR = Path(__file__).resolve().parent if '__file__' in globals() else Path.cwd()
BIGWIG_DIR = SCRIPT_DIR
OUTPUT_DIR = SCRIPT_DIR
OUTPUT_STEM = 'suppdel'

# Same three genomic intervals as the original, but these particular
# bigWigs name the custom chromosome 'reporter' (not 'chr1').
# Coordinates are 0-based, half-open (start inclusive, end exclusive).
REGIONS = [
    ('reporter', 2448, 3481),
    ('reporter', 2448, 2964),
    ('reporter', 2964, 3482),
]
REGION_LABELS = ['Both Enhancers', 'Enhancer 1', 'Enhancer 2']

CONTROL_REGIONS = [
    ('reporter', 1112, 1343),
    ('reporter', 3890, 4120),
]

# Sample row order: same order as the supplied, numbered input files.
# 90_90 is the G90/G90 baseline. Labels show the two enhancer generations.
SAMPLE_FILES = [
    '01_90_90.bw',
    '02_90_1.bw',
    '03_1_90.bw',
    '04_1_1.bw',
]
SAMPLE_LABELS = ['90_90', '90_1', '1_90', '1_1']
REFERENCE_FILENAME = '01_90_90.bw'

EPSILON = 0.1
COLOR_RANGE = 3.5  # measured range approx [-3.42, 0]; show [-3.5, +3.5]
# -------------------- END EDIT SECTION ---------------------------------


def get_region_values(reader, chrom_lengths, region, filename):
    """Read exact per-base signal; replace uncovered (NaN) positions with 0."""
    chrom, start, end = region
    if chrom not in chrom_lengths:
        raise ValueError(
            f'{filename}: chromosome {chrom!r} not found. '
            f'Available chromosomes: {list(chrom_lengths)[:10]}'
        )
    if start < 0 or end <= start or end > chrom_lengths[chrom]:
        raise ValueError(
            f'{filename}: invalid region {chrom}:{start}-{end}; '
            f'chromosome length is {chrom_lengths[chrom]}'
        )

    # No 'bins' argument: pybigtools returns one exact signal value per base.
    values = np.asarray(reader.values(chrom, start, end), dtype=np.float64)
    if values.shape != (end - start,):
        raise ValueError(
            f'{filename}: {chrom}:{start}-{end} returned {values.shape}; '
            f'expected {(end - start,)}'
        )
    values[np.isnan(values)] = 0.0  # preserve original missing-data treatment
    if not np.isfinite(values).all():
        raise ValueError(f'{filename}: non-finite signal encountered in {region}')
    return values


def short_label(filename):
    """Readable filename for printed QC."""
    return Path(filename).stem


def main():
    print('Python:', sys.version.split()[0])
    print('Python executable:', sys.executable)
    print('BigWig directory:', BIGWIG_DIR.resolve())

    if len(REGIONS) != len(REGION_LABELS):
        raise ValueError('REGIONS and REGION_LABELS must have the same length')
    if len(SAMPLE_FILES) != len(SAMPLE_LABELS):
        raise ValueError('SAMPLE_FILES and SAMPLE_LABELS must have the same length')
    if not BIGWIG_DIR.is_dir():
        raise FileNotFoundError(
            f'Cannot find bigWig directory: {BIGWIG_DIR}\n'
            'Put the script in the same folder as the bigWig files.'
        )

    filenames = list(dict.fromkeys(SAMPLE_FILES + [REFERENCE_FILENAME]))
    missing = [f for f in filenames if not (BIGWIG_DIR / f).is_file()]
    if missing:
        raise FileNotFoundError(
            'Missing bigWig file(s) in BIGWIG_DIR:\n  '
            + '\n  '.join(missing)
            + '\nPut this script in the bigWig folder, and verify SAMPLE_FILES filenames.'
        )

    # Read each bigWig file only once, including all regions/control regions.
    signals = {}
    control_means = {}
    for filename in filenames:
        path = BIGWIG_DIR / filename
        print('Reading:', path.name)
        with pybigtools.open(str(path)) as reader:
            chrom_lengths = reader.chroms()
            signals[filename] = [
                get_region_values(reader, chrom_lengths, region, filename)
                for region in REGIONS
            ]
            # Means of each of two control regions, then mean of those means,
            # matching the original script. These do NOT affect the heatmap.
            control_means[filename] = float(np.mean([
                np.mean(get_region_values(reader, chrom_lengths, region, filename))
                for region in CONTROL_REGIONS
            ]))

    # Original formula: mean of *per-base* log2 ratios, NOT log2 of the
    # ratio of the region means. This distinction matters mathematically.
    heatmap_matrix = np.empty((len(SAMPLE_FILES), len(REGIONS)), dtype=float)
    for row, filename in enumerate(SAMPLE_FILES):
        for col, reference_signal in enumerate(signals[REFERENCE_FILENAME]):
            sample_signal = signals[filename][col]
            if np.any(sample_signal + EPSILON <= 0) or np.any(reference_signal + EPSILON <= 0):
                raise ValueError('Nonpositive pseudocount-adjusted signal; cannot take log2')
            log2_ratio = np.log2(
                (sample_signal + EPSILON) / (reference_signal + EPSILON)
            )
            heatmap_matrix[row, col] = np.mean(log2_ratio)

    labels = SAMPLE_LABELS
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    csv_file = OUTPUT_DIR / f'{OUTPUT_STEM}_heatmap_values.csv'
    with csv_file.open('w', newline='', encoding='utf-8') as outfile:
        writer = csv.writer(outfile)
        writer.writerow(['Sample'] + REGION_LABELS)
        for label, row in zip(labels, heatmap_matrix):
            writer.writerow([label] + [f'{v:.8g}' for v in row])

    print('\nControl-region mean signal (QC ONLY; not used for heatmap):')
    for filename in SAMPLE_FILES:
        print(f'  {short_label(filename):12s} {control_means[filename]:.6g}')
    print('\nHeatmap log2 ratios (rows = samples, columns = regions):')
    for name, row in zip(labels, heatmap_matrix):
        print(f'  {name:8s}', '  '.join(f'{val:+.5f}' for val in row))
    observed_min, observed_max = np.min(heatmap_matrix), np.max(heatmap_matrix)
    print(f'Observed range: [{observed_min:.3f}, {observed_max:.3f}]')
    if observed_min < -COLOR_RANGE or observed_max > COLOR_RANGE:
        print('WARNING: one or more heatmap cells exceed the chosen color range')

    # Save both annotated and unannotated heatmaps at identical scale.
    # Symmetric ±3.5 covers all 12 observed entries without clipping.
    svg_file = OUTPUT_DIR / f'{OUTPUT_STEM}.svg'
    png_file = OUTPUT_DIR / f'{OUTPUT_STEM}.png'
    svg_no_numbers = OUTPUT_DIR / f'{OUTPUT_STEM}_no_numbers.svg'
    png_no_numbers = OUTPUT_DIR / f'{OUTPUT_STEM}_no_numbers.png'

    save_heatmap(heatmap_matrix, labels, svg_file, png_file, annotate=True)
    save_heatmap(heatmap_matrix, labels, svg_no_numbers, png_no_numbers, annotate=False)
    print('\nSaved these five files:')
    for file in [svg_file, png_file, csv_file, svg_no_numbers, png_no_numbers]:
        print(f'  {file}')


def save_heatmap(heatmap_matrix, labels, svg_file, png_file, annotate):
    """Plot with or without numbers in cells, keeping all other styling identical."""
    fig, ax = plt.subplots(figsize=(4.8, len(SAMPLE_FILES) * 0.5 + 2))
    sns.heatmap(
        heatmap_matrix,
        yticklabels=labels,
        xticklabels=REGION_LABELS,
        center=0.0,
        vmin=-COLOR_RANGE,
        vmax=COLOR_RANGE,
        cmap='coolwarm',
        annot=annotate,
        fmt='.2f',
        cbar=True,
        ax=ax,
    )
    fig.tight_layout()
    fig.savefig(svg_file, bbox_inches='tight', facecolor='white')
    fig.savefig(png_file, dpi=300, bbox_inches='tight', facecolor='white')
    plt.show()


if __name__ == '__main__':
    main()
