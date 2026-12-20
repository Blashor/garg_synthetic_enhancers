"""Rep6 mESC ATAC-seq bigWig enhancer heatmap, for Windows / Spyder / Anaconda.

Place this script in the SAME directory as the five input .bw files.
All five output files will be written into the same directory.

Install in Spyder's Python environment (from Anaconda Prompt):
    python -m pip install pybigtools numpy matplotlib seaborn

Calculation (unchanged from the original experiment's script):
    mean over bases [log2((sample_signal + 0.1) / (Gen90_signal + 0.1))]
Missing base-level signal is assigned 0. Control-region means are printed for
quality control but NOT used to normalize the heatmap (as in original script).

NOTE: These specific bigWigs use two different sequence names. Gen0, Gen90,
and Motif-Insertion use 'reporter'; Motif-Deletion and GC-Rev use 'chr1'.
Both types contain signal over 0-6941, including all selected intervals.
This script uses the observed sequence name for each individual file.
Coordinates are zero-based and end-exclusive.

Observed log2 heatmap range with these files: about -2.60 to +0.20.
Symmetric plot limits are set to -3 / +3 (no clipping).
"""

from pathlib import Path
import csv
import sys

import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import pybigtools


# ------------------------------ SETTINGS --------------------------------
# Put this script next to the .bw files. Output files go in that same folder.
SCRIPT_DIR = Path(__file__).resolve().parent if '__file__' in globals() else Path.cwd()
BIGWIG_DIR = SCRIPT_DIR
OUTPUT_DIR = SCRIPT_DIR
OUTPUT_STEM = 'suppdel'  # preserves filenames from the previous 5-output script

# Original 3 regions, preserving their original boundaries exactly.
# The chromosome / sequence name is assigned PER FILE below.
REGIONS = [(2448, 3481), (2448, 2964), (2964, 3482)]
REGION_LABELS = ['Both Enhancers', 'Enhancer 1', 'Enhancer 2']
CONTROL_REGIONS = [(1112, 1343), (3890, 4120)]

# Order established for the Rep6 mESC series in the prior plotting work:
# Gen0, Gen90, 4M-D, GC-R, M-I (not alphabetical order).
SAMPLE_FILES = [
    '01_Gen0.bw',
    '02_Gen90.bw',
    '4Motif-Deletion.bw',
    'GC-Rev.bw',
    '03_Motif-Insertion.bw',
]
SAMPLE_LABELS = ['Gen0', 'Gen90', '4M-D', 'GC-R', 'M-I']

# Preserve earlier bigWig heatmaps' G90 reference convention.
# To compare everything to Gen0 instead, change this to '01_Gen0.bw'.
REFERENCE_FILENAME = '02_Gen90.bw'

# Per-file names confirmed from the uploaded bigWigs. All have signal across
# 0..6941 despite the differing names / reported chromosome lengths.
CHROM_BY_FILE = {
    '01_Gen0.bw': 'reporter',
    '02_Gen90.bw': 'reporter',
    '4Motif-Deletion.bw': 'chr1',
    'GC-Rev.bw': 'chr1',
    '03_Motif-Insertion.bw': 'reporter',
}

EPSILON = 0.1
COLOR_RANGE = 3.0  # symmetric limits: [-3.0, +3.0]
# ----------------------------- END SETTINGS -----------------------------


def read_values(reader, chrom_lengths, filename, region):
    """Return an exact signal value per base, treating gaps as zero."""
    chrom = CHROM_BY_FILE[filename]
    start, end = region
    if chrom not in chrom_lengths:
        raise ValueError(
            f'{filename}: expected sequence {chrom!r} not found. '
            f'Available sequences: {list(chrom_lengths)[:10]}'
        )
    if start < 0 or end <= start or end > chrom_lengths[chrom]:
        raise ValueError(
            f'{filename}: bad range {chrom}:{start}-{end}; '
            f'sequence length={chrom_lengths[chrom]}'
        )

    # Omitting the bins parameter gets exact (unbinned) base-level signal.
    values = np.asarray(reader.values(chrom, start, end), dtype=np.float64)
    if values.shape != (end - start,):
        raise ValueError(
            f'{filename}: unexpected shape {values.shape} for '
            f'{chrom}:{start}-{end} (expected {end - start} bases).'
        )
    values[np.isnan(values)] = 0.0
    if not np.isfinite(values).all():
        raise ValueError(f'{filename}: infinite signal in {chrom}:{start}-{end}')
    return values


def save_heatmap(matrix, svg_path, png_path, annotate):
    """Save one heatmap in SVG and PNG, optionally without cell numbers."""
    fig, ax = plt.subplots(figsize=(4.8, len(SAMPLE_FILES) * 0.5 + 2))
    sns.heatmap(
        matrix,
        yticklabels=SAMPLE_LABELS,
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
    fig.savefig(svg_path, bbox_inches='tight', facecolor='white')
    fig.savefig(png_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.show()
    plt.close(fig)


def main():
    print('Python:', sys.version.split()[0])
    print('Python executable:', sys.executable)
    print('Input/output folder:', SCRIPT_DIR)

    if len(REGIONS) != len(REGION_LABELS):
        raise ValueError('REGIONS and REGION_LABELS lengths do not match')
    if len(SAMPLE_FILES) != len(SAMPLE_LABELS):
        raise ValueError('SAMPLE_FILES and SAMPLE_LABELS lengths do not match')

    filenames = list(dict.fromkeys(SAMPLE_FILES + [REFERENCE_FILENAME]))
    for filename in filenames:
        if filename not in CHROM_BY_FILE:
            raise ValueError(f'No chromosome mapping for {filename}')
    missing = [f for f in filenames if not (BIGWIG_DIR / f).is_file()]
    if missing:
        raise FileNotFoundError(
            'Missing bigWig file(s) beside this script:\n  '
            + '\n  '.join(missing)
        )

    signals = {}
    control_means = {}
    for filename in filenames:
        print('Reading', filename, 'on sequence', CHROM_BY_FILE[filename])
        with pybigtools.open(str(BIGWIG_DIR / filename)) as bw:
            chrom_lengths = bw.chroms()
            signals[filename] = [
                read_values(bw, chrom_lengths, filename, r) for r in REGIONS
            ]
            control_means[filename] = float(np.mean([
                np.mean(read_values(bw, chrom_lengths, filename, r))
                for r in CONTROL_REGIONS
            ]))

    # Critically: mean of per-base log2 ratios, NOT log2 of mean signals.
    reference = signals[REFERENCE_FILENAME]
    matrix = np.zeros((len(SAMPLE_FILES), len(REGIONS)), dtype=np.float64)
    for i, filename in enumerate(SAMPLE_FILES):
        for j, ref_values in enumerate(reference):
            sample_values = signals[filename][j]
            if np.any(sample_values + EPSILON <= 0) or np.any(ref_values + EPSILON <= 0):
                raise ValueError(f'Invalid pseudocount-adjusted signal in {filename}')
            matrix[i, j] = np.mean(np.log2(
                (sample_values + EPSILON) / (ref_values + EPSILON)
            ))

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    svg_file = OUTPUT_DIR / f'{OUTPUT_STEM}.svg'
    png_file = OUTPUT_DIR / f'{OUTPUT_STEM}.png'
    csv_file = OUTPUT_DIR / f'{OUTPUT_STEM}_heatmap_values.csv'
    svg_clean = OUTPUT_DIR / f'{OUTPUT_STEM}_no_numbers.svg'
    png_clean = OUTPUT_DIR / f'{OUTPUT_STEM}_no_numbers.png'

    with csv_file.open('w', newline='', encoding='utf-8') as fh:
        writer = csv.writer(fh)
        writer.writerow(['Sample'] + REGION_LABELS)
        for label, values in zip(SAMPLE_LABELS, matrix):
            writer.writerow([label] + [f'{v:.8g}' for v in values])

    print('\nControl-region mean signals (QC only; not normalization):')
    for filename, label in zip(SAMPLE_FILES, SAMPLE_LABELS):
        print(f'  {label:8s}: {control_means[filename]:.6g}')
    print(f'\nHeatmap values relative to {REFERENCE_FILENAME}:')
    for label, values in zip(SAMPLE_LABELS, matrix):
        print(f'  {label:8s}: ' + ', '.join(f'{v:+.5f}' for v in values))
    actual_min, actual_max = float(np.min(matrix)), float(np.max(matrix))
    print(f'Observed range: [{actual_min:+.3f}, {actual_max:+.3f}]')
    if actual_min < -COLOR_RANGE or actual_max > COLOR_RANGE:
        print('WARNING: one or more values exceed the fixed heatmap color scale')

    save_heatmap(matrix, svg_file, png_file, annotate=True)
    save_heatmap(matrix, svg_clean, png_clean, annotate=False)

    print('\nSaved five output files:')
    for p in [svg_file, png_file, csv_file, svg_clean, png_clean]:
        print(' ', p)


if __name__ == '__main__':
    main()
