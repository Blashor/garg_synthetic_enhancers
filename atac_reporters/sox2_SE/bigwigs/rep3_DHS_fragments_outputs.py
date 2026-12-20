"""Rep3 engineered reporter ATAC-seq bigWig heatmap — Windows / Spyder / Anaconda.

Place this .py script in the SAME DIRECTORY as all seven input .bw files,
and run it in Spyder with F5. Five output files are written to that directory.

Install once in the environment used by Spyder:
    python -m pip install pybigtools numpy matplotlib seaborn

User-defined sample order and names:
  1. Gen0             <- r3g1_1align_cpm_name_1.SS__3_1_G1.bw (G1)
  2. Gen90            <- r3g90_1align_cpm_name_1.SS_3_1_G90.bw
  3. maxDHS           <- sox2sealign_cpm_name_1.IC318.bw
  4. DHS23-24_full    <- sox2se1_1_name_1.SS_sox2se_frag1.bw
  5. HCOE             <- sox2se2_1_name_1.SS_sox2se_frag2.bw
  6. DHS24-26_core    <- sox2se3_1_name_1.SS_sox2se_frag3.bw
  7. DHS23-24_core    <- sox2se4_1_name_1.SS_sox2se_frag4.bw

Reference: Gen90 (zero-valued row).
Original quantification: mean(log2((sample_at_each_base + 0.1) /
                                    (Gen90_at_each_base  + 0.1))).
Missing bases are zero-filled. Control intervals are calculated for QC only,
not used as an additional normalization. Coordinates are 0-based, end-exclusive.
The heatmap uses a symmetric [-3, +3] color range (observed min: -2.961).

Five files generated:
  suppdel.svg                  annotated SVG
  suppdel.png                  annotated 300 dpi white-background PNG
  suppdel_heatmap_values.csv   full-precision values
  suppdel_no_numbers.svg       unannotated SVG
  suppdel_no_numbers.png       unannotated 300 dpi PNG
"""

from pathlib import Path
import csv
import sys

import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import pybigtools


# SETTINGS — input .bw files and output files share this script's folder.
SCRIPT_DIR = Path(__file__).resolve().parent if '__file__' in globals() else Path.cwd()
BIGWIG_DIR = SCRIPT_DIR
OUTPUT_DIR = SCRIPT_DIR
OUTPUT_STEM = 'suppdel'

# Identical genomic coordinates and plotting order to previous heatmap grids.
REGIONS = [(2448, 3481), (2448, 2964), (2964, 3482)]
REGION_LABELS = ['Both Enhancers', 'Enhancer 1', 'Enhancer 2']
CONTROL_REGIONS = [(1112, 1343), (3890, 4120)]

# Explicit sample order; do not alphabetically sort these filenames.
SAMPLES = [
    ('Gen0', 'r3g1_1align_cpm_name_1.SS__3_1_G1.bw'),
    ('Gen90', 'r3g90_1align_cpm_name_1.SS_3_1_G90.bw'),
    ('maxDHS', 'sox2sealign_cpm_name_1.IC318.bw'),
    ('DHS23-24_full', 'sox2se1_1_name_1.SS_sox2se_frag1.bw'),
    ('HCOE', 'sox2se2_1_name_1.SS_sox2se_frag2.bw'),
    ('DHS24-26_core', 'sox2se3_1_name_1.SS_sox2se_frag3.bw'),
    ('DHS23-24_core', 'sox2se4_1_name_1.SS_sox2se_frag4.bw'),
]
REFERENCE_LABEL = 'Gen90'
EPSILON = 0.1
COLOR_RANGE = 3.0  # symmetric vmin=-3, vmax=+3


def resolve_files():
    resolved = []
    for label, filename in SAMPLES:
        path = BIGWIG_DIR / filename
        if not path.is_file():
            raise FileNotFoundError(
                f'Missing input bigWig for {label}: {filename}\n'
                f'Put all seven .bw files in {BIGWIG_DIR}'
            )
        resolved.append((label, path))
    if len({str(path.resolve()) for _, path in resolved}) != len(resolved):
        raise ValueError('Multiple sample labels were assigned to one bigWig.')
    return resolved


def detect_chromosome(chrom_sizes, filename):
    """Allow each input bigWig to call its reporter chromosome chr1 or reporter."""
    matches = [chrom for chrom in ('reporter', 'chr1') if chrom in chrom_sizes]
    if len(matches) != 1:
        raise ValueError(
            f'{filename}: expected exactly one of reporter or chr1; '
            f'found chromosomes: {list(chrom_sizes)[:10]}'
        )
    return matches[0]


def get_region_values(bw, chrom_sizes, chrom, filename, region):
    start, end = region
    if not (0 <= start < end <= chrom_sizes[chrom]):
        raise ValueError(
            f'{filename}: {chrom}:{start}-{end} out of bounds '
            f'(chromosome length {chrom_sizes[chrom]})'
        )
    # No bins: obtain one signal value per genomic position.
    data = np.asarray(bw.values(chrom, start, end), dtype=np.float64)
    if data.shape != (end - start,):
        raise ValueError(
            f'{filename}: wrong signal shape {data.shape} '
            f'for {chrom}:{start}-{end}'
        )
    data[np.isnan(data)] = 0.0
    if not np.isfinite(data).all():
        raise ValueError(f'{filename}: infinite signal values detected')
    return data


def save_heatmap(matrix, labels, svg_path, png_path, show_numbers):
    # A little extra width to keep the long DHS labels legible.
    fig, ax = plt.subplots(
        figsize=(6.5, max(4.8, len(labels) * 0.54 + 1.8)), facecolor='white'
    )
    sns.heatmap(
        matrix,
        yticklabels=labels,
        xticklabels=REGION_LABELS,
        vmin=-COLOR_RANGE,
        vmax=COLOR_RANGE,
        center=0,
        cmap='coolwarm',
        annot=show_numbers,
        fmt='.2f',
        cbar=True,
        ax=ax,
    )
    ax.set_xlabel('')
    ax.set_ylabel('')
    ax.tick_params(axis='x', rotation=0)
    ax.tick_params(axis='y', rotation=0)
    fig.tight_layout()
    fig.savefig(svg_path, bbox_inches='tight', facecolor='white')
    fig.savefig(png_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.close(fig)


def main():
    print('Python:', sys.version.split()[0])
    print('Spyder Python executable:', sys.executable)
    print('Input/output directory:', SCRIPT_DIR)
    files = resolve_files()
    labels = [label for label, _ in files]

    signals = {}
    controls = {}
    for label, path in files:
        with pybigtools.open(str(path)) as bw:
            chrom_sizes = bw.chroms()
            chrom = detect_chromosome(chrom_sizes, path.name)
            print(f'  {label:15s} <- {path.name} ({chrom})')
            signals[label] = [
                get_region_values(bw, chrom_sizes, chrom, path.name, region)
                for region in REGIONS
            ]
            controls[label] = float(np.mean([
                np.mean(get_region_values(bw, chrom_sizes, chrom, path.name, r))
                for r in CONTROL_REGIONS
            ]))

    ref = signals[REFERENCE_LABEL]
    matrix = np.empty((len(labels), len(REGIONS)), dtype=np.float64)
    for i, label in enumerate(labels):
        for j, reference_values in enumerate(ref):
            sample_values = signals[label][j]
            if (np.any(sample_values + EPSILON <= 0)
                    or np.any(reference_values + EPSILON <= 0)):
                raise ValueError(f'{label}: negative signal prevents log2 ratio.')
            # Average per-base log2 ratios, NOT the log2 ratio of mean signals.
            matrix[i, j] = float(np.mean(np.log2(
                (sample_values + EPSILON) / (reference_values + EPSILON)
            )))

    svg = OUTPUT_DIR / f'{OUTPUT_STEM}.svg'
    png = OUTPUT_DIR / f'{OUTPUT_STEM}.png'
    csv_file = OUTPUT_DIR / f'{OUTPUT_STEM}_heatmap_values.csv'
    svg_blank = OUTPUT_DIR / f'{OUTPUT_STEM}_no_numbers.svg'
    png_blank = OUTPUT_DIR / f'{OUTPUT_STEM}_no_numbers.png'

    with csv_file.open('w', newline='', encoding='utf-8') as handle:
        writer = csv.writer(handle)
        writer.writerow(['Sample'] + REGION_LABELS)
        for label, row in zip(labels, matrix):
            writer.writerow([label] + [f'{x:.12g}' for x in row])

    print('\nControl-region means (QC only; NOT used for normalization):')
    for label in labels:
        print(f'  {label:15s}: {controls[label]:.6f}')
    print(f'\nMean per-base log2 signal ratios vs {REFERENCE_LABEL}:')
    for label, row in zip(labels, matrix):
        print(f'  {label:15s}: ' + ', '.join(f'{v:+.5f}' for v in row))
    print(f'Observed range: {matrix.min():+.3f} to {matrix.max():+.3f}')
    if np.max(np.abs(matrix)) > COLOR_RANGE:
        print('WARNING: some values exceed the heatmap color range!')

    save_heatmap(matrix, labels, svg, png, show_numbers=True)
    save_heatmap(matrix, labels, svg_blank, png_blank, show_numbers=False)

    print('\nSaved five output files:')
    for path in (svg, png, csv_file, svg_blank, png_blank):
        print('  ', path)
    return matrix


if __name__ == '__main__':
    main()
