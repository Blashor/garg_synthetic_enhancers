#!/usr/bin/env python3
"""Generate 100-bp Gen60 ISM reference-logo visualizations for original Basenji model.
Written by ChatGPT6.0 on 11/22/26, reviewed in detail by SG

Outputs four separate sequence-logo style figures:
  rep3 left, rep3 right, rep6 left, rep6 right
using the 100-bp window that maximizes the sum of absolute t1 ISM-derived
reference contributions in each enhancer.

CpG dinucleotides (CG in the reference sequence) are highlighted with a soft gray
background.

Usage:
  pip install numpy matplotlib h5py
  python Basenji_original_t1_Gen60_100bp_logos.py --input-dir /path/to/h5s --output-dir out
"""
from __future__ import annotations
import argparse
from pathlib import Path
import numpy as np
import h5py
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import PathPatch
from matplotlib.textpath import TextPath
from matplotlib.font_manager import FontProperties
from matplotlib.transforms import Affine2D

BASES='ACGT'
COLORS={'A':'#1A9464','C':'#2C71B8','G':'#E29618','T':'#C64346'}
CPG_HILITE='#D9D9D9'
FONT=FontProperties(family='DejaVu Sans', weight='bold')
GLYPHS={b:TextPath((0,0), b, prop=FONT, size=1) for b in BASES}
BBOX={b:GLYPHS[b].get_extents() for b in BASES}


def load_original_model_h5(path: Path, track: int = 1):
    with h5py.File(path, 'r') as h:
        seqs=np.asarray(h['seqs'][:], dtype=bool)
        scores=np.asarray(h['sum'][:,:,:,track], dtype=np.float64)
        labels=[x.decode() if isinstance(x, bytes) else str(x) for x in h['chr'][:]]
        n_tracks=h['sum'].shape[-1]
    if n_tracks != 6:
        raise ValueError(f'{path.name} has {n_tracks} tracks; expected original 6-track model.')
    if seqs.shape != (2,512,4) or scores.shape != (2,512,4):
        raise ValueError(f'{path.name}: unexpected array shape.')
    idx=seqs.argmax(axis=2)
    ref=np.take_along_axis(scores, idx[:,:,None], axis=2)[:,:,0]
    contrib=(4*ref - scores.sum(axis=2))/3.0
    out={}
    for k,label in enumerate(labels):
        region='left' if label.lower().endswith('_left') else 'right'
        out[region]={
            'seq': ''.join(BASES[i] for i in idx[k]),
            'contrib': contrib[k],
        }
    return out


def best_window_start(contrib: np.ndarray, width: int):
    rolling=np.convolve(np.abs(contrib), np.ones(width), mode='valid')
    return int(rolling.argmax())


def count_cpg(seq: str, start: int, width: int) -> int:
    end=start+width
    return sum(1 for i in range(start, end-1) if seq[i:i+2]=='CG')


def draw_logo(ax, seq: str, contrib: np.ndarray, start: int, width: int, title: str):
    end=start+width
    vals=contrib[start:end]
    magnitude=max(float(np.max(np.abs(vals))), 1e-8)
    lo=min(float(vals.min()), 0.0) - 0.16*magnitude
    hi=max(float(vals.max()), 0.0) + 0.16*magnitude

    for i in range(start, end-1):
        if seq[i:i+2]=='CG':
            ax.axvspan(i+0.5, i+2.5, facecolor=CPG_HILITE, alpha=0.35, lw=0, zorder=-3)

    for i in range(start, end):
        y=float(contrib[i])
        b=seq[i]
        if abs(y) < magnitude*0.006:
            continue
        bound=BBOX[b]
        xscale=0.85/bound.width
        yscale=abs(y)/bound.height
        ybase=0.0 if y>=0 else y
        xbase=(i+1)-0.425 - xscale*bound.x0
        transform=Affine2D().scale(xscale, yscale).translate(xbase, ybase - yscale*bound.y0) + ax.transData
        ax.add_patch(PathPatch(GLYPHS[b], transform=transform, fc=COLORS[b], ec='none'))

    ax.axhline(0, color='#555555', lw=0.85)
    ax.set_xlim(start+0.45, end+0.55)
    ax.set_ylim(lo, hi)
    ax.set_title(title, loc='left', fontsize=12, fontweight='bold', pad=8)
    ticks=[start+1] + [j for j in range(start+1, end+1) if j%10==0 and j>=start+5 and j<=end-5] + [end]
    ax.set_xticks(ticks)
    ax.tick_params(axis='both', labelsize=8, length=3)
    ax.set_ylabel('Ref. ISM\ncontribution', fontsize=10)
    ax.grid(axis='y', alpha=0.12, zorder=-4)
    for side in ('top','right'):
        ax.spines[side].set_visible(False)


def save_single_plot(region_data, start, width, rep, region, outdir: Path):
    seq=region_data['seq']
    contrib=region_data['contrib']
    cpg_n=count_cpg(seq, start, width)
    fig, ax = plt.subplots(figsize=(14.5, 3.8))
    title=f'rep{rep}  |  Gen60  |  {region.upper()}  |  {start+1}–{start+width} bp  |  {cpg_n} CpGs'
    draw_logo(ax, seq, contrib, start, width, title)
    fig.text(0.01, 0.98, 'original model t1  |  100-bp maximum absolute ISM contribution window',
             ha='left', va='top', fontsize=10, color='#444444')
    handles=[plt.Line2D([0],[0], lw=3, color=COLORS[b], label=b) for b in BASES]
    handles.append(plt.Line2D([0],[0], lw=6, color=CPG_HILITE, alpha=0.8, label='CG motif'))
    fig.legend(handles=handles, ncol=5, loc='upper right', bbox_to_anchor=(0.99,0.995), frameon=False, fontsize=9)
    fig.subplots_adjust(top=0.80, bottom=0.18, left=0.07, right=0.995)
    prefix=outdir / f'rep{rep}_gen60_{region}_100bp_logo'
    for ext in ('svg','png'):
        fig.savefig(str(prefix)+'.'+ext, dpi=180, bbox_inches='tight', facecolor='white')
    plt.close(fig)


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--input-dir', type=Path, default=Path('/mnt/data/Basenji_original_t1_CpG_logos_gen30_gen60/inputs'))
    p.add_argument('--output-dir', type=Path, default=Path('/mnt/data/Basenji_original_t1_Gen60_100bp_logos'))
    p.add_argument('--track', type=int, default=1)
    p.add_argument('--window', type=int, default=100)
    args=p.parse_args()
    if args.track != 1:
        raise ValueError('This script only supports t1 (track index 1).')
    args.output_dir.mkdir(parents=True, exist_ok=True)

    summary=[]
    for rep in (3,6):
        data=load_original_model_h5(args.input_dir / f'rep{rep}_gen60.h5', track=args.track)
        for region in ('left','right'):
            start=best_window_start(data[region]['contrib'], args.window)
            save_single_plot(data[region], start, args.window, rep, region, args.output_dir)
            summary.append((rep, region, start+1, start+args.window, count_cpg(data[region]['seq'], start, args.window)))
    print('rep\tenhancer\tstart_1based\tend_1based\tCpG_count')
    for row in summary:
        print('\t'.join(map(str,row)))

if __name__=='__main__':
    main()
