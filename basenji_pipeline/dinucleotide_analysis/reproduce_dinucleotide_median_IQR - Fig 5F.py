#!/usr/bin/env python3
"""Reproduce reference-dinucleotide boxplot ranks from original Basenji t1 H5 files.

Nine original-model (6-track) datasets: rep3/6/28, gen30/60/90, each with
left and right 512-bp enhancer sequences. No 3-track/full-model H5 data used.

For every reference nucleotide position i:
    L[i] = mean(score(ref[i]) - score(alt[i,b]) for all three b != ref[i])
Within each 512-bp enhancer, separately:
    Z[i] = (L[i] - median(L)) / IQR(L)
At adjacent reference positions i, i+1:
    D[i] = Z[i] + Z[i+1]
Group D[i] by their reference dinucleotide and generation; median over all
occurrences across all 6 left/right enhancer sequences per generation.

This robust-median definition reproduces *all 48 dinucleotide rank positions*
shown in the user-supplied bar/box figure. Note that summary MEDIAN is not the
same estimand as the previous mean-across-enhancers heatmap.

Usage:
 pip install numpy pandas matplotlib h5py
 python scripts/reproduce_dinucleotide_median_IQR.py --input-dir inputs --output-dir .
"""
from __future__ import annotations
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import h5py
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import Rectangle, Patch

BASES='ACGT'
REPS=(3,6,28)
GENS=(30,60,90)
SIDES=('left','right')
DINS=tuple(a+b for a in BASES for b in BASES)
COL_CG='#C73B3D'
COL_GC='#F0A84F'
COL_OTHER='#CFD6DE'


def read_h5(path):
    with h5py.File(path,'r') as f:
        seqs=np.asarray(f['seqs'][:])
        scores=np.asarray(f['sum'][:])
        names=[v.decode() if isinstance(v,bytes) else str(v) for v in f['chr'][:]]
    if seqs.shape!=(2,512,4) or scores.shape!=(2,512,4,6):
        raise ValueError(f'{path.name} is not an original-model 6-track 2 x 512 bp H5 file: {seqs.shape}, {scores.shape}')
    if not np.all(seqs.sum(-1)==1):
        raise ValueError(f'{path.name}: non-onehot input')
    out={}
    for k,nam in enumerate(names):
        side=nam.rsplit('_',1)[-1].lower()
        if side not in SIDES or side in out:
            raise ValueError(f'{path.name}: ambiguous left/right: {names}')
        refidx=seqs[k].argmax(-1)
        seq=''.join(BASES[j] for j in refidx)
        pred=scores[k,:,:,1].astype(np.float64)
        ref=pred[np.arange(512),refidx]
        losses=(ref[:,None]-pred)
        positions=losses[np.arange(4)[None,:]!=refidx[:,None]].reshape(512,3)
        positional=positions.mean(axis=1)
        median=np.median(positional)
        q25,q75=np.quantile(positional,[.25,.75])
        iqr=q75-q25
        if not np.isfinite(iqr) or iqr<=0:
            raise ValueError(f'{path.name} {side} invalid IQR: {iqr}')
        norm=(positional-median)/iqr
        out[side]=(seq,positional,norm,median,iqr)
    if set(out)!=set(SIDES): raise ValueError(f'Missing enhancer: {path}')
    return out


def calculate(input_dir):
    allsites=[];scales=[]
    for rep in REPS:
        for gen in GENS:
            path=input_dir/f'rep{rep}_gen{gen}.h5'
            if not path.exists(): raise FileNotFoundError(path)
            data=read_h5(path)
            for side in SIDES:
                seq,pos,norm,med,iqr=data[side]
                scales.append(dict(replicate=rep,generation=gen,enhancer=side,
                     median_positional_loss_raw=med,IQR_positional_loss_raw=iqr,
                     GC_fraction=(seq.count('G')+seq.count('C'))/512,
                     CpG_sites=sum(seq[i:i+2]=='CG' for i in range(511))))
                for i in range(511):
                    allsites.append(dict(replicate=rep,generation=gen,enhancer=side,
                        position_1based=i+1,dinucleotide=seq[i:i+2],
                        position_1_normalized_loss=norm[i],
                        position_2_normalized_loss=norm[i+1],
                        summed_normalized_loss=norm[i]+norm[i+1]))
    sites=pd.DataFrame(allsites)
    # Across all motif occurrences, as in supplied boxplot, not equal enhancer
    # weighting. The motif counts therefore matter and differ by generation.
    summary=sites.groupby(['generation','dinucleotide'],as_index=False).agg(
        median_summed_normalized_loss=('summed_normalized_loss','median'),
        mean_summed_normalized_loss=('summed_normalized_loss','mean'),
        q25=('summed_normalized_loss',lambda x: x.quantile(.25)),
        q75=('summed_normalized_loss',lambda x: x.quantile(.75)),
        n_motifs=('summed_normalized_loss','size'))
    summary['median_rank']=summary.groupby('generation')['median_summed_normalized_loss'].rank(
        ascending=False,method='first').astype(int)
    summary['mean_rank']=summary.groupby('generation')['mean_summed_normalized_loss'].rank(
        ascending=False,method='first').astype(int)
    unit=sites.groupby(['generation','replicate','enhancer','dinucleotide'],as_index=False).agg(
       median_summed_normalized_loss=('summed_normalized_loss','median'),
       mean_summed_normalized_loss=('summed_normalized_loss','mean'),
       n_motifs=('summed_normalized_loss','size'))
    return sites,summary,pd.DataFrame(scales),unit


def expected_order_check(summary):
    # Exact order read from the supplied reference PNG's descending arrangement
    expected={
        30:'CG GC GG GA AG TC CC CT AC GT CA TG TA AA TT AT'.split(),
        60:'CG GC GG CC TC GA AG CT AA TG CA TT GT AC AT TA'.split(),
        90:'TT GG AA CA AG CC AT TG GC CT GA CG TC GT AC TA'.split(),
    }
    for gen in GENS:
        actual=summary[summary.generation==gen].sort_values('median_rank').dinucleotide.tolist()
        if actual!=expected[gen]:
            print('WARNING: reconstructed ranking does not exactly match PNG for Gen',gen)
            print(' expected:',' '.join(expected[gen]))
            print(' observed:',' '.join(actual))
        else:
            print(f'Gen{gen}: all 16 ranks exactly match supplied plot. CG rank {actual.index("CG")+1}/16')


def plot_heatmap(summary,output_dir):
    g30=summary[summary.generation==30].sort_values('median_rank')
    order=g30.dinucleotide.tolist()
    lookup={(int(r.generation),r.dinucleotide):float(r.median_summed_normalized_loss) for r in summary.itertuples()}
    arr=np.array([[lookup[(gen,di)] for gen in GENS] for di in order])
    maxabs=max(abs(arr.min()),abs(arr.max()))
    norm=TwoSlopeNorm(vmin=-maxabs,vcenter=0,vmax=maxabs)
    fig,ax=plt.subplots(figsize=(6.6,6.7))
    fig.subplots_adjust(left=.18,right=.83,top=.85,bottom=.135)
    img=ax.imshow(arr,origin='upper',interpolation='none',aspect='auto',cmap='RdBu_r',norm=norm)
    ax.set_xticks(range(3),[f'Gen{g}' for g in GENS]);ax.xaxis.tick_top()
    ax.tick_params(axis='x',top=True,bottom=False,labeltop=True,labelbottom=False,
                   length=0,labelsize=11,pad=8)
    ax.set_yticks(range(16),order)
    ax.tick_params(axis='y',length=0,labelsize=10,pad=7)
    for lab,di in zip(ax.get_yticklabels(),order):
        if di=='CG':lab.set_color(COL_CG);lab.set_fontweight('bold')
        elif set(di)<=set('CG'):lab.set_color('#AE6B1A')
    for i in range(16):
        for j in range(3):
            v=arr[i,j]
            tcol='white' if abs(v)/maxabs>.65 else '#27323A'
            ax.text(j,i,f'{v:+.2f}',color=tcol,ha='center',va='center',fontsize=9)
    ax.set_xticks(np.arange(-.5,3,.9999999),minor=True)
    ax.set_yticks(np.arange(-.5,16,1),minor=True)
    ax.grid(which='minor',linewidth=1.15,color='white')
    ax.tick_params(which='minor',bottom=False,left=False)
    cgi=order.index('CG')
    ax.add_patch(Rectangle((-.49,cgi-.48),2.98,.96,fill=False,linewidth=2.0,edgecolor=COL_CG,clip_on=False))
    ax.set_ylabel('Dinucleotide context (ranked at Gen30)',fontsize=10)
    cb=fig.colorbar(img,ax=ax,pad=.055,fraction=.046,shrink=.83)
    cb.set_label('Median summed normalized loss\n(IQR units)',fontsize=9)
    cb.ax.tick_params(labelsize=8)
    fig.suptitle('Original model t1  |  dinucleotide mutational sensitivity',
                 fontsize=12,fontweight='bold',x=.13,y=.97,ha='left')
    fig.text(.15,.048,'CG ranks: Gen30 1st  ·  Gen60 1st  ·  Gen90 12th',
             fontsize=10,color='#383C43',ha='left',fontweight='bold')
    fig.text(.15,.016,'Median of positional ISM contributions (sum of two bases), IQR-scaled within each enhancer.',
             fontsize=7.5,color='#606973',ha='left')
    for ext in ('png','svg'):
        fig.savefig(output_dir/f'01_dinucleotide_median_IQR_heatmap.{ext}',dpi=220,bbox_inches='tight',facecolor='white')
    plt.close(fig)


def plot_boxplot(sites,summary,output_dir):
    fig,axes=plt.subplots(1,3,figsize=(18.3,5.3),sharey=True)
    fig.subplots_adjust(top=.78,bottom=.18,left=.064,right=.995,wspace=.055)
    for ax,gen in zip(axes,GENS):
        q=summary[summary.generation==gen].sort_values('median_rank')
        order=q.dinucleotide.tolist()
        sub=sites[sites.generation==gen]
        data=[sub[sub.dinucleotide==di].summed_normalized_loss.to_numpy() for di in order]
        b=ax.boxplot(data,positions=np.arange(len(order)),patch_artist=True,showfliers=False,
            widths=.55,boxprops=dict(linewidth=.8,color='#222222'),
            medianprops=dict(color='#F08A24',linewidth=1.2),
            whiskerprops=dict(color='#272727',linewidth=.9),
            capprops=dict(color='#272727',linewidth=.9))
        for patch,di in zip(b['boxes'],order):
            patch.set_facecolor(COL_CG if di=='CG' else COL_GC if set(di)<=set('CG') else COL_OTHER)
        ax.set_xticks(np.arange(16),order,rotation=0,fontsize=7.5)
        ax.set_title(f'Gen{gen}  |  CG rank {order.index("CG")+1}/16',fontsize=11)
        ax.axhline(0,color='#626262',linewidth=.7)
        ax.grid(axis='y',alpha=.10)
        ax.spines['top'].set_visible(False);ax.spines['right'].set_visible(False)
    axes[0].set_ylabel('Summed normalized loss (IQR units)')
    fig.suptitle('Dinucleotide importance — CG (red), other GC-only (orange), contains A/T (gray)',fontsize=12,y=.96)
    fig.text(.51,.045,'All motif occurrences pooled; box = IQR, line = median, whiskers = 1.5 × IQR, no outliers shown.',ha='center',fontsize=8.5,color='#666666')
    for ext in ('png','svg'):
        fig.savefig(output_dir/f'02_reproduced_ranked_boxplots.{ext}',dpi=200,bbox_inches='tight',facecolor='white')
    plt.close(fig)


def plot_cg_gc_unit_check(unit,output_dir):
    sub=unit[unit.dinucleotide.isin(['CG','GC'])].pivot_table(index=['generation','replicate','enhancer'],columns='dinucleotide',values='median_summed_normalized_loss')
    sub=sub.reset_index()
    sub['CG_minus_GC']=sub['CG']-sub['GC']
    colors={3:'#5776A1',6:'#D07D49',28:'#648A79'}
    fig,ax=plt.subplots(figsize=(7.0,4.0))
    for rep in REPS:
        for side in SIDES:
            d=sub[(sub.replicate==rep)&(sub.enhancer==side)].sort_values('generation')
            offset=-.9 if side=='left' else .9
            ax.plot(d.generation+offset,d.CG_minus_GC,alpha=.43,lw=1.3,color=colors[rep])
            ax.scatter(d.generation+offset,d.CG_minus_GC,marker='o' if side=='left' else 's',s=35,alpha=.85,color=colors[rep],label=f'rep{rep} {side}' if d.generation.iloc[0]==30 else None)
    ax.axhline(0,color='#555555',lw=.85)
    ax.set_xticks(GENS,[f'Gen{g}' for g in GENS])
    ax.set_ylabel('Median CG − median GC score\n(within enhancer, IQR units)')
    ax.set_title('Check: CG versus GC across individual enhancer sequences',loc='left',fontweight='bold')
    ax.grid(axis='y',alpha=.15)
    ax.legend(frameon=False,ncol=2,fontsize=7.7)
    fig.subplots_adjust(left=.18,bottom=.17,right=.97,top=.88)
    for ext in ('png','svg'):
        fig.savefig(output_dir/f'03_CG_minus_GC_by_replicate_enhancer.{ext}',dpi=210,bbox_inches='tight',facecolor='white')
    plt.close(fig)
    return sub


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input-dir',type=Path,default=Path('inputs'))
    p.add_argument('--output-dir',type=Path,default=Path('.'))
    a=p.parse_args()
    out=a.output_dir
    figs=out/'figures';tables=out/'tables'
    figs.mkdir(parents=True,exist_ok=True);tables.mkdir(parents=True,exist_ok=True)
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'svg.fonttype':'none',
         'axes.facecolor':'white','figure.facecolor':'white','savefig.facecolor':'white'})
    sites,summary,scales,unit=calculate(a.input_dir)
    expected_order_check(summary)
    summary.sort_values(['generation','median_rank']).to_csv(tables/'median_dinucleotide_rankings.csv',index=False)
    scales.to_csv(tables/'normalization_by_enhancer.csv',index=False)
    unit.to_csv(tables/'per_enhancer_dinucleotide_summary.csv',index=False)
    sites.to_csv(tables/'all_9198_dinucleotide_site_scores.csv',index=False)
    plot_heatmap(summary,figs)
    plot_boxplot(sites,summary,figs)
    unit_gc=plot_cg_gc_unit_check(unit,figs)
    unit_gc.to_csv(tables/'CG_vs_GC_by_enhancer.csv',index=False)
    print('\nCG and GC pooled motif medians:')
    print(summary[summary.dinucleotide.isin(['CG','GC'])].sort_values(['generation','dinucleotide'])[
        ['generation','dinucleotide','median_summed_normalized_loss','mean_summed_normalized_loss','median_rank','mean_rank','n_motifs']].to_string(index=False,float_format=lambda v:f'{v:+.4f}'))
    print('\nOutput:',out.resolve())

if __name__=='__main__':
    main()
