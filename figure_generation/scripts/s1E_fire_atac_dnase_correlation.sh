#!/bin/bash
#SBATCH --job-name=fire_story_v3
#SBATCH --partition=ycga
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --time=1-00:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=32G
#SBATCH --output=firev3_%j.out
#SBATCH --error=firev3_%j.err
#SBATCH --mail-user=blake.torres@yale.edu
#SBATCH --mail-type=ALL

set -e
module load miniconda
conda activate gargLab
cd /home/bmt26/garg/FIRE_snakemake/FIRE/results/yaleFiberJul29_2024/trackHub/bw

multiBigwigSummary bins -b all.fire.coverage.bw \
    /home/bmt26/garg/blake/fiberseq_compare_atac_dnase/SRX188657_dnase.bw \
    /home/bmt26/garg/blake/fiberseq_compare_atac_dnase/SRX4401197_atac.bw \
    -bs 128 --smartLabels -p max -o dnase_atac_fire_128_2.npz

plotCorrelation -in dnase_atac_fire_128_2.npz -c pearson -p scatterplot -o plot_128_log.svg --log1p
