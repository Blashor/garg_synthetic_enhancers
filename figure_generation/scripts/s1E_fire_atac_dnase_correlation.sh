#!/bin/bash
    set -e
    cd "$(dirname "$0")"
    multiBigwigSummary bins -b ../data/all.fire.coverage.bw ../data/SRX188657_dnase.bw ../data/SRX4401197_atac.bw -bs 128 --smartLabels -p max -o ../data/dnase_atac_fire_128_2.npz
    plotCorrelation -in ../data/dnase_atac_fire_128_2.npz -c pearson -p scatterplot -o ../figures/plot_128_log.svg --log1p
    