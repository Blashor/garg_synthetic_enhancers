import math
import matplotlib.pyplot as plt
import seaborn as sns
import os

import mpl_style
import numpy as np


def mains(
    file_names=[
        "../data/3runs-FDR-FIRE-peaks.bed.merge.bed",
        "../data/SRX188657.05_DNASE.bed",
        "../data/SRX4401197.05_ATAC.bed",
    ],
    file_out="",
):
    mpl_style.set_style(figsize=(4.5, 4.5))
    # plt.figure(figsize=(4.5, 4.5))
    # plt.figure()
    """
    size_arr = []
    with open("../data/fire-fibers.bed") as file:
        for line in file:
            cell = line.split("\t")
            size_arr.append(int(cell[2]) - int(cell[1]))
    sns.ecdfplot(data=size_arr)
    plt.show()
    """

    for file_name in file_names:
        size_arr = []
        with open(file_name) as file:
            for line in file:
                if not line.strip() or line.startswith(("#", "track", "browser")):
                    continue
                cell = line.split("\t")
                try:
                    size_arr.append(int(cell[2]) - int(cell[1]))
                except (ValueError, IndexError):
                    pass
                # size_arr.append(int(cell[2]) - int(cell[1]))
        print(np.median(size_arr), np.quantile(size_arr, [0.10, 0.50, 0.90]))
        if "FIRE" in file_name:
            label = "FIRE"
            sns.ecdfplot(data=size_arr, color="#9d1e1eff", label=f"{label} Median: {int(np.median(size_arr))} bp")
        if "dnase" in file_name.lower():
            label = "DNase"
        if "atac" in file_name.lower():
            label = "ATAC"
        if "FIRE" not in file_name:
            sns.ecdfplot(data=size_arr, label=f"{label} Median: {int(np.median(size_arr))} bp")
    plt.ylim([0, 1.1])
    plt.xlim([0, 1500])
    plt.legend()
    plt.savefig(file_out)
    plt.show()
    plt.close()


if __name__ == "__main__":
    outdir = "../figures"
    os.makedirs(outdir, exist_ok=True)
    mains(file_out=os.path.join(outdir, "s1d_fire_atac_dnase.svg"))
