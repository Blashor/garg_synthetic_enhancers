import math
import matplotlib.pyplot as plt
import seaborn as sns
import os
import mpl_style
import numpy as np


def main(file_name="../data/3runs-FIRE.bed", file_out=""):
    mpl_style.set_style(figsize=(4.5, 4.5))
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
    size_arr = []
    with open(file_name) as file:
        for line in file:
            cell = line.split("\t")
            size_arr.append(int(cell[2]) - int(cell[1]))
    print(np.median(size_arr), np.quantile(size_arr, [0.10, 0.50, 0.90]))
    sns.ecdfplot(data=size_arr, color="black")
    plt.ylim([0, 1.1])
    plt.xlim([0, 30000])
    plt.savefig(file_out)
    plt.show()


# sys.exit()
main(file_name="../data/3runs-fire-fibers.bed", file_out="../figures/S1B_fire_fibers_ecdf.svg")
# main(file_out="../figures/s2d_fire_region.svg")
