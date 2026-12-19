import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import INSIDE_1000_enhs
import random


def set_style():
    fig = plt.figure()
    ax = fig.add_subplot(111)  # 111 means 1 row, 1 column, 1st subplot
    ax.spines[["right", "top"]].set_visible(False)
    ax.spines["bottom"].set_linewidth(1.5)  # Bottom (x-axis) spine
    ax.spines["left"].set_linewidth(1.5)  # Left (y-axis) spine
    ax.tick_params(axis="both", width=2)


# inside_path = "../data/INSIDE256_10reps.out"
inside_path = "../data/INSIDE_jun13.txt"
# inside_path = "../data/promoter_5000_holdout_merged_gen1-150.out"
# fimo_folder = "../data/INSIDE_10_150"
enh_strings = np.zeros([40, 300, 2]).tolist()
i = 0
with open(inside_path) as file:
    for line in file:
        cell = line.split("\t")
        # print(cell)
        if i == 0:
            i += 1
            continue
        enh_num = int(cell[1].split("rep")[1]) - 1

        gen_num = int(cell[0].split(": ")[-1]) - 1
        if gen_num < 300:
            e1 = cell[2][:512]
            e2 = cell[2][512:]

            enh_strings[enh_num][gen_num][0] = e1
            enh_strings[enh_num][gen_num][1] = e2


def count_dinucs(seq, dinucs):
    return sum(seq[i : i + 2] in dinucs for i in range(len(seq) - 1))


def count_gc(seq):
    return seq.count("G"), seq.count("C")


dinuc_sets = {
    "CG": {"CG"},
    "GC": {"GC"},
    "CC": {"CC"},
    "GG": {"GG"},
}
set_style()
for name, dinucs in dinuc_sets.items():
    gens = []
    counts = []

    for gen in range(150):
        total = 0
        nseq = 0

        for e in enh_strings:
            seq_1 = e[gen][0]
            seq_2 = e[gen][1]

            if seq_1 != 0:
                observed = count_dinucs(seq_1, dinucs)
                g, c = count_gc(seq_1)
                if name in {"CG", "GC"}:
                    expected = (g * c) / len(seq_1)
                elif name == "CC":
                    expected = (c * c) / len(seq_1)
                elif name == "GG":
                    expected = (g * g) / len(seq_1)
                if expected == 0:
                    continue
                total += observed / expected
                nseq += 1
            if seq_2 != 0:
                observed = count_dinucs(seq_2, dinucs)
                g, c = count_gc(seq_2)
                if name in {"CG", "GC"}:
                    expected = (g * c) / len(seq_2)
                elif name == "CC":
                    expected = (c * c) / len(seq_2)
                elif name == "GG":
                    expected = (g * g) / len(seq_2)
                if expected == 0:
                    continue
                total += observed / expected
                nseq += 1

        gens.append(gen + 1)
        # counts.append(total)  # total dinucs across all seqs in generation
        counts.append(total / nseq)  # use this instead for avg per sequence

    # set_style()
    plt.plot(gens, counts, "-o", markersize=2, label=f"{name}")

    plt.xlabel("Generation")
    # plt.ylabel(f"{name} dinucleotide count")
    # plt.title(f"{name} dinucleotides across generations")
    plt.tight_layout()
plt.legend()
plt.savefig("../figures/5E_CG_observed_expected.svg")
plt.show()
# plt.savefig(f"../figures/{name}_dinuc_count_by_generation.svg")
