from matplotlib import pyplot as plt
import seaborn as sns
import math
import numpy as np

x = np.loadtxt("../data/pr_ce43/1_recall.txt", delimiter=",", skiprows=1)  # Skip the header row
y = np.loadtxt("../data/pr_ce43/1_prec.txt", delimiter=",", skiprows=1)

fig = plt.figure(figsize=(3, 3))
plt.tight_layout()
ax = fig.add_subplot(111)  # 111 means 1 row, 1 column, 1st subplot
ax.spines[["right", "top"]].set_visible(False)
ax.spines["bottom"].set_linewidth(1.5)  # Bottom (x-axis) spine
ax.spines["left"].set_linewidth(1.5)  # Left (y-axis) spine
ax.tick_params(axis="both", width=2)

# plt.plot([0, 1], [0, 1], c="black", linewidth=1.5, linestyle="--", alpha=0.7)
plt.plot(x, y, c="black")
ax = plt.gca()
ax.set_xlabel("Recall")
ax.set_ylabel("Precision")
ax.text(0.99, 0.8, "AUPRC %.3f" % 0.614, horizontalalignment="right")  # , fontsize=14)
# plt.savefig("../figures/2b_auc.svg")
plt.savefig("../figures/s5A_precision_recall.svg")
plt.show()
