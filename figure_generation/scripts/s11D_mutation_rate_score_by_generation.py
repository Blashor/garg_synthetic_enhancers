import glob
import math
import numpy as np
import matplotlib.pyplot as plt

scores = {}
for path in sorted(glob.glob("../data/mutRatesD92308*.out")):
    with open(path) as file:
        for line in file:
            if not line.startswith("Gen:"):
                continue
            cell = line.rstrip().split("\t")
            gen = int(cell[0].split(":")[-1])
            locus, rate = cell[1].rsplit("_rep1", 1)
            scores.setdefault((locus, float(rate), gen), []).append(math.sqrt(float(cell[-1])))

rates = [1, 2, 4, 8, 16]
gens = range(1, 71)
loci = sorted(set(key[0] for key in scores))
loci = [locus for locus in loci if all(len(scores.get((locus, rate, gen), [])) == 4
        for rate in rates for gen in gens)]

fig, ax = plt.subplots(figsize=(5, 7))
for rate in rates:
    values = np.array([[np.mean(scores[locus, rate, gen]) for gen in gens] for locus in loci])
    ax.plot(gens, values.mean(axis=0), linewidth=2, label=str(rate))

plt.xlabel("Generation")
plt.ylabel("Score")
plt.xlim(0, 70)
plt.ylim(bottom=0)
ax.legend(title="Mutation rate", frameon=False)
ax.spines[["right", "top"]].set_visible(False)
ax.spines["bottom"].set_linewidth(1.5)
ax.spines["left"].set_linewidth(1.5)
ax.tick_params(axis="both", width=2)
fig.subplots_adjust(bottom=0.25)
fig.tight_layout()
plt.savefig("../figures/S11D_mutation_rate_score_by_generation.svg", dpi=200, bbox_inches="tight")
plt.show()
