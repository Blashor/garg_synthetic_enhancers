import os
import math
import numpy as np
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter1d

script_dir = os.path.dirname(os.path.abspath(__file__))
data = os.path.join(script_dir, "../data")
figures = os.path.join(script_dir, "../figures")
os.makedirs(figures, exist_ok=True)

scores = {}
gc = {}
gen_add = 0
with open(os.path.join(data, "INSIDE_jun13.txt")) as file:
    for line in file:
        if "NEW_FILE" in line:
            gen_add += 1
        if "Gen:" not in line:
            continue
        cell = line.strip().split("\t")
        gen = int(cell[0].split("Gen:")[-1]) + gen_add
        if gen > 300:
            continue
        sample = cell[1]
        seq = cell[2].upper()
        # same sqrt(score) and arithmetic replicate mean as 3B / S6C
        scores.setdefault(sample, {}).setdefault(gen, []).append(math.sqrt(float(cell[3])))
        gc.setdefault(sample, {}).setdefault(gen, []).append(
            100 * (seq.count("G") + seq.count("C") + seq.count("S")) /
            sum(seq.count(b) for b in "ACGTWS")
        )

# legacy plots discard Gen 1, and use zero-based plotting indices
gens = list(range(2, 301))
samples = sorted(scores, key=lambda s: int(s.rsplit("rep", 1)[-1]))
if len(samples) != 40:
    raise ValueError(f"Expected 40 replicates, found {len(samples)}")
bad = [(s, g, len(scores[s].get(g, []))) for s in samples for g in gens
       if len(scores[s].get(g, [])) != 4]
if bad:
    print("Missing or non-four-survivor replicate/generation groups:", bad[:15])
    raise ValueError(f"{len(bad)} incomplete groups")
print("S6C: 40 replicates, generations 2-300, four survivors per replicate/generation")

colors = list(plt.get_cmap("tab20").colors) + list(plt.get_cmap("tab20b").colors)
smooth_score = {}
derivative = {}
gc_mean = {}
for sample in samples:
    smooth_score[sample] = gaussian_filter1d([np.mean(scores[sample][g]) for g in gens], sigma=10)
    derivative[sample] = np.gradient(smooth_score[sample])
    gc_mean[sample] = [np.mean(gc[sample][g]) for g in gens]

for name, values, ylabel in [
    ("S6C_all_replicates_OR", smooth_score, "Odds Ratio"),
    ("S6C_all_replicates_derivative", derivative, "First Derivative"),
    ("S6C_all_replicates_GC", gc_mean, "%GC Content"),
]:
    fig, ax = plt.subplots(figsize=(4, 3))
    for sample, color in zip(samples, colors):
        ax.plot(range(len(gens)), values[sample], color=color, linewidth=1.2, alpha=0.9)
    ax.set(xlabel="Generation Number", ylabel=ylabel, xlim=(0, 300))
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(os.path.join(figures, name + ".svg"))
    plt.close(fig)
    print(name, "saved")

# middle panel, same data and smoothing; output distinct from legacy script
fig, ax = plt.subplots(figsize=(4, 3))
highlights = {"line256rep3": "#7192BE", "line256rep6": "#c03830", "line256rep28": "#9cd7a4"}
for sample in samples:
    if sample not in highlights:
        ax.plot(range(len(gens)), derivative[sample], color="black", alpha=0.5, linewidth=1)
for sample in samples:
    if sample in highlights:
        ax.plot(range(len(gens)), derivative[sample], color=highlights[sample], linewidth=2)
ax.set(xlabel="Generation Number", ylabel="First Derivative", xlim=(0, 300))
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(os.path.join(figures, "S6C_highlighted_derivative_300.svg"))
plt.close(fig)
print("S6C maximum derivative:", max(np.max(v) for v in derivative.values()))
