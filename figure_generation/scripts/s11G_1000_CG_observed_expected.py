import os
import numpy as np
import matplotlib.pyplot as plt
import INSIDE_1000_enhs

script_dir = os.path.dirname(os.path.abspath(__file__))
data = os.path.join(script_dir, "../data")
figures = os.path.join(script_dir, "../figures")
os.makedirs(figures, exist_ok=True)

# same endogenous enhancer boundaries as the S11G mutation heatmap
lengths = {}
for name, region1, region2 in INSIDE_1000_enhs.return_enhs():
    start1, end1 = map(int, region1.split(":")[1].split("-"))
    start2, end2 = map(int, region2.split(":")[1].split("-"))
    lengths[name] = (end1-start1, end2-start2)

seqs = {}
with open(os.path.join(data, "INSIDE_1000.txt")) as file:
    for line in file:
        if not line.startswith("Gen:"):
            continue
        cell = line.strip().split("\t")
        gen = int(cell[0].split(":")[-1])
        if not 1 <= gen <= 50:
            continue
        name = cell[1]
        if name.endswith("_rep1"):
            name = name[:-5]
        if name not in lengths:
            raise ValueError(f"Unknown enhancer pair: {cell[1]}")
        seq = cell[2].upper()
        l1, l2 = lengths[name]
        if len(seq) != l1 + l2:
            raise ValueError(f"{name} G{gen}: sequence length {len(seq)} != expected {l1+l2}")
        key = (name, gen)
        if key in seqs and seqs[key] != seq:
            raise ValueError(f"Multiple distinct sequences for {name} G{gen}")
        seqs[key] = seq

missing = [(name, gen) for name in lengths for gen in range(1, 51) if (name, gen) not in seqs]
if missing or len(lengths) != 1000:
    print("Missing pair/generation examples:", missing[:10])
    raise ValueError(f"Expected 1000 pairs x 50 generations: {len(lengths)} pairs, {len(missing)} missing")
print("S11G: 1000 endogenous pairs, all 50 generations, variable enhancer lengths verified")

# same observed/expected per-enhancer calculation as 5E.
# do not count a dinucleotide spanning the two concatenated enhancers
dinucs = ["CG", "GC", "CC", "GG"]
values = {name: [] for name in dinucs}
n_used = {name: [] for name in dinucs}
for gen in range(1, 51):
    ratios = {name: [] for name in dinucs}
    for pair, (l1, l2) in lengths.items():
        full = seqs[pair, gen]
        for seq in (full[:l1], full[l1:]):
            g, c = seq.count("G"), seq.count("C")
            expected = {"CG": g*c/len(seq), "GC": g*c/len(seq),
                        "CC": c*c/len(seq), "GG": g*g/len(seq)}
            for dinuc in dinucs:
                if expected[dinuc] > 0:
                    obs = sum(seq[i:i+2] == dinuc for i in range(len(seq)-1))
                    ratios[dinuc].append(obs / expected[dinuc])
    for dinuc in dinucs:
        values[dinuc].append(np.mean(ratios[dinuc]))
        n_used[dinuc].append(len(ratios[dinuc]))

fig, ax = plt.subplots(figsize=(4, 3))
for dinuc in dinucs:
    ax.plot(range(1, 51), values[dinuc], "-o", markersize=2, label=dinuc)
    print(dinuc, "G1:", round(values[dinuc][0], 4), "| G50:", round(values[dinuc][-1], 4),
          "| contributing enhancers:", min(n_used[dinuc]), "-", max(n_used[dinuc]))
ax.set(xlabel="Generation Number", ylabel="Frequency (Observed/Expected)")
ax.spines[["top", "right"]].set_visible(False)
ax.legend(loc="lower right")
fig.tight_layout()
fig.savefig(os.path.join(figures, "S11G_1000_CG_observed_expected.svg"))
plt.close(fig)

with open(os.path.join(figures, "S11G_1000_CG_observed_expected.tsv"), "w") as out:
    out.write("generation\t" + "\t".join(dinucs) + "\n")
    for i in range(50):
        out.write(str(i+1) + "\t" + "\t".join(str(values[d][i]) for d in dinucs) + "\n")
print("Review: manuscript lower-panel values suggest O/E ratio, not the subtraction described in caption.")
