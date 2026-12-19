import os
import numpy as np
import matplotlib.pyplot as plt

script_dir = os.path.dirname(os.path.abspath(__file__))
data_dir = os.path.join(script_dir, "../data")
output_dir = os.path.join(script_dir, "../figures")

files = [
    ("Super", "ce_rank_no_dist_correctionyoungSE_OSN.txt", "#ff9eb3"),
    ("Stitched", "ce_rank_no_dist_correctionyoungStitched_OSN.txt", "#8c451e"),
    ("Control", "ce_rank_no_dist_correctionOSN_stitched_control0.txt", "#808080"),
]

fig, ax = plt.subplots(figsize=(4, 3.5))
for label, name, color in files:
    odds_ratios = []
    region_keys = set()
    with open(os.path.join(data_dir, name)) as file:
        for line in file:
            if not line.strip() or line.startswith("#"):
                continue
            cell = line.strip().split("\t")
            odds_ratios.append(float(cell[3]))
            region_keys.add(tuple(cell[:3]))
    odds_ratios = np.sort(np.array(odds_ratios))
    if not len(odds_ratios) or not np.all(np.isfinite(odds_ratios)) or np.any(odds_ratios <= 0):
        raise ValueError(f"Invalid or nonpositive scores: {name}")
    print(label, "scores:", len(odds_ratios), "| median:", np.median(odds_ratios),
          "| unique first-three-column keys:", len(region_keys))
    print("Example first three columns:", next(iter(region_keys)))
    ax.step(odds_ratios, np.arange(1, len(odds_ratios)+1)/len(odds_ratios),
            where="post", color=color, linewidth=1.5, label=label)

ax.set_xscale("log")
ax.set_xlim(0.01, 100)
ax.set_ylim(0, 1.1)
ax.set_xlabel("Odds Ratio")
ax.set_ylabel("Proportion")
ax.spines[["top", "right"]].set_visible(False)
ax.legend(loc="lower right", frameon=True)
plt.tight_layout()
os.makedirs(output_dir, exist_ok=True)
plt.savefig(os.path.join(output_dir, "S3D_super_enhancer_ecdf.svg"))
plt.close()
