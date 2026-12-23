import argparse
import json
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import h5py
import numpy as np

parser = argparse.ArgumentParser()
parser.add_argument("setup", type=Path)
parser.add_argument("parents", type=Path)
parser.add_argument("model")
parser.add_argument("basenji", type=Path)
parser.add_argument("output", type=Path)
parser.add_argument("--batch-size", type=int, default=256)
args = parser.parse_args()

# same geometry and score as INSIDE.py
with open(args.setup) as file:
    setup_obj = json.load(file)
geometry = {
    (line["enh_len"], line["margin"], line["center_len"])
    for line in setup_obj.values()
}
if len(geometry) != 1:
    sys.exit("No-selection scoring expects one shared geometry. Check setup JSON.")

enh_len, margin, center_len = geometry.pop()
seq_len = enh_len * 2 + margin * 4
half_loci_size = (131072 - seq_len - center_len) // 2
left = right = "T" * half_loci_size
center = "T" * center_len
if half_loci_size < 0 or len(left) + seq_len + len(center) + len(right) != 131072:
    sys.exit("Sequence geometry does not produce 131072 bp")

l_start = half_loci_size + margin
l_end = l_start + enh_len
r_start = l_end + margin + center_len + margin
score_regions = [(l_start, l_end), (r_start, r_start + enh_len)]
track = 1

basenji = args.basenji.resolve()
predict_script = basenji / "bin/basenji_predict_bed.py"
model_dir = basenji / "models" / args.model
params = model_dir / "params.json"
trained_model = model_dir / "model_best.h5"
targets = basenji / "data" / args.model / "targets.txt"
for path in [predict_script, params, trained_model, targets, args.parents]:
    if not path.is_file():
        sys.exit(f"Missing: {path}")

if args.batch_size < 1:
    sys.exit("Batch size must be positive")
if args.output.exists():
    sys.exit(f"Will not overwrite {args.output}")
args.output.parent.mkdir(parents=True, exist_ok=True)

# inputs are the four INSIDE columns; ignore headers but never use the old score
parents = []
with open(args.parents) as file:
    for line in file:
        if not line.startswith("Gen:"):
            continue
        gen, name, seq, old_score = line.rstrip("\r\n").split("\t")
        if len(seq) != seq_len:
            sys.exit(f"{gen} {name}: length {len(seq)} != expected {seq_len}")
        parents.append((gen, name, seq))

if not parents:
    sys.exit("No INSIDE sequence rows")

print(f"Model {args.model} | {len(parents)} sequences | enhancer {enh_len} margin {margin} center {center_len}", flush=True)
# write to a separate temporary file; only publish scores after all batches finish
fd, output_tmp = tempfile.mkstemp(prefix=".scores_", dir=args.output.parent)
os.close(fd)
try:
    with open(output_tmp, "w") as out:
        for start in range(0, len(parents), args.batch_size):
            batch = parents[start:start+args.batch_size]
            with tempfile.TemporaryDirectory(prefix="INSIDE_no_selection_", dir=args.output.parent) as tmp:
                tmp = Path(tmp)
                fasta = tmp / "INSIDE_seqs.fa"
                bed = tmp / "INSIDE_seqs.bed"
                pred_dir = tmp / args.model
                ids = []
                with open(fasta, "w") as fa, open(bed, "w") as bf:
                    for i, (gen, name, seq) in enumerate(batch, 1):
                        seq_id = "l_1_s_" + str(i)
                        ids.append(seq_id)
                        seq_left, seq_right = seq[:len(seq)//2], seq[len(seq)//2:]
                        fa.write(f">{seq_id}\n{left}{seq_left}{center}{seq_right}{right}\n")
                        bf.write(f"{seq_id}\t0\t131072\t\n")

                subprocess.run(["samtools", "faidx", str(fasta)], check=True)
                subprocess.run([
                    sys.executable, str(predict_script), "-f", str(fasta),
                    "-o", str(pred_dir), "--rc", "-t", str(targets),
                    str(params), str(trained_model), str(bed),
                ], cwd=basenji / "bin", check=True)

                with h5py.File(pred_dir / "predict.h5", "r") as hf:
                    chrom = [s.decode() if isinstance(s, bytes) else str(s) for s in hf["chrom"][:]]
                    preds = hf["preds"]
                    if len(chrom) != len(ids) or set(chrom) != set(ids) or preds.shape[0] != len(ids):
                        sys.exit("Prediction rows do not match input BED IDs")
                    rows = {name: i for i, name in enumerate(chrom)}
                    for seq_id, (gen, name, seq) in zip(ids, batch):
                        stat = 1
                        for region in score_regions:
                            bin_start = math.floor(region[0] / 128)
                            bin_end = math.ceil(region[1] / 128)
                            if bin_end > preds.shape[1] or track >= preds.shape[2]:
                                sys.exit("Prediction dimensions do not cover the archived score regions")
                            stat *= np.mean(preds[rows[seq_id], bin_start:bin_end, track])
                        if not np.isfinite(stat):
                            sys.exit(f"Nonfinite prediction score: {name}")
                        out.write(f"{gen}\t{name}\t{seq}\t{stat}\n")
            print(f"Scored {min(start+len(batch), len(parents))}/{len(parents)}", flush=True)
    if args.output.exists():
        sys.exit(f"Will not overwrite {args.output}")
    os.link(output_tmp, args.output)
finally:
    if os.path.exists(output_tmp):
        os.remove(output_tmp)
print("Scores:", args.output)
