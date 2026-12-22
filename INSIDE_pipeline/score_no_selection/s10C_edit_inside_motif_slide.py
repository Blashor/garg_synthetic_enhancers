#!/usr/bin/env python3
"""
slide_G90_motifs.py

For each G90 FIMO motif hit:
- use only the matching G90 INSIDE sequence
- extract a 17-bp window: motif midpoint +/- 8 bp
- slide that exact 17-bp motif window across all valid positions
- never change sequence length
- append name as: _<motif_id>_<original_center>_<new_center>
"""

import os
import re
import sys
from pathlib import Path

folder = Path(__file__).resolve().parent
data = folder.parent.parent / "figure_generation/data"
inputs = folder / "inputs"
inputs.mkdir(exist_ok=True)

INSIDE_file = data / "INSIDE_jun13.txt"
fimo_file = data / "INSIDE_40_definitive/fimo.tsv"
output_file = inputs / "INSIDE_jun13_G90_motif_slide.txt"
if len(sys.argv) > 1:
    output_file = Path(sys.argv[1])

survivors = 4
motif_gen = "G90"
slide_radius = 8
fimo_pval = 1e-6


def parse_inside():
    holder = {}
    gen_add = 0
    itr = -1

    with open(INSIDE_file) as f:
        for raw in f:
            line = raw.rstrip("\n")

            if "NEW_FILE" in line:
                gen_add += 1
                continue

            if "Gen:" not in line:
                continue

            itr += 1
            surv = (itr % survivors) + 1

            cell = line.split("\t")
            gen = "G" + str(int(cell[0].split("Gen:")[-1]) + gen_add)
            lname = cell[1] + "_" + str(surv)

            holder.setdefault(lname, {})[gen] = cell[:]

    return holder


def get_g90_motifs(holder):
    motifs = []

    with open(fimo_file) as f:
        for line in f:
            cell = line.rstrip("\n").split("\t")

            if len(cell) <= 5 or cell[0] == "motif_id":
                continue

            if float(cell[-3]) >= fimo_pval:
                continue

            motif_id = cell[0]

            try:
                i_line, gen, surv_rep, score = cell[2].split("_")
            except ValueError:
                continue

            if gen != motif_gen:
                continue

            lname = i_line + "_" + surv_rep

            if lname not in holder:
                continue

            if motif_gen not in holder[lname]:
                continue

            seq = holder[lname][motif_gen][2]
            center = (int(cell[3]) + int(cell[4])) // 2

            start = center - slide_radius
            end = center + slide_radius + 1

            # Require full 17-bp window. This avoids edge-truncated motifs.
            if start < 0 or end > len(seq):
                continue

            motif_seq = seq[start:end]

            motifs.append(
                {
                    "lname": lname,
                    "motif_id": motif_id,
                    "center": center,
                    "motif_seq": motif_seq,
                }
            )

    return motifs


def replace_window(seq, insert_seq, new_start):
    insert_len = len(insert_seq)
    return seq[:new_start] + insert_seq + seq[new_start + insert_len :]


def write_slid_motifs(holder, motifs):
    os.makedirs(os.path.dirname(output_file), exist_ok=True)

    out = []

    for motif in motifs:
        lname = motif["lname"]


        allowed_reps = {"3", "6", "28"}

        m = re.search(r"rep(\d+)", lname)
        if m is None or m.group(1) not in allowed_reps:
            continue
        motif_id = motif["motif_id"]
        original_center = motif["center"]
        motif_seq = motif["motif_seq"]
        motif_len = len(motif_seq)

        base_cell = holder[lname][motif_gen][:]
        seq = base_cell[2]

        for new_start in range(0, len(seq) - motif_len + 1):
            new_center = new_start + motif_len // 2

            new_cell = base_cell[:]
            new_cell[1] = f"{base_cell[1]}_{motif_id.split('_')[0]}_{original_center}_{new_center}"
            new_cell[2] = replace_window(seq, motif_seq, new_start)

            assert len(new_cell[2]) == len(seq)

            out.append("\t".join(new_cell) + "\n")

    with open(output_file, "x") as f:
        f.writelines(out)

    print("Motifs found:", len(motifs))
    print("Lines written:", len(out))
    print("Wrote", os.path.abspath(output_file))


if __name__ == "__main__":
    holder = parse_inside()
    motifs = get_g90_motifs(holder)
    write_slid_motifs(holder, motifs)
