from pathlib import Path
import sys

folder = Path(__file__).resolve().parent
data = folder.parent.parent / "figure_generation/data"
inputs = folder / "inputs"
inputs.mkdir(exist_ok=True)

inside_file = data / "INSIDE_jun13.txt"
output_file = inputs / "INSIDE_jun13__swap_flip.txt"
if len(sys.argv) > 1:
    output_file = Path(sys.argv[1])
reps = ("line256rep3", "line256rep6")
last_gen = 150
complement = str.maketrans("ACGTacgt", "TGCAtgca")

with open(inside_file) as file, open(output_file, "x") as out:
    for line in file:
        if not line.startswith("Gen:"):
            continue
        cell = line.rstrip("\r\n").split("\t")
        if cell[1] not in reps or not 1 <= int(cell[0].split(":")[1]) <= last_gen:
            continue

        seq = cell[2].upper()
        e1 = seq[:512]
        e2 = seq[512:]
        left_rc = e1.translate(complement)[::-1]
        right_rc = e2.translate(complement)[::-1]

        # keep the original too so it gets scored with the edits
        for suffix, edited in [
            ("", seq),
            ("_rightRC", e1 + right_rc),
            ("_leftRC", left_rc + e2),
            ("_swap", e2 + e1),
            ("_bothRC", left_rc + right_rc),
        ]:
            out.write("\t".join([cell[0], cell[1] + suffix, edited] + cell[3:]) + "\n")
