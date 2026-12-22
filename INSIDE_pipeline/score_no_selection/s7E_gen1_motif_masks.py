from pathlib import Path
import sys

folder = Path(__file__).resolve().parent
data = folder.parent.parent / "figure_generation/data"
inputs = folder / "inputs"
inputs.mkdir(exist_ok=True)

inside_file = data / "INSIDE_jun13.txt"
output_file = inputs / "INSIDE_jun13__gen1_evolution_masks.txt"
if len(sys.argv) > 1:
    output_file = Path(sys.argv[1])
last_gen = 300

# gen90 motif positions, 1 based
windows = {
    "line256rep3": [(97, 113), (381, 397), (421, 437), (899, 915), (919, 935)],
    "line256rep6": [(114, 130), (605, 621), (653, 667), (937, 953)],
    "line256rep28": [(58, 74), (412, 428), (592, 608), (673, 689), (839, 855)],
}
motifs = {
    rep: {i for start, end in regions for i in range(start - 1, end)}
    for rep, regions in windows.items()
}

# first gen1 survivor per rep
gen1 = {}
with open(inside_file) as file:
    for line in file:
        if line.startswith("Gen:"):
            cell = line.rstrip("\r\n").split("\t")
            if int(cell[0].split(":")[1]) == 1 and cell[1] in motifs:
                gen1.setdefault(cell[1], cell[2].upper())

with open(inside_file) as file, open(output_file, "x") as out:
    for line in file:
        if not line.startswith("Gen:"):
            continue
        cell = line.rstrip("\r\n").split("\t")
        rep = cell[1]
        if rep not in motifs or not 1 <= int(cell[0].split(":")[1]) <= last_gen:
            continue

        fixed = gen1[rep]
        seq = cell[2].upper()
        positions = motifs[rep]
        motif_only = []
        gc_gain = []
        outside_only = []
        if len(fixed) != len(seq):
            raise ValueError("Different sequence lengths for " + rep)
        for i, (a, b) in enumerate(zip(fixed, seq)):
            in_motif = i in positions
            motif_only.append(b if in_motif else a)
            gc_gain.append(b if not in_motif and a in "AT" and b in "GC" else a)
            outside_only.append(a if in_motif else b)

        for suffix, bases in [
            ("motif_only", motif_only),
            ("gc_gain_outside_motifs", gc_gain),
            ("outside_motif_only", outside_only),
        ]:
            out.write("\t".join([cell[0], rep + "__" + suffix, "".join(bases)] + cell[3:]) + "\n")
