import os
import re

# gen90 defines motif positions, gen1 is the fixed seq
# keep the gc gain relative to gen1 independently at each generation
inside_file = "../data/INSIDE_jun13.txt"

min_generation = 1
max_generation = 300
expected_length = 1024
require_complete_generations = True

designs = (
    "motif_only",
    "gc_gain_outside_motifs",
    "outside_motif_only",
)

motif_windows_1based = {
    "rep6": (
        ("OSN motif1", 114, 130),
        ("OSN motif2", 605, 621),
        ("Zic3 motif3", 653, 667),
        ("OSN motif4", 937, 953),
    ),
    "rep3": (
        ("ON motif1", 97, 113),
        ("OSN motif2", 381, 397),
        ("SP motif3", 421, 437),
        ("MYOG motif4", 899, 915),
        ("RFX3 motif5", 919, 935),
    ),
    "rep28": (
        ("OSN motif1", 58, 74),
        ("OSN motif2", 412, 428),
        ("OSN motif3", 592, 608),
        ("HNF4 motif4", 673, 689),
        ("OSN motif5", 839, 855),
    ),
}

motifs = {}
for rep, windows in motif_windows_1based.items():
    motifs[rep] = set()
    for name, start, end in windows:
        motifs[rep].update(range(start - 1, end))


def get_rep(name):
    reps = re.findall(r"rep(?:licate)?[\s_-]*(3|6|28)(?!\d)", name.lower())
    if reps:
        (number,) = set(reps)
        return "rep" + number


def apply_design(current, gen1, replicate, design):
    positions = motifs[replicate]
    seq = []
    for i, (a, b) in enumerate(zip(gen1, current)):
        if design == "motif_only":
            keep = i in positions
        elif design == "outside_motif_only":
            keep = i not in positions
        else:
            keep = i not in positions and a in "AT" and b in "GC"
        seq.append(b if keep else a)
    return "".join(seq)


def main():
    with open(inside_file, newline="") as file:
        lines = file.readlines()

    gen1 = {}
    generations = {rep: set() for rep in motifs}
    rows = []
    for line in lines:
        if "gen:" not in line.lower():
            rows.append(line)
            continue
        cell = line.rstrip("\r\n").split("\t")
        gen = int(re.search(r"gen\s*:\s*(\d+)", cell[0].lower())[1])
        rep = get_rep(cell[1])
        if not rep or not min_generation <= gen <= max_generation:
            continue
        seq = cell[2].upper()
        if len(seq) != expected_length or set(seq) - set("ACGT"):
            raise ValueError(cell[1])
        if gen == 1 and rep not in gen1:
            gen1[rep] = seq
        generations[rep].add(gen)
        rows.append((rep, cell, line[len(line.rstrip("\r\n")) :]))

    for rep in generations:
        if require_complete_generations and len(generations[rep]) != max_generation - min_generation + 1:
            raise ValueError(rep)

    name, ext = os.path.splitext(inside_file)
    with open(name + "__gen1_evolution_masks" + (ext or ".txt"), "w", newline="") as file:
        for row in rows:
            if isinstance(row, str):
                file.write(row)
                continue
            rep, cell, ending = row
            for design in designs:
                seq = apply_design(cell[2].upper(), gen1[rep], rep, design)
                fields = [cell[0], cell[1] + "__" + design, seq] + cell[3:]
                file.write("\t".join(fields))
                file.write(ending or ("\n" if design != designs[-1] else ""))


main()
