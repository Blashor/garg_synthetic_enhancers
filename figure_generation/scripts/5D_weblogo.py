import argparse
from math import log2
import subprocess
from pathlib import Path

parser = argparse.ArgumentParser()
parser.add_argument("--through", type=int, choices=[150, 300], default=150)
args = parser.parse_args()

data = Path(__file__).resolve().parent.parent / "data"
outdir = data.parent / "figures" / "weblogos"
survivors = 4
dist_from_start = 32
pval = 10**-6
gen_add = 0
itr = -1
sequences = {}
with open(data / "INSIDE_jun13.txt") as file:
    for line in file:
        if "NEW_FILE" in line:
            gen_add += 1
        if "Gen:" not in line:
            continue
        itr += 1
        cell = line.strip().split("\t")
        gen = int(cell[0].split("Gen:")[-1]) + gen_add
        name = cell[1] + "_" + str(itr % survivors + 1)
        sequences.setdefault((name, gen), cell[2])

groups = {
    "OSN": {"PO5F1", "POU5F1", "OCT4", "SOX2", "NANOG"},
    "OCT4": {"PO5F1", "POU5F1", "OCT4"},
    "SOX2": {"SOX2"},
    "NANOG": {"NANOG"},
}
for motif in [
    "ZIC3",
    "BACH2",
    "LEF1",
    "CTCF",
    "KLF4",
    "SP1",
    "SP2",
    "SP3",
    "REST",
    "PO2F1",
    "PO2F2",
    "PO3F1",
    "MYOG",
    "RFX3",
]:
    groups[motif] = {motif}
positions = {name: [] for name in groups}
with open(data / "INSIDE_40_definitive/fimo.tsv") as file:
    for line in file:
        cell = line.strip().split("\t")
        if len(cell) < 10 or cell[0] == "motif_id" or line.startswith("#"):
            continue
        i_line, gen, surv_rep, score = cell[2].split("_")
        if gen != "G150" or float(cell[7]) >= pval:
            continue
        motif = cell[0].split("_")[0]
        name = i_line + "_" + surv_rep
        pos = (int(cell[3]) + int(cell[4])) // 2
        seq = sequences[name, 150]
        if len(seq[pos - dist_from_start : pos + dist_from_start]) != 2 * dist_from_start:
            continue
        for group, motifs in groups.items():
            if motif in motifs:
                positions[group].append((name, pos))

outdir.mkdir(parents=True, exist_ok=True)
with open(outdir / "logo_counts.tsv", "w") as counts:
    counts.write("motif\tgeneration\tsequences\n")
    for group in groups:
        folder = outdir / group
        folder.mkdir(exist_ok=True)
        anchors = positions[group]
        # pooled OSN: one instance per distinct survivor and center
        if group == "OSN":
            anchors = list(dict.fromkeys(anchors))
        if not anchors:
            print("No G150 hits:", group)
            counts.write(f"{group}\t150\t0\n")
            continue
        for gen in [1] + list(range(30, args.through + 1, 30)):
            fasta = folder / f"def_{group}_G{gen}.fa"
            alignment = []
            with open(fasta, "w") as out:
                for i, (name, pos) in enumerate(anchors):
                    seq = sequences[name, gen][pos - dist_from_start : pos + dist_from_start]
                    if len(seq) != 2 * dist_from_start:
                        raise ValueError(f"Wrong sequence length: {name} G{gen}")
                    out.write(f">{name}_{i}\n{seq}\n")
                    alignment.append(seq.upper())
            counts.write(f"{group}\t{gen}\t{len(anchors)}\n")
            # empirical base frequencies and log2 odds against a 0.25 background
            # PWM uses 0.5 pseudocount per base; PPM is unsmoothed
            with open(fasta.with_suffix(".ppm.tsv"), "w") as ppm, open(fasta.with_suffix(".pwm.tsv"), "w") as pwm:
                ppm.write("position\tA\tC\tG\tT\n")
                pwm.write("position\tA\tC\tG\tT\n")
                for pos in range(2 * dist_from_start):
                    n = [sum(seq[pos] == base for seq in alignment) for base in "ACGT"]
                    total = sum(n)
                    freq = [v / total if total else float("nan") for v in n]
                    weights = [log2((v + 0.5) / (total + 2) / 0.25) for v in n]
                    ppm.write(str(pos + 1) + "\t" + "\t".join(f"{v:.8f}" for v in freq) + "\n")
                    pwm.write(str(pos + 1) + "\t" + "\t".join(f"{v:.8f}" for v in weights) + "\n")
            for fmt, ext in [("pdf", "pdf"), ("logodata", "txt")]:
                cmd = ["weblogo", "-f", str(fasta), "--format", fmt]
                if fmt == "pdf":
                    cmd += [
                        "--aspect-ratio",
                        "30",
                        "--color-scheme",
                        "classic",
                        "--stacks-per-line",
                        "100",
                        "--resolution",
                        "300",
                        "--title",
                        f"Generation: {gen}",
                    ]
                result = subprocess.run(cmd, check=True, capture_output=True)
                (folder / f"def_{group}_G{gen}.{ext}").write_bytes(result.stdout)
            print(group, gen, len(anchors))
