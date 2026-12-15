from glob import glob
import os
import argparse

parser = argparse.ArgumentParser()
parser.add_argument("files", nargs="*", default=["../data/mutRatesD92308*.out"])
parser.add_argument("--through-generation", type=int)
args = parser.parse_args()

rates = [1, 2, 4, 8, 16]
pairs = {rate: {} for rate in rates}
files = set()
for pattern in args.files:
    paths = glob(os.path.expanduser(pattern))
    if not paths:
        raise FileNotFoundError(pattern)
    files.update(os.path.realpath(f) for f in paths)

for f in sorted(files):
    seen = set()
    with open(f, encoding="utf-8-sig") as file:
        for line in file:
            if line.startswith("Gen:"):
                cell = line.split("\t")
                gen = int(cell[0].split(":")[1])
                pair, rate = cell[1].rsplit("_rep1", 1)
                rate = float(rate)
                if pair not in pairs[rate]:
                    pairs[rate][pair] = set()
                pairs[rate][pair].add(gen)
                seen.add(pair)
    print(os.path.basename(f), len(seen))

for rate in rates:
    print(rate, len(pairs[rate]))

groups = [set(pairs[rate]) for rate in rates]
shared = set.intersection(*groups)
print("total", len(set.union(*groups)))
print("all rates", len(shared))

if args.through_generation:
    gens = set(range(1, args.through_generation + 1))
    complete = [pair for pair in shared if all(gens <= pairs[rate][pair] for rate in rates)]
    print("through", args.through_generation, len(complete))
