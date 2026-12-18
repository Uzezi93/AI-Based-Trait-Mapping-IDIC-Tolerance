#!/usr/bin/env python3

"""Select the exact gene intervals needed for full-panel haplotype calls."""

import argparse
import csv


parser = argparse.ArgumentParser()
parser.add_argument("--definitions", required=True)
parser.add_argument("--all-regions", required=True)
parser.add_argument("--output", required=True)
args = parser.parse_args()

with open(args.definitions, newline="", encoding="utf-8-sig") as handle:
    definitions = list(csv.DictReader(handle))

target_rap = {x["RAP_ID"] for x in definitions}
found = {}
with open(args.all_regions, encoding="utf-8") as handle:
    for line in handle:
        if not line.strip():
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 4:
            raise SystemExit(f"Invalid interval row: {line.rstrip()}")
        chromosome, start, end, gene = fields[:4]
        if gene in target_rap:
            found[gene] = (chromosome, start, end, gene)

missing = sorted(target_rap - set(found))
if missing:
    raise SystemExit("Missing target gene intervals: " + ", ".join(missing))

with open(args.output, "w", encoding="utf-8") as handle:
    for gene in sorted(found):
        handle.write("\t".join(found[gene]) + "\n")

print(f"Selected {len(found)} target gene intervals.")

