#!/usr/bin/env python3

"""Build haplotype labels from a PLINK additive-dosage .raw file."""

import argparse
import csv
from collections import Counter


parser = argparse.ArgumentParser()
parser.add_argument("--raw", required=True)
parser.add_argument("--sample-output", required=True)
parser.add_argument("--summary-output", required=True)
parser.add_argument("--minimum-count", type=int, default=3)
args = parser.parse_args()

with open(args.raw) as handle:
    rows = [line.split() for line in handle if line.strip()]

if not rows:
    raise SystemExit("The PLINK .raw file is empty.")

header = rows[0]
variant_names = header[6:]
records = []
for row in rows[1:]:
    if len(row) < 6:
        continue
    values = row[6:]
    if not values or any(x in {"NA", "nan", ""} for x in values):
        continue
    pattern = "|".join(values)
    records.append((row[1], pattern))

counts = Counter(pattern for _, pattern in records)
retained = [(pattern, count) for pattern, count in counts.items()
            if count >= args.minimum_count]
retained.sort(key=lambda item: (-item[1], item[0]))
labels = {pattern: f"H{i + 1}" for i, (pattern, _) in enumerate(retained)}

with open(args.sample_output, "w", newline="") as handle:
    writer = csv.writer(handle)
    writer.writerow(["IID", "Haplotype", "Allele_pattern"])
    for iid, pattern in records:
        if pattern in labels:
            writer.writerow([iid, labels[pattern], pattern])

with open(args.summary_output, "w", newline="") as handle:
    writer = csv.writer(handle)
    writer.writerow(["Haplotype", "Count", "Allele_pattern", "Variant_order"])
    for pattern, count in retained:
        writer.writerow([labels[pattern], count, pattern, "|".join(variant_names)])
