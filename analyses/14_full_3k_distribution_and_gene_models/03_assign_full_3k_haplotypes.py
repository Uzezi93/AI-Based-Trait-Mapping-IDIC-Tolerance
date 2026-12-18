#!/usr/bin/env python3

"""Assign full-panel haplotypes while preserving the study haplotype label."""

import argparse
import csv
from collections import Counter


parser = argparse.ArgumentParser()
parser.add_argument("--raw", required=True)
parser.add_argument("--definitions", required=True)
parser.add_argument("--rap-id", required=True)
parser.add_argument("--sample-output", required=True)
parser.add_argument("--summary-output", required=True)
parser.add_argument("--minimum-count", type=int, default=3)
args = parser.parse_args()

with open(args.definitions, newline="", encoding="utf-8-sig") as handle:
    definitions = [
        row for row in csv.DictReader(handle)
        if row["RAP_ID"] == args.rap_id
    ]

if not definitions:
    raise SystemExit(f"No favorable definition was found for {args.rap_id}.")

with open(args.raw, encoding="utf-8") as handle:
    rows = [line.split() for line in handle if line.strip()]

if not rows:
    raise SystemExit("The PLINK .raw file is empty.")

variant_names = rows[0][6:]
observed_order = "|".join(variant_names)
expected_orders = {x["variant_order"] for x in definitions}
if expected_orders != {observed_order}:
    raise SystemExit(
        "Variant order does not match the 372-accession definition for "
        f"{args.rap_id}.\nObserved: {observed_order}\n"
        f"Expected: {'; '.join(sorted(expected_orders))}"
    )

favorable_patterns = {
    x["allele_pattern"]: x["study_haplotype"] for x in definitions
}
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
all_patterns = set(counts)

# Preserve the study label for favorable patterns. Give all other full-panel
# patterns descriptive labels that cannot be confused with study H labels.
other_patterns = sorted(
    [x for x in all_patterns if x not in favorable_patterns],
    key=lambda x: (-counts[x], x),
)
other_labels = {pattern: f"3K_other_{i + 1}" for i, pattern in enumerate(other_patterns)}

with open(args.sample_output, "w", newline="", encoding="utf-8") as handle:
    writer = csv.writer(handle)
    writer.writerow([
        "IID", "RAP_ID", "Full_panel_haplotype", "Allele_pattern",
        "Is_favorable", "Study_haplotype",
    ])
    for iid, pattern in records:
        study_label = favorable_patterns.get(pattern, "")
        label = study_label if study_label else other_labels[pattern]
        writer.writerow([
            iid, args.rap_id, label, pattern,
            "TRUE" if study_label else "FALSE", study_label,
        ])

with open(args.summary_output, "w", newline="", encoding="utf-8") as handle:
    writer = csv.writer(handle)
    writer.writerow([
        "RAP_ID", "Full_panel_haplotype", "Count", "Allele_pattern",
        "Variant_order", "Is_favorable", "Study_haplotype",
        "Count_at_least_minimum",
    ])
    for pattern in sorted(all_patterns, key=lambda x: (-counts[x], x)):
        study_label = favorable_patterns.get(pattern, "")
        label = study_label if study_label else other_labels[pattern]
        writer.writerow([
            args.rap_id, label, counts[pattern], pattern, observed_order,
            "TRUE" if study_label else "FALSE", study_label,
            "TRUE" if counts[pattern] >= args.minimum_count else "FALSE",
        ])

print(
    f"{args.rap_id}: {len(records)} complete accessions, "
    f"{len(all_patterns)} haplotypes observed."
)
