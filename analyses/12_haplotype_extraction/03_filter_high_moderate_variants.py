#!/usr/bin/env python3

"""Retain SnpEff HIGH variants and deleterious MODERATE missense variants."""

import argparse
import csv
import gzip
import re


def normalize_chromosome(value):
    value = re.sub(r"^chr", "", str(value).strip(), flags=re.IGNORECASE)
    return str(int(value)) if value.isdigit() else value


def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def find_column(fieldnames, choices):
    normalized = {re.sub(r"[^a-z0-9]", "", x.lower()): x for x in fieldnames}
    for choice in choices:
        key = re.sub(r"[^a-z0-9]", "", choice.lower())
        if key in normalized:
            return normalized[key]
    raise SystemExit(
        "SIFT table is missing a required column. Available columns: "
        + ", ".join(fieldnames)
    )


parser = argparse.ArgumentParser()
parser.add_argument("--vcf", required=True)
parser.add_argument("--sift", required=True)
parser.add_argument("--range-output", required=True)
parser.add_argument("--metadata-output", required=True)
args = parser.parse_args()

sift_scores = {}
with open(args.sift, newline="", encoding="utf-8-sig") as handle:
    reader = csv.DictReader(handle, delimiter="\t")
    if not reader.fieldnames:
        raise SystemExit("The SIFT table has no header.")
    chrom_col = find_column(reader.fieldnames, ["CHROM", "chromosome", "chr"])
    pos_col = find_column(reader.fieldnames, ["POS", "position", "bp"])
    ref_col = find_column(reader.fieldnames, ["REF", "reference"])
    alt_col = find_column(reader.fieldnames, ["ALT", "alternate"])
    score_col = find_column(reader.fieldnames, ["SIFT_SCORE", "sift", "score"])
    for row in reader:
        try:
            score = float(row[score_col])
        except (TypeError, ValueError):
            continue
        key = (
            normalize_chromosome(row[chrom_col]),
            int(row[pos_col]), row[ref_col].upper(), row[alt_col].upper()
        )
        sift_scores[key] = score

selected = []
with open_text(args.vcf) as handle:
    for line in handle:
        if line.startswith("#"):
            continue
        fields = line.rstrip("\n").split("\t")
        chromosome = normalize_chromosome(fields[0])
        position = int(fields[1])
        ref = fields[3].upper()
        alt = fields[4].upper()
        info = fields[7]
        ann_value = next(
            (x[4:] for x in info.split(";") if x.startswith("ANN=")), ""
        )
        annotations = [x.split("|") for x in ann_value.split(",") if x]
        high = any(len(x) > 2 and x[2] == "HIGH" for x in annotations)
        moderate_missense = any(
            len(x) > 2 and x[2] == "MODERATE" and
            "missense_variant" in x[1].split("&")
            for x in annotations
        )
        score = sift_scores.get((chromosome, position, ref, alt))
        retain = high or (moderate_missense and score is not None and score < 0.05)
        if retain:
            rule = "SnpEff_HIGH" if high else "MODERATE_missense_SIFT_lt_0.05"
            selected.append((chromosome, position, ref, alt, score, rule, ann_value))

selected.sort(key=lambda x: (int(x[0]) if x[0].isdigit() else 999, x[1]))

with open(args.range_output, "w") as handle:
    for chromosome, position, ref, alt, _, _, _ in selected:
        handle.write(
            f"{chromosome}\t{position}\t{position}\t"
            f"{chromosome}:{position}:{ref}:{alt}\n"
        )

with open(args.metadata_output, "w", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t")
    writer.writerow(["CHROM", "POS", "REF", "ALT", "SIFT_SCORE",
                     "SELECTION_RULE", "ANN"])
    writer.writerows(selected)

print(f"Retained {len(selected)} variants after the strict SIFT rule.")

