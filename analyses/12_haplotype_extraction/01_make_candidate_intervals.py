#!/usr/bin/env python3

"""Convert a candidate-gene CSV to interval files used by bcftools and PLINK."""

import argparse
import csv
import re
import sys


def choose_column(fieldnames, choices, label):
    normalized = {re.sub(r"[^a-z0-9]", "", x.lower()): x for x in fieldnames}
    for choice in choices:
        key = re.sub(r"[^a-z0-9]", "", choice.lower())
        if key in normalized:
            return normalized[key]
    sys.exit(
        f"Could not identify the {label} column. Available columns: "
        + ", ".join(fieldnames)
    )


def normalize_chromosome(value):
    value = str(value).strip()
    value = re.sub(r"^chr", "", value, flags=re.IGNORECASE)
    value = value.lstrip("0") or "0"
    if not value.isdigit() or not 1 <= int(value) <= 12:
        raise ValueError(f"Unexpected rice chromosome: {value}")
    return str(int(value))


parser = argparse.ArgumentParser()
parser.add_argument("--input", required=True)
parser.add_argument("--regions", required=True,
                    help="1-based, inclusive bcftools region file")
parser.add_argument("--bed", required=True,
                    help="0-based, half-open BED file")
args = parser.parse_args()

with open(args.input, newline="", encoding="utf-8-sig") as handle:
    reader = csv.DictReader(handle)
    if not reader.fieldnames:
        sys.exit("The candidate-gene CSV has no header.")

    chromosome_col = choose_column(
        reader.fieldnames,
        ["chromosome", "chrom", "chr", "gene_chromosome"],
        "chromosome",
    )
    start_col = choose_column(
        reader.fieldnames,
        ["start", "gene_start", "start_position", "gene_start_bp"],
        "gene start",
    )
    end_col = choose_column(
        reader.fieldnames,
        ["end", "stop", "gene_end", "end_position", "gene_end_bp"],
        "gene end",
    )
    gene_col = choose_column(
        reader.fieldnames,
        [
            "gene", "gene_id", "geneid", "rap_id", "rapid", "rap_gene_id",
            "locus", "locus_id", "candidate_gene",
        ],
        "gene ID",
    )

    intervals = set()
    for row in reader:
        if not row.get(chromosome_col) or not row.get(start_col) or not row.get(end_col):
            continue
        chromosome = normalize_chromosome(row[chromosome_col])
        start = int(float(str(row[start_col]).replace(",", "")))
        end = int(float(str(row[end_col]).replace(",", "")))
        if end < start:
            start, end = end, start
        gene = str(row[gene_col]).strip()
        if not gene:
            continue
        intervals.add((int(chromosome), start, end, gene))

intervals = sorted(intervals, key=lambda x: (x[0], x[1], x[2], x[3]))
if not intervals:
    sys.exit("No valid candidate-gene intervals were found.")

with open(args.regions, "w") as regions, open(args.bed, "w") as bed:
    for chromosome, start, end, gene in intervals:
        regions.write(f"{chromosome}\t{start}\t{end}\t{gene}\n")
        bed.write(f"{chromosome}\t{start - 1}\t{end}\t{gene}\n")

print(f"Wrote {len(intervals)} unique candidate-gene intervals.")

