#!/usr/bin/env python3

"""Build exact favorable-haplotype definitions from the 372-accession analysis."""

import argparse
import csv
import os


parser = argparse.ArgumentParser()
parser.add_argument("--adjusted-means", required=True)
parser.add_argument("--gene-table-root", required=True)
parser.add_argument("--output", required=True)
parser.add_argument(
    "--exclude-gene", action="append", default=[],
    help="Analysis or MSU gene identifier to exclude. May be repeated.",
)
args = parser.parse_args()

excluded = set(args.exclude_gene)
selected = []

with open(args.adjusted_means, newline="", encoding="utf-8-sig") as handle:
    contexts = {}
    for row in csv.DictReader(handle):
        if float(row["BH_P_within_context"]) < .05 and not (
            row["analysis_ID"] in excluded or row["MSU_ID"] in excluded
        ):
            contexts.setdefault((row["context_ID"], row["analysis_ID"]), []).append(row)

for rows in contexts.values():
    direction = 1 if rows[0]["phenotyping_method"] == "CC" else -1
    for row in rows:
        letters = set(row["Tukey_group"].strip())
        if not letters:
            raise ValueError(f"Missing Tukey group for {row['analysis_ID']} {row['Hap_label']}.")
        if any(
            direction * (float(row["emmean"]) - float(other["emmean"])) > 0
            and letters.isdisjoint(other["Tukey_group"].strip())
            for other in rows
        ):
            selected.append(row)

if not selected:
    raise SystemExit("No BH-significant favorable haplotypes were found.")

output_rows = []
for row in selected:
    analysis_id = row["analysis_ID"]
    haplotype = row["Hap_label"]
    summary_file = os.path.join(
        args.gene_table_root,
        analysis_id,
        f"{analysis_id}_haplotype_summary.csv",
    )
    if not os.path.exists(summary_file):
        raise SystemExit(f"Missing haplotype summary: {summary_file}")

    with open(summary_file, newline="", encoding="utf-8-sig") as handle:
        matches = [
            x for x in csv.DictReader(handle)
            if x.get("Hap_label") == haplotype
        ]
    if len(matches) != 1:
        raise SystemExit(
            f"Expected one definition for {analysis_id} {haplotype}; "
            f"found {len(matches)}."
        )
    definition = matches[0]
    if definition["Haplotype_sequence"] != row["Haplotype_sequence"]:
        raise SystemExit(
            f"Allele-pattern mismatch for {analysis_id} {haplotype}."
        )

    output_rows.append({
        "context_ID": row["context_ID"],
        "phenotyping_method": row["phenotyping_method"],
        "day_DAS": row["day_DAS"],
        "environment": row["environment"],
        "analysis_ID": analysis_id,
        "MSU_ID": row["MSU_ID"],
        "RAP_ID": row["RAP_ID"],
        "study_haplotype": haplotype,
        "allele_pattern": row["Haplotype_sequence"],
        "variant_order": definition["Variant_order"],
        "study_count": row["n"],
        "adjusted_mean": row["emmean"],
        "BH_P_within_context": row["BH_P_within_context"],
    })

fieldnames = list(output_rows[0])
os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
with open(args.output, "w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(handle, fieldnames=fieldnames)
    writer.writeheader()
    writer.writerows(output_rows)

print(f"Wrote {len(output_rows)} favorable-haplotype definitions to {args.output}")

