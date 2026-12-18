#!/usr/bin/env python3

"""Summarize favorable haplotypes across the full 3K rice panel."""

import argparse
import csv
import math
import os
import re
from collections import Counter, defaultdict

parser = argparse.ArgumentParser()
parser.add_argument("--definitions", required=True)
parser.add_argument("--haplotype-root", required=True)
parser.add_argument("--subpopulations", required=True)
parser.add_argument("--output-dir", required=True)
parser.add_argument("--minimum-favorable-count", type=int, default=3)
args = parser.parse_args()

os.makedirs(args.output_dir, exist_ok=True)


def clean_id(value):
    return re.sub(r"[^A-Za-z0-9]", "", str(value)).upper()


def read_csv(path):
    with open(path, newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


def write_csv(path, rows, fieldnames=None):
    if fieldnames is None:
        fieldnames = list(rows[0]) if rows else []
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def bh_adjust(p_values):
    adjusted = [None] * len(p_values)
    valid = [(i, p) for i, p in enumerate(p_values) if p is not None]
    valid.sort(key=lambda x: x[1])
    m = len(valid)
    running = 1.0
    for rank_from_end in range(m - 1, -1, -1):
        original_index, p_value = valid[rank_from_end]
        rank = rank_from_end + 1
        running = min(running, p_value * m / rank)
        adjusted[original_index] = min(1.0, running)
    return adjusted


def fisher_greater(a, b, c, d):
    """One-sided Fisher exact test using the fixed-margin hypergeometric law."""
    population = a + b + c + d
    favorable_total = a + c
    subpopulation_total = a + b
    denominator = math.comb(population, subpopulation_total)
    maximum = min(favorable_total, subpopulation_total)
    probability = 0.0
    for x in range(a, maximum + 1):
        other = subpopulation_total - x
        if 0 <= other <= population - favorable_total:
            probability += (
                math.comb(favorable_total, x)
                * math.comb(population - favorable_total, other)
                / denominator
            )
    if b * c == 0:
        odds_ratio = math.inf if a * d > 0 else None
    else:
        odds_ratio = (a * d) / (b * c)
    return odds_ratio, min(1.0, probability)


definitions = read_csv(args.definitions)
if not definitions:
    raise SystemExit("The favorable-haplotype definition file is empty.")

# Load subpopulation metadata with flexible column-name matching.
with open(args.subpopulations, newline="", encoding="utf-8-sig") as handle:
    reader = csv.DictReader(handle)
    normalized = {
        re.sub(r"[^a-z0-9]", "", x.lower()): x for x in (reader.fieldnames or [])
    }
    id_column = normalized.get("assayid") or normalized.get("iid")
    pop_column = normalized.get("subpopulation") or normalized.get("subpop")
    if not id_column or not pop_column:
        raise SystemExit(
            "Subpopulation file must contain ASSAY.ID and SUBPOPULATION columns."
        )
    subpopulation_map = {}
    for row in reader:
        key = clean_id(row[id_column])
        pop = row[pop_column].strip()
        if key and pop:
            subpopulation_map[key] = pop

preferred_order = [
    "aro", "trop", "ind1A", "indx", "aus", "ind1B",
    "ind3", "ind2", "admix", "subtrop", "temp", "japx",
]

assignments = []
join_diagnostics = []
for definition in definitions:
    rap_id = definition["RAP_ID"]
    safe_gene = re.sub(r"[^A-Za-z0-9._-]", "_", rap_id)
    sample_file = os.path.join(
        args.haplotype_root,
        safe_gene,
        f"{safe_gene}_sample_haplotypes.csv",
    )
    if not os.path.exists(sample_file):
        raise SystemExit(f"Missing full-panel haplotype file: {sample_file}")

    sample_rows = read_csv(sample_file)
    matched = 0
    missing = 0
    for sample in sample_rows:
        pop = subpopulation_map.get(clean_id(sample["IID"]))
        if pop:
            matched += 1
        else:
            missing += 1
        assignments.append({
            **definition,
            **sample,
            "Subpopulation": pop or "",
        })
    join_diagnostics.append({
        "context_ID": definition["context_ID"],
        "analysis_ID": definition["analysis_ID"],
        "RAP_ID": rap_id,
        "N_complete_genotypes": len(sample_rows),
        "N_with_subpopulation": matched,
        "N_missing_subpopulation": missing,
    })

assignment_fields = list(assignments[0])
write_csv(
    os.path.join(args.output_dir, "full_3K_haplotype_assignments.csv"),
    assignments,
    assignment_fields,
)
write_csv(
    os.path.join(args.output_dir, "subpopulation_join_diagnostics.csv"),
    join_diagnostics,
)

usable = [x for x in assignments if x["Subpopulation"]]
if not usable:
    sample_examples = ", ".join(x["IID"] for x in assignments[:5])
    metadata_examples = ", ".join(list(subpopulation_map)[:5])
    raise SystemExit(
        "No full-panel sample IDs matched the subpopulation metadata. "
        "This usually means that sample IDs changed during genotype export/import.\n"
        f"Haplotype IID examples: {sample_examples}\n"
        f"Metadata ID examples: {metadata_examples}"
    )

observed_populations = sorted({x["Subpopulation"] for x in usable})
subpopulations = [x for x in preferred_order if x in observed_populations]
subpopulations += [x for x in observed_populations if x not in subpopulations]

by_context = defaultdict(list)
for row in usable:
    by_context[(row["context_ID"], row["analysis_ID"])].append(row)

distribution_rows = []
all_count_rows = []
enrichment_rows = []

for definition in definitions:
    key = (definition["context_ID"], definition["analysis_ID"])
    rows = by_context[key]
    total = len(rows)
    favorable = [x for x in rows if x["Is_favorable"] == "TRUE"]
    favorable_total = len(favorable)
    eligible = favorable_total >= args.minimum_favorable_count

    hap_counts = Counter(
        (x["Subpopulation"], x["Full_panel_haplotype"], x["Is_favorable"])
        for x in rows
    )
    for (pop, haplotype, is_favorable), count in sorted(hap_counts.items()):
        all_count_rows.append({
            **definition,
            "Subpopulation": pop,
            "Full_panel_haplotype": haplotype,
            "Is_favorable": is_favorable,
            "N": count,
            "N_complete_gene": total,
        })

    favorable_by_pop = Counter(x["Subpopulation"] for x in favorable)
    for pop in subpopulations:
        count = favorable_by_pop[pop]
        distribution_rows.append({
            **definition,
            "Subpopulation": pop,
            "N_favorable": count,
            "N_favorable_total": favorable_total,
            "Proportion_of_favorable_carriers": (
                count / favorable_total if favorable_total else None
            ),
        })

    context_tests = []
    overall_frequency = favorable_total / total if total else 0
    for pop in subpopulations:
        in_pop = [x for x in rows if x["Subpopulation"] == pop]
        outside = [x for x in rows if x["Subpopulation"] != pop]
        a = sum(x["Is_favorable"] == "TRUE" for x in in_pop)
        b = len(in_pop) - a
        c = sum(x["Is_favorable"] == "TRUE" for x in outside)
        d = len(outside) - c
        p_value = None
        odds_ratio = None
        if eligible and in_pop and outside:
            odds_ratio, p_value = fisher_greater(a, b, c, d)
        observed_frequency = a / len(in_pop) if in_pop else None
        ratio = (
            observed_frequency / overall_frequency
            if observed_frequency is not None and overall_frequency > 0 else None
        )
        context_tests.append({
            **definition,
            "Subpopulation": pop,
            "N_subpopulation": len(in_pop),
            "N_favorable": a,
            "N_favorable_total": favorable_total,
            "Eligible_for_enrichment_test": eligible,
            "Observed_frequency": observed_frequency,
            "Expected_frequency": overall_frequency,
            "Observed_expected_ratio": ratio,
            "Odds_ratio": odds_ratio,
            "P_value": p_value,
        })

    within_adjusted = bh_adjust([x["P_value"] for x in context_tests])
    for row, adjusted in zip(context_tests, within_adjusted):
        row["P_adjusted_within_context"] = adjusted
    enrichment_rows.extend(context_tests)

global_adjusted = bh_adjust([x["P_value"] for x in enrichment_rows])
for row, adjusted in zip(enrichment_rows, global_adjusted):
    row["P_adjusted_global"] = adjusted
    row["Significant_within_context"] = (
        row["P_adjusted_within_context"] is not None
        and row["P_adjusted_within_context"] < 0.05
    )
    row["Significant_global"] = adjusted is not None and adjusted < 0.05

write_csv(
    os.path.join(args.output_dir, "all_haplotype_subpopulation_counts.csv"),
    all_count_rows,
)
write_csv(
    os.path.join(args.output_dir, "favorable_haplotype_distribution.csv"),
    distribution_rows,
)
write_csv(
    os.path.join(args.output_dir, "favorable_haplotype_enrichment_tests.csv"),
    enrichment_rows,
)

enrichment_fields = (
    list(enrichment_rows[0])
    if enrichment_rows
    else list(definitions[0]) + [
        "Subpopulation",
        "N_subpopulation",
        "N_favorable",
        "N_favorable_total",
        "Eligible_for_enrichment_test",
        "Observed_frequency",
        "Expected_frequency",
        "Observed_expected_ratio",
        "Odds_ratio",
        "P_value",
        "P_adjusted_within_context",
        "P_adjusted_global",
        "Significant_within_context",
        "Significant_global",
    ]
)
write_csv(
    os.path.join(args.output_dir, "significant_enrichments_within_context.csv"),
    [x for x in enrichment_rows if x["Significant_within_context"]],
    enrichment_fields,
)
write_csv(
    os.path.join(args.output_dir, "significant_enrichments_global_BH.csv"),
    [x for x in enrichment_rows if x["Significant_global"]],
    enrichment_fields,
)

# Figures are created locally with plot_full_3K_haplotype_distribution.R.

summary_lines = [
    "Full 3K favorable-haplotype distribution analysis",
    f"Gene contexts analyzed: {len(definitions)}",
    f"Subpopulations represented: {len(subpopulations)}",
    "Complete genotype counts vary by gene because missing and heterozygous calls are removed within each gene.",
    f"Within-context BH-significant enrichments: {sum(x['Significant_within_context'] for x in enrichment_rows)}",
    f"Globally BH-significant enrichments: {sum(x['Significant_global'] for x in enrichment_rows)}",
    "Haplotype labels were matched to the 372-accession analysis by exact allele pattern and variant order.",
]
with open(os.path.join(args.output_dir, "workflow_summary.txt"), "w", encoding="utf-8") as handle:
    handle.write("\n".join(summary_lines) + "\n")
print("\n".join(summary_lines))
