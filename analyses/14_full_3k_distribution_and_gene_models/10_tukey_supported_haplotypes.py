#!/usr/bin/env python3
"""Select Tukey-supported crop haplotypes and recompute carrier enrichment."""
import argparse
import csv
import json
import math
from collections import Counter, defaultdict
from pathlib import Path


def read(path):
    with path.open(newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


def key(row):
    return row["context_ID"], row["analysis_ID"]


def fisher_greater(a, group_size, carriers, total):
    denominator = math.comb(total, group_size)
    return min(1.0, sum(
        math.comb(carriers, x) * math.comb(total - carriers, group_size - x) / denominator
        for x in range(a, min(group_size, carriers) + 1)
        if 0 <= group_size - x <= total - carriers
    ))


def adjust(rows):
    running = 1.0
    for rank, row in reversed(list(enumerate(sorted(rows, key=lambda x: x["P_value"]), 1))):
        running = min(running, row["P_value"] * len(rows) / rank)
        row["P_adjusted_within_context"] = running


def write(output, name, rows):
    with (output / name).open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


parser = argparse.ArgumentParser(description=__doc__)
for name in ("adjusted_means", "study_assignments", "full_assignments", "panel_labels", "output"):
    parser.add_argument(name, type=Path)
args = parser.parse_args()
args.output.mkdir(parents=True, exist_ok=True)

means, full, study = defaultdict(list), defaultdict(dict), defaultdict(list)
for row in read(args.adjusted_means):
    if float(row["BH_P_within_context"]) < .05:
        means[key(row)].append(row)
for row in read(args.full_assignments):
    if row["Subpopulation"]:
        cohort = full[key(row)]
        existing = cohort.setdefault(row["IID"], row)
        fields = ("Allele_pattern", "variant_order", "Subpopulation")
        if any(existing[field] != row[field] for field in fields):
            raise ValueError(f"Conflicting full-panel calls for {key(row)} {row['IID']}.")
for row in read(args.study_assignments):
    study[key(row)].append(row)
panel = read(args.panel_labels)
populations = [r["Subpopulation_code"] for r in panel]
study_label = "372-accession experimental subset"
full_label = "Full 3K Rice Genome panel"
definitions, carriers, distributions, enrichment, s8 = [], [], [], [], []
for group, groups in sorted(means.items(), key=lambda item: (int(item[1][0]["day_DAS"]), item[0])):
    groups.sort(key=lambda x: (int(x["favorable_rank"]), x["Hap_label"]))
    reference = groups[0]
    target_direction = 1 if reference["phenotyping_method"] == "CC" else -1
    cohort = list(full[group].values())
    variants, = {row["variant_order"] for row in cohort}
    assert len({row["IID"] for row in cohort}) == len(cohort)
    populations_n = Counter(row["Subpopulation"] for row in cohort)
    assert set(populations_n) <= set(populations)
    supported = {}
    context_tests = []
    for row in groups:
        label = row["Hap_label"]
        letters = set(row["Tukey_group"].strip())
        if not letters:
            raise ValueError(f"No Tukey group for {group} {label}")
        better_than = [
            other["Hap_label"] for other in groups
            if target_direction * (float(row["emmean"]) - float(other["emmean"])) > 0
            and letters.isdisjoint(other["Tukey_group"].strip())
        ]
        if not better_than:
            continue
        supported[label] = better_than
        pattern = row["Haplotype_sequence"]
        study_hits = [x for x in study[group] if x["Haplotype"] == label]
        full_hits = [x for x in cohort if x["Allele_pattern"] == pattern]
        assert len(study_hits) == int(row["n"]), (group, label, len(study_hits), row["n"])
        info = {k: row[k] for k in (
            "context_ID", "phenotyping_method", "day_DAS", "environment", "analysis_ID", "MSU_ID", "RAP_ID"
        )}
        info.update(study_haplotype=label, allele_pattern=pattern, variant_order=variants)
        definitions.append({
            **info, "study_count": len(study_hits), "adjusted_mean": row["emmean"],
            "BH_P_within_context": row["BH_P_within_context"], "full_count": len(full_hits),
            "Tukey_advantage_over": ", ".join(better_than),
        })
        for hits, population_label, id_col in (
            (study_hits, study_label, "Accession"), (full_hits, full_label, "IID")
        ):
            for hit in sorted(hits, key=lambda x: x[id_col]):
                carriers.append({
                    "Context": info["context_ID"], "Phenotyping method": info["phenotyping_method"],
                    "DAS": info["day_DAS"], "Environment": info["environment"],
                    "MSU gene ID": info["MSU_ID"], "RAP gene ID": info["RAP_ID"],
                    "Favorable haplotype": label, "Panel": population_label,
                    "Accession": hit[id_col], "Subpopulation": hit["Subpopulation"],
                })
            by_pop = Counter(hit["Subpopulation"] for hit in hits)
            for pop in populations + ([""] if "" in by_pop else []):
                distributions.append({
                    **info, "Panel": population_label, "Subpopulation": pop,
                    "N_favorable": by_pop[pop], "N_favorable_total": len(hits),
                    "Proportion_of_favorable_carriers": by_pop[pop] / len(hits) if hits else 0,
                })
        overall = len(full_hits) / len(cohort)
        full_by_pop = Counter(hit["Subpopulation"] for hit in full_hits)
        for pop in populations:
            n = populations_n[pop]
            a = full_by_pop[pop]
            if not 0 < n < len(cohort) or len(full_hits) < 3:
                continue
            context_tests.append({
                **info, "Subpopulation": pop, "N_subpopulation": n,
                "N_favorable": a, "N_favorable_total": len(full_hits),
                "N_complete_gene": len(cohort), "Observed_expected_ratio": (a / n) / overall,
                "P_value": fisher_greater(a, n, len(full_hits), len(cohort)),
            })
    adjust(context_tests)
    enrichment.extend(context_tests)
    def describe(row):
        mean, low, high = [float(row[k]) for k in ("emmean", "lower.CL", "upper.CL")]
        return (f"{row['Hap_label']} (adjusted mean = {mean:.3f}; 95% CI = {low:.3f} to {high:.3f}; "
                f"n = {row['n']}; Tukey group {row['Tukey_group'].strip()})")
    s8.append({
        "context": group[0], "gene": group[1],
        "qualified": "; ".join(describe(r) + " vs. " + ", ".join(supported[r["Hap_label"]])
                               for r in groups if r["Hap_label"] in supported),
        "others": "; ".join(describe(r) for r in groups if r["Hap_label"] not in supported),
    })

table = []
for population in panel:
    significant = [row for row in enrichment if row["Subpopulation"] == population["Subpopulation_code"]
                   and row["P_adjusted_within_context"] < .05]
    table.append({
        "Subpopulation": population["Subpopulation"], "Panel_size": int(population["Panel_size"]),
        "Gene_contexts_enriched": len({key(row) for row in significant}),
        "Minimum_adjusted_P_value": min((row["P_adjusted_within_context"] for row in significant), default=None),
    })
write(args.output, "favorable_haplotype_definitions.csv", definitions)
write(args.output, "S9_haplotype_carriers.csv", carriers)
write(args.output, "favorable_haplotype_distribution.csv", distributions)
write(args.output, "favorable_haplotype_enrichment_tests.csv", enrichment)
write(args.output, "Table_2_subpopulation_enrichment_summary.csv", table)
(args.output / "workbook_data.json").write_text(json.dumps({
    "definitions": definitions, "carriers": carriers, "s8": s8, "table2": table,
}))
print(f"{len(definitions)} favorable haplotypes, {len(means)} gene contexts, {len(enrichment)} tests")

