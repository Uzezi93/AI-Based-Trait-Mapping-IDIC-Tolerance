#!/usr/bin/env python3
"""Attach allele patterns and Tukey groups to the primary haplotype estimates."""
import argparse
import csv
import re
from collections import defaultdict
from itertools import combinations
from pathlib import Path


def read(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def write(path, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def key(row):
    return row["context_ID"], row["analysis_ID"]


def accession_key(accession):
    return re.sub(r"[^A-Za-z0-9]", "", accession).upper()


def tukey_groups(labels, p_values):
    groups = []
    for size in range(len(labels), 0, -1):
        for members in combinations(labels, size):
            group = set(members)
            if any(group <= existing for existing in groups):
                continue
            if all(p_values[frozenset(pair)] >= .05 for pair in combinations(members, 2)):
                groups.append(group)
    return {label: "".join(chr(97+i) for i, group in enumerate(groups) if label in group)
            for label in labels}


parser = argparse.ArgumentParser(description=__doc__)
for name in ("fit_inputs", "results", "study_subpopulations"):
    parser.add_argument(name, type=Path)
args = parser.parse_args()
data, results = args.fit_inputs, args.results
metadata = {accession_key(x["ASSAY.ID"]): x["SUBPOPULATION"] for x in read(args.study_subpopulations)}
tests = read(results / "haplotype_PC_kinship_tests.csv")
manifest = {key(x): x for x in read(data / "all_overall_haplotype_tests.csv")}
pairwise, means = defaultdict(dict), defaultdict(list)
for row in read(results / "PC_kinship_Tukey_comparisons.csv"):
    pairwise[key(row)][frozenset(row["contrast"].split(" - "))] = float(row["p.value"])
for row in read(results / "PC_kinship_adjusted_means.csv"):
    means[key(row)].append(row)

summary, plot_rows, study = [], [], []
for test in sorted(tests, key=lambda x: (int(x["day_DAS"]), *key(x))):
    if float(test["kinship_BH_P"]) >= .05:
        continue
    context, gene = key(test)
    source = manifest[context, gene]
    accessions = read(data / "results" / context / gene / "analysis_accessions.csv")
    sequences = {row["Haplotype"]: row["Haplotype_sequence"] for row in accessions}
    direction = -1 if test["phenotyping_method"] == "CC" else 1
    rows = sorted(means[context, gene], key=lambda x: direction * float(x["emmean"]))
    groups = tukey_groups([row["Haplotype"] for row in rows], pairwise[context, gene])
    for rank, row in enumerate(rows, 1):
        label = row["Haplotype"]
        summary.append({
            **row, "Hap_label": label, "Haplotype_sequence": sequences[label],
            "Tukey_group": groups[label], "BH_P_within_context": test["kinship_BH_P"],
            "P": test["kinship_P"], "F": test["kinship_F"],
            **{col: test[col] for col in ("phenotyping_method", "day_DAS", "environment", "MSU_ID", "RAP_ID")},
            "favorable_rank": rank, "retained_haplotypes": test["retained_haplotypes"],
            "model_n": test["n"], "nominating_MTAs": source["nominating_MTAs"],
            "chromosomes": source["chromosomes"], "GWAS_methods": source["GWAS_methods"],
        })
    for row in accessions:
        plot_rows.append(dict(row, context_ID=context, analysis_ID=gene))
        study.append({
            "context_ID": context, "analysis_ID": gene, "Accession": row["Accession"],
            "Haplotype": row["Haplotype"], "Subpopulation": metadata.get(accession_key(row["Accession"]), ""),
        })
write(results / "ALL_BH_significant_haplotypes_detailed.csv", summary)
write(results / "haplotype_plot_accessions.csv", plot_rows)
write(results / "study_panel_assignments_primary.csv", study)
