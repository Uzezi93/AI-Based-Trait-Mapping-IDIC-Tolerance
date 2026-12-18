#!/usr/bin/env python3

"""Combine CV/CC candidates with revised rank-transformed FVR candidates."""

import csv
from collections import defaultdict
from pathlib import Path


ROOT = Path("/Users/uzeziokinedo/Documents/Codex/2026-08-30/mak")
OLD_COMBINED = ROOT / (
    "candidate_gene_search_250kb_staging/"
    "genes_retained_for_haplotype_analysis_within_25kb.csv"
)
NEW_FVR = Path(
    "/Users/uzeziokinedo/Documents/Paper_Submissions/Plant_genome_figures/"
    "Plant_Phenome_Revision/FVR_Rank_Normal_GWAS_Sensitivity/"
    "MultiModel_MTA_candidate_genes/"
    "genes_within_25kb_of_multimodel_MTAs_for_haplotype_analysis.csv"
)
OUTPUT = ROOT / "All_Methods_25kb_Haplotype_Workflow"
OUTPUT.mkdir(parents=True, exist_ok=True)


def read_csv(path):
    with path.open(newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


old_rows = read_csv(OLD_COMBINED)
fvr_rows = read_csv(NEW_FVR)

# IDIC_Adjusted was the original FVR phenotype. Remove those old rows and keep
# only CV and chlorophyll candidates before adding the revised transformed FVR.
non_fvr_rows = [
    row for row in old_rows
    if "IDIC" not in row.get("analysis", "")
    and "IDIC" not in row.get("trait", "")
]

contexts = []
for row in non_fvr_rows:
    trait = "CV score" if "CV" in row["trait"] else "Chlorophyll content"
    contexts.append({
        "phenotyping_method": trait,
        "analysis": row["analysis"],
        "day_DAS": "",
        "environment": "",
        "chromosome": row["chromosome"],
        "MTA_position": row["marker_position"],
        "RS": row["rs"],
        "GWAS_methods": row["methods"],
        "number_of_methods": row["method_count"],
        "mean_effect": row["mean_effect"],
        "LOD": row["max_LOD"],
        "RAP_ID": row["RAP_ID"],
        "gene_name": row["gene_name"],
        "gene_start": row["gene_start"],
        "gene_end": row["gene_end"],
        "strand": row["strand"],
        "distance_from_MTA_bp": row["distance_from_MTA_bp"],
        "annotation": row["annotation"],
        "candidate_source": "Existing CV/CC multi-model GWAS candidate set",
    })

for row in fvr_rows:
    contexts.append({
        "phenotyping_method": "FVR (rank-transformed)",
        "analysis": row["MTA_ID"],
        "day_DAS": row["day_DAS"],
        "environment": row["environment"],
        "chromosome": row["chromosome"],
        "MTA_position": row["MTA_position"],
        "RS": row["RS"],
        "GWAS_methods": row["GWAS_methods"],
        "number_of_methods": row["number_of_methods"],
        "mean_effect": row["mean_effect"],
        "LOD": row["mean_LOD"],
        "RAP_ID": row["RAP_ID"],
        "gene_name": row["gene_name"],
        "gene_start": row["gene_start"],
        "gene_end": row["gene_end"],
        "strand": row["strand"],
        "distance_from_MTA_bp": row["distance_from_MTA_bp"],
        "annotation": row["annotation"],
        "candidate_source": "Revised rank-transformed FVR multi-model GWAS",
    })

context_fields = list(contexts[0])
with (OUTPUT / "All_methods_25kb_candidate_gene_contexts.csv").open(
    "w", newline="", encoding="utf-8"
) as handle:
    writer = csv.DictWriter(handle, fieldnames=context_fields)
    writer.writeheader()
    writer.writerows(contexts)

# Confirm that repeated occurrences of a RAP ID use consistent coordinates.
by_gene = defaultdict(list)
for row in contexts:
    by_gene[row["RAP_ID"]].append(row)

unique_rows = []
for rap_id, rows in sorted(by_gene.items()):
    coordinates = {
        (r["chromosome"], r["gene_start"], r["gene_end"], r["strand"])
        for r in rows
    }
    if len(coordinates) != 1:
        raise SystemExit(f"Conflicting coordinates for {rap_id}: {coordinates}")
    first = rows[0]
    methods = sorted({r["phenotyping_method"] for r in rows})
    analyses = sorted({r["analysis"] for r in rows})
    unique_rows.append({
        "RAP_ID": rap_id,
        "gene_name": first["gene_name"],
        "chromosome": first["chromosome"],
        "gene_start": first["gene_start"],
        "gene_end": first["gene_end"],
        "strand": first["strand"],
        "annotation": first["annotation"],
        "phenotyping_methods": "; ".join(methods),
        "number_of_nominating_contexts": len({
            (r["phenotyping_method"], r["analysis"], r["MTA_position"])
            for r in rows
        }),
        "nominating_analyses": "; ".join(analyses),
    })

unique_fields = list(unique_rows[0])
with (OUTPUT / "All_methods_unique_genes_within_25kb.csv").open(
    "w", newline="", encoding="utf-8"
) as handle:
    writer = csv.DictWriter(handle, fieldnames=unique_fields)
    writer.writeheader()
    writer.writerows(unique_rows)

with (OUTPUT / "All_methods_RAP_IDs_within_25kb.txt").open(
    "w", encoding="utf-8"
) as handle:
    for row in unique_rows:
        handle.write(row["RAP_ID"] + "\n")

cv_ids = {
    r["RAP_ID"] for r in contexts if r["phenotyping_method"] == "CV score"
}
cc_ids = {
    r["RAP_ID"] for r in contexts
    if r["phenotyping_method"] == "Chlorophyll content"
}
fvr_ids = {
    r["RAP_ID"] for r in contexts
    if r["phenotyping_method"] == "FVR (rank-transformed)"
}

summary = [
    "All-method 25-kb haplotype candidate set",
    f"CV candidate-gene rows: {sum(r['phenotyping_method'] == 'CV score' for r in contexts)}",
    f"Unique CV genes: {len(cv_ids)}",
    f"Chlorophyll candidate-gene rows: {sum(r['phenotyping_method'] == 'Chlorophyll content' for r in contexts)}",
    f"Unique chlorophyll genes: {len(cc_ids)}",
    f"Revised FVR candidate-gene rows: {sum(r['phenotyping_method'] == 'FVR (rank-transformed)' for r in contexts)}",
    f"Unique revised FVR genes: {len(fvr_ids)}",
    f"Combined candidate-gene rows: {len(contexts)}",
    f"Combined unique genes: {len(unique_rows)}",
    "",
    "The old untransformed IDIC/FVR candidates were excluded and replaced by",
    "the rank-transformed FVR multi-model GWAS candidates.",
]
(OUTPUT / "gene_list_summary.txt").write_text("\n".join(summary) + "\n")

print("\n".join(summary))
