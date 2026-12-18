#!/usr/bin/env python3
"""Remove genes annotated exclusively as hypothetical from reported haplotype outputs.

Existing BH-adjusted haplotype P values are retained. This is conservative because
those values were calculated across the original, larger test family.
"""
from pathlib import Path
from urllib.parse import unquote
import csv, shutil

ROOT = Path(__file__).resolve().parent
CONTEXTS = ROOT.parent / "All_Methods_25kb_MSU_named_haplotype_tables" / "candidate_gene_contexts_with_MSU_IDs.csv"


def read_csv(path):
    with path.open(newline="", encoding="utf-8-sig") as f:
        r = csv.DictReader(f)
        return r.fieldnames or [], list(r)


def write_csv(path, fields, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore", lineterminator="\n")
        w.writeheader(); w.writerows(rows)


def hypothetical_only(annotation):
    text = unquote((annotation or "").strip())
    parts = [p.strip() for p in text.split(";") if p.strip()]
    return bool(parts) and all("hypothetical" in p.lower() for p in parts)


def excluded_row(row, ids):
    keys = ("analysis_ID", "Analysis_ID", "RAP_ID", "MSU_ID", "LOC_ID", "Gene_label")
    return any((row.get(k) or "").strip() in ids for k in keys)

fields, contexts = read_csv(CONTEXTS)
by_gene = {}
for row in contexts:
    key = ((row.get("analysis_ID") or "").strip(), (row.get("RAP_ID") or "").strip(), (row.get("MSU_ID") or "").strip())
    by_gene.setdefault(key, []).append(row)

excluded_groups = {key: rows for key, rows in by_gene.items() if all(hypothetical_only(r.get("annotation")) for r in rows)}
excluded_ids = {x for key in excluded_groups for x in key if x}

excluded_rows = []
for key, rows in sorted(excluded_groups.items()):
    exemplar = rows[0]
    excluded_rows.append({
        "analysis_ID": key[0], "RAP_ID": key[1], "MSU_ID": key[2],
        "annotation": unquote(exemplar.get("annotation", "")),
        "candidate_context_records": len(rows),
        "reason": "Annotation consists exclusively of hypothetical protein/gene descriptions"
    })
write_csv(ROOT / "hypothetical_gene_exclusions.csv",
          ["analysis_ID","RAP_ID","MSU_ID","annotation","candidate_context_records","reason"], excluded_rows)

retained_contexts = [r for r in contexts if not excluded_row(r, excluded_ids)]
write_csv(ROOT / "candidate_gene_contexts_annotated_only.csv", fields, retained_contexts)

core_files = [
    "all_overall_haplotype_tests.csv", "all_adjusted_haplotype_means.csv",
    "all_Tukey_pairwise_comparisons.csv", "analysis_audit.csv",
    "nominally_significant_haplotype_tests.csv", "BH_significant_within_context_tests.csv",
    "BH_significant_global_tests.csv", "ALL_BH_significant_haplotypes_summary.csv",
    "ALL_BH_significant_haplotypes_detailed.csv"
]
for name in core_files:
    p = ROOT / name
    if p.exists():
        fs, rows = read_csv(p)
        write_csv(p, fs, [r for r in rows if not excluded_row(r, excluded_ids)])

# Rebuild context summary without changing the pre-existing BH values.
_, audit = read_csv(ROOT / "analysis_audit.csv")
_, overall = read_csv(ROOT / "all_overall_haplotype_tests.csv")
context_ids = sorted({r.get("context_ID", "") for r in audit if r.get("context_ID")})
summary_fields = ["context_ID","phenotyping_method","day_DAS","environment","Completed",
                  "No analysis-ready haplotype table","Fewer than two retained haplotypes",
                  "nominal_P_below_0.05","BH_within_context_below_0.05"]
summary_rows = []
for cid in context_ids:
    a = [r for r in audit if r.get("context_ID") == cid]
    o = [r for r in overall if r.get("context_ID") == cid]
    first = (o or a)[0]
    summary_rows.append({
        "context_ID": cid,
        "phenotyping_method": first.get("phenotyping_method", ""),
        "day_DAS": first.get("day_DAS", ""),
        "environment": first.get("environment", ""),
        "Completed": sum(r.get("status") == "Completed" for r in a),
        "No analysis-ready haplotype table": sum(r.get("status") == "No analysis-ready haplotype table" for r in a),
        "Fewer than two retained haplotypes": sum(r.get("status") == "Fewer than two retained haplotypes" for r in a),
        "nominal_P_below_0.05": sum(float(r.get("P") or 1) < 0.05 for r in o),
        "BH_within_context_below_0.05": sum(float(r.get("BH_P_within_context") or 1) < 0.05 for r in o),
    })
write_csv(ROOT / "context_summary.csv", summary_fields, summary_rows)

# Remove excluded per-gene result folders from the active results tree.
results = ROOT / "results"
for path in list(results.glob("*/*")):
    if path.is_dir() and path.name in excluded_ids:
        shutil.rmtree(path)

# Filter all downstream study-panel and full-3K tables. Existing adjusted P values
# are retained here; plotting scripts use these filtered tables.
dist_root = ROOT / "haplotype_distribution_analysis"
for p in list(dist_root.glob("*.csv")) + list((dist_root / "full_3K_haplotype_distribution").glob("*.csv")):
    fs, rows = read_csv(p)
    if any(k in fs for k in ("analysis_ID","Analysis_ID","RAP_ID","MSU_ID","Gene_label")):
        write_csv(p, fs, [r for r in rows if not excluded_row(r, excluded_ids)])

print(f"Excluded unique genes: {len(excluded_groups)}")
print(f"Excluded candidate-context rows: {len(contexts) - len(retained_contexts)}")
print(f"Retained unique genes: {len(by_gene) - len(excluded_groups)}")
print(f"Retained candidate-context rows: {len(retained_contexts)}")
