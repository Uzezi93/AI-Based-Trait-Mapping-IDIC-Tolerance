#!/usr/bin/env python3
"""Identify rice genes within 250 kb of temporal change-score MTAs."""

from __future__ import annotations

import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path


WINDOW_BP = 250_000
INTERVAL_ORDER = ["15-28 DAS", "28-45 DAS", "15-45 DAS"]
ENVIRONMENT_ORDER = ["Control", "Fe-deficiency"]


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


def write_csv(path: Path, rows: list[dict], columns: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def parse_attributes(text: str) -> dict[str, str]:
    output: dict[str, str] = {}
    for item in text.split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            output[key] = value
    return output


def read_genes(gff_path: Path) -> dict[int, list[dict]]:
    genes: dict[int, list[dict]] = defaultdict(list)
    with gff_path.open(encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9 or fields[2] != "gene":
                continue
            chromosome_match = re.search(r"(\d+)$", fields[0])
            if not chromosome_match:
                continue
            attributes = parse_attributes(fields[8])
            genes[int(chromosome_match.group(1))].append(
                {
                    "RAP_ID": attributes.get("ID", ""),
                    "gene_name": attributes.get("Name", ""),
                    "annotation": attributes.get("Note", ""),
                    "gene_start": int(fields[3]),
                    "gene_end": int(fields[4]),
                    "strand": fields[6],
                }
            )
    for chromosome in genes:
        genes[chromosome].sort(key=lambda row: (row["gene_start"], row["gene_end"]))
    return genes


def distance_to_gene(position: int, start: int, end: int) -> int:
    if position < start:
        return start - position
    if position > end:
        return position - end
    return 0


def load_mtas(path: Path, score_type: str) -> list[dict]:
    output: list[dict] = []
    for row in read_csv(path):
        interval = row["Interval"]
        environment = row["Environment"]
        output.append(
            {
                "score_type": score_type,
                "gene_set": "_".join(
                    [
                        "Unweighted" if score_type == "Unweighted CV change" else "Weighted",
                        interval.replace(" DAS", "").replace("-", "to"),
                        environment.replace("-", "_"),
                    ]
                ),
                "environment": environment,
                "interval": interval,
                "start_day": int(row["Start_day"]),
                "end_day": int(row["End_day"]),
                "RS": row["RS"],
                "chromosome": int(float(row["Chromosome"])),
                "position": int(float(row["Position"])),
                "methods": row["Methods"],
                "number_of_methods": int(float(row["Number_of_methods"])),
                "mean_effect": float(row["Mean_effect"]),
                "mean_LOD": float(row["Mean_LOD"]),
            }
        )
    return output


def expected_gene_sets() -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for score_type, prefix in [
        ("Unweighted CV change", "Unweighted"),
        ("Weighted CV change", "Weighted"),
    ]:
        for interval in INTERVAL_ORDER:
            for environment in ENVIRONMENT_ORDER:
                rows.append(
                    {
                        "score_type": score_type,
                        "gene_set": "_".join(
                            [
                                prefix,
                                interval.replace(" DAS", "").replace("-", "to"),
                                environment.replace("-", "_"),
                            ]
                        ),
                        "interval": interval,
                        "environment": environment,
                    }
                )
    return rows


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--unweighted-mtas", required=True, type=Path)
    parser.add_argument("--weighted-mtas", required=True, type=Path)
    parser.add_argument("--gff", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    args = parser.parse_args()

    output_dir = args.output_dir.expanduser().resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    mtas = load_mtas(args.unweighted_mtas, "Unweighted CV change")
    mtas.extend(load_mtas(args.weighted_mtas, "Weighted CV change"))
    genes = read_genes(args.gff.expanduser().resolve())

    candidate_rows: list[dict] = []
    for mta in mtas:
        window_start = max(1, mta["position"] - WINDOW_BP)
        window_end = mta["position"] + WINDOW_BP
        for gene in genes.get(mta["chromosome"], []):
            if gene["gene_end"] < window_start:
                continue
            if gene["gene_start"] > window_end:
                break
            candidate_rows.append(
                {
                    **mta,
                    "window_start": window_start,
                    "window_end": window_end,
                    **gene,
                    "distance_from_MTA_bp": distance_to_gene(
                        mta["position"], gene["gene_start"], gene["gene_end"]
                    ),
                }
            )

    candidate_rows.sort(
        key=lambda row: (
            row["score_type"],
            INTERVAL_ORDER.index(row["interval"]),
            ENVIRONMENT_ORDER.index(row["environment"]),
            row["chromosome"],
            row["position"],
            row["gene_start"],
        )
    )

    candidate_columns = [
        "score_type", "gene_set", "environment", "interval", "start_day",
        "end_day", "RS", "chromosome", "position", "methods",
        "number_of_methods", "mean_effect", "mean_LOD", "window_start",
        "window_end", "RAP_ID", "gene_name", "gene_start", "gene_end",
        "strand", "distance_from_MTA_bp", "annotation",
    ]
    write_csv(
        output_dir / "Temporal_change_candidate_genes_250kb.csv",
        candidate_rows,
        candidate_columns,
    )

    gene_set_rows = sorted(
        {
            (
                row["score_type"], row["gene_set"], row["interval"],
                row["environment"], row["RAP_ID"],
            )
            for row in candidate_rows
            if row["RAP_ID"]
        }
    )
    gene_set_long = [
        {
            "score_type": score_type,
            "gene_set": gene_set,
            "interval": interval,
            "environment": environment,
            "RAP_gene_ID": rap_id,
        }
        for score_type, gene_set, interval, environment, rap_id in gene_set_rows
    ]
    write_csv(
        output_dir / "Temporal_change_gene_sets_long.csv",
        gene_set_long,
        ["score_type", "gene_set", "interval", "environment", "RAP_gene_ID"],
    )

    summary: list[dict] = []
    for expected in expected_gene_sets():
        set_mtas = [row for row in mtas if row["gene_set"] == expected["gene_set"]]
        set_candidates = [
            row for row in candidate_rows if row["gene_set"] == expected["gene_set"]
        ]
        summary.append(
            {
                **expected,
                "multi_model_MTAs": len(set_mtas),
                "candidate_gene_rows": len(set_candidates),
                "unique_candidate_genes": len(
                    {row["RAP_ID"] for row in set_candidates if row["RAP_ID"]}
                ),
            }
        )
    write_csv(
        output_dir / "Temporal_change_candidate_gene_summary.csv",
        summary,
        [
            "score_type", "gene_set", "interval", "environment",
            "multi_model_MTAs", "candidate_gene_rows", "unique_candidate_genes",
        ],
    )

    readme = f"""Temporal change-score candidate-gene search

MTAs: significant in at least two mrMLM models
Candidate interval: +/- {WINDOW_BP // 1000} kb around each MTA
Annotation: {args.gff.expanduser().resolve()}

Unweighted and weighted CV change-score GWAS were analyzed separately.
The same accession cohort and GWAS evidence rules used in the manuscript were retained.
"""
    (output_dir / "README_candidate_gene_search.txt").write_text(readme, encoding="utf-8")

    print(f"Multi-model MTAs: {len(mtas)}")
    print(f"Candidate-gene rows: {len(candidate_rows)}")
    print(f"Unique RAP IDs: {len({row['RAP_ID'] for row in candidate_rows if row['RAP_ID']})}")
    print(f"Output: {output_dir}")


if __name__ == "__main__":
    main()
