#!/usr/bin/env python3
"""Rebuild LD-based candidate-gene intervals for the rice GWAS analyses.

The broad candidate search uses +/-250 kb around every retained lead MTA.
Only genes within 25 kb of an MTA are retained in the haplotype-analysis set.
Existing haplotype results and input files are not modified.
"""

from __future__ import annotations

import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path


DEFAULT_ROOT = Path(
    "/Users/uzeziokinedo/Documents/Paper_Submissions/Plant_genome_figures/"
    "Plant_Phenome_Revision/haplotype_analysis_pop_structure"
)
DEFAULT_GFF = Path(
    "/Users/uzeziokinedo/OneDrive - University of Massachusetts Boston/"
    "IRRI_South_Asia/Day_45_Data/IRGSP-1.0_representative 2/locus.gff"
)

BROAD_WINDOW_BP = 250_000
HAPLOTYPE_WINDOW_BP = 25_000


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


def as_int(value: str | int | float) -> int:
    return int(float(value))


def as_float(value: str | int | float | None) -> float | None:
    if value in (None, "", "NA", "NaN"):
        return None
    return float(value)


def add_mta(
    output: list[dict],
    analysis: str,
    trait: str,
    chromosome: int,
    marker_position: int,
    rs: str = "",
    methods: str = "",
    method_count: int | str = "",
    mean_effect: float | str | None = None,
    max_lod: float | str | None = None,
    source_file: str = "",
) -> None:
    output.append(
        {
            "analysis": analysis,
            "trait": trait,
            "chromosome": int(chromosome),
            "rs": str(rs),
            "marker_position": int(marker_position),
            "methods": methods,
            "method_count": method_count,
            "mean_effect": mean_effect,
            "max_LOD": max_lod,
            "source_file": source_file,
        }
    )


def collect_selected_mtas(root: Path) -> list[dict]:
    """Read the retained lead MTAs from the existing analysis outputs."""
    mtas: list[dict] = []

    # Analyses generated with the common multi-model script.
    for path in sorted(root.glob("*/mta_summary.csv")):
        analysis = path.parent.name
        for row in read_csv(path):
            add_mta(
                mtas,
                analysis=analysis,
                trait=row["trait"],
                chromosome=as_int(row["chromosome"]),
                marker_position=as_int(row["marker_position"]),
                rs=row.get("rs", ""),
                methods=row.get("methods", ""),
                method_count=row.get("method_count", ""),
                mean_effect=as_float(row.get("mean_effect")),
                max_lod=as_float(row.get("max_LOD")),
                source_file=str(path),
            )

    # Day 15 control IDIC: selected chromosome 5, 6, and 11 MTAs.
    analysis = "Day_15_Control_IDIC_Chr5_6_11_PC_adjusted"
    path = root / analysis / "Day_15_Control_IDIC_chr5_6_11_selected_MTAs.csv"
    for row in read_csv(path):
        add_mta(
            mtas,
            analysis,
            "IDIC_Adjusted",
            as_int(row["Chromosome"]),
            as_int(row["Marker position (bp)"]),
            row["RS#"],
            row["methods"],
            row["number_of_methods"],
            as_float(row["mean_effect"]),
            as_float(row["maximum_LOD"]),
            str(path),
        )

    # Day 15 treatment CV: most-supported chromosome 1 hit.
    analysis = "Day_15_Treatment_CV_PC_adjusted"
    path = Path(
        "/Users/uzeziokinedo/OneDrive - University of Massachusetts Boston/"
        "IRRI_South_Asia/Day_15_Data/Day_15_Data/Treatment/"
        "Day_15_Treatment_CV_Adjusted/GWAS_results/Identified_MTAs.csv"
    )
    chr1 = [row for row in read_csv(path) if as_int(row["Chromosome"]) == 1]
    chr1.sort(
        key=lambda row: (
            len({x.strip() for x in row["Method"].split(",")}),
            float(row["LOD.score"]),
        ),
        reverse=True,
    )
    row = chr1[0]
    add_mta(
        mtas,
        analysis,
        row["Trait.name"],
        1,
        as_int(row["Marker.position..bp."]),
        row["RS."],
        row["Method"],
        len({x.strip() for x in row["Method"].split(",")}),
        as_float(row["QTN.effect"]),
        as_float(row["LOD.score"]),
        str(path),
    )

    # Files that already contain the retained multi-model MTAs.
    special_tables = [
        (
            "Day_15_Treatment_IDIC_MultiModel_MTAs_PC_adjusted",
            "Day_15_Treatment_IDIC_multimodel_MTAs.csv",
        ),
        (
            "Day_28_Control_IDIC_MultiModel_PC_adjusted",
            "Day_28_Control_IDIC_multimodel_MTAs.csv",
        ),
        (
            "Day_28_Treatment_Chlorophyll_MultiModel_PC_adjusted",
            "Day_28_Treatment_Chlorophyll_multimodel_MTAs.csv",
        ),
    ]
    for analysis, filename in special_tables:
        path = root / analysis / filename
        for row in read_csv(path):
            add_mta(
                mtas,
                analysis,
                row["trait"],
                as_int(row["chromosome"]),
                as_int(row["MTA_position"]),
                row["MTA_RS"],
                row["methods"],
                row["number_of_methods"],
                as_float(row["mean_effect"]),
                as_float(row["reported_LOD"]),
                str(path),
            )

    # Day 28 control CV: chromosome 8 and chromosome 2 most-supported MTAs.
    analysis = "Day_28_Control_CV_Chr8_PC_adjusted"
    for chromosome in (8, 2):
        path = root / analysis / f"Day_28_Control_CV_chr{chromosome}_MTA_model_evidence.csv"
        row = read_csv(path)[0]
        add_mta(
            mtas,
            analysis,
            "CV_Scores_Adjusted",
            chromosome,
            as_int(row["Marker position (bp)"]),
            row["RS#"],
            row["methods"],
            row["number_of_methods"],
            as_float(row["mean_effect"]),
            as_float(row["maximum_LOD"]),
            str(path),
        )

    # Guard against accidentally collecting the same MTA twice.
    unique: dict[tuple, dict] = {}
    for row in mtas:
        key = (
            row["analysis"],
            row["trait"],
            row["chromosome"],
            row["marker_position"],
        )
        unique[key] = row
    return sorted(
        unique.values(),
        key=lambda row: (row["analysis"], row["chromosome"], row["marker_position"]),
    )


def parse_attributes(text: str) -> dict[str, str]:
    values: dict[str, str] = {}
    for item in text.split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            values[key] = value
    return values


def read_genes(gff_path: Path) -> dict[int, list[dict]]:
    genes: dict[int, list[dict]] = defaultdict(list)
    with gff_path.open(encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) != 9 or parts[2] != "gene":
                continue
            match = re.search(r"(\d+)$", parts[0])
            if not match:
                continue
            chromosome = int(match.group(1))
            attrs = parse_attributes(parts[8])
            genes[chromosome].append(
                {
                    "seqid": parts[0],
                    "source": parts[1],
                    "type": parts[2],
                    "gene_start": int(parts[3]),
                    "gene_end": int(parts[4]),
                    "score": parts[5],
                    "strand": parts[6],
                    "phase": parts[7],
                    "attributes": parts[8],
                    "RAP_ID": attrs.get("ID", ""),
                    "gene_name": attrs.get("Name", ""),
                    "annotation": attrs.get("Note", ""),
                    "gff_line": line.rstrip("\n"),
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


def write_csv(path: Path, rows: list[dict], columns: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def existing_25kb_ids(analysis_dir: Path) -> set[str]:
    ids: set[str] = set()
    for path in analysis_dir.glob("*candidate_genes_25kb.csv"):
        for row in read_csv(path):
            rap_id = row.get("RAP_ID", "").strip()
            if rap_id:
                ids.add(rap_id)
    return ids


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--analysis-root", type=Path, default=DEFAULT_ROOT)
    parser.add_argument("--gff", type=Path, default=DEFAULT_GFF)
    parser.add_argument(
        "--output-root",
        type=Path,
        help="Default: <analysis-root>/LD_250kb_candidate_gene_search",
    )
    args = parser.parse_args()

    root = args.analysis_root.expanduser().resolve()
    output_root = (
        args.output_root.expanduser().resolve()
        if args.output_root
        else root / "LD_250kb_candidate_gene_search"
    )
    output_root.mkdir(parents=True, exist_ok=True)

    mtas = collect_selected_mtas(root)
    genes = read_genes(args.gff.expanduser().resolve())

    candidate_rows: list[dict] = []
    for mta in mtas:
        broad_start = max(1, mta["marker_position"] - BROAD_WINDOW_BP)
        broad_end = mta["marker_position"] + BROAD_WINDOW_BP
        hap_start = max(1, mta["marker_position"] - HAPLOTYPE_WINDOW_BP)
        hap_end = mta["marker_position"] + HAPLOTYPE_WINDOW_BP
        mta.update(
            {
                "candidate_window_start_250kb": broad_start,
                "candidate_window_end_250kb": broad_end,
                "haplotype_window_start_25kb": hap_start,
                "haplotype_window_end_25kb": hap_end,
            }
        )
        for gene in genes.get(mta["chromosome"], []):
            if gene["gene_end"] < broad_start:
                continue
            if gene["gene_start"] > broad_end:
                break
            distance = distance_to_gene(
                mta["marker_position"], gene["gene_start"], gene["gene_end"]
            )
            candidate_rows.append(
                {
                    **mta,
                    "RAP_ID": gene["RAP_ID"],
                    "gene_name": gene["gene_name"],
                    "gene_start": gene["gene_start"],
                    "gene_end": gene["gene_end"],
                    "strand": gene["strand"],
                    "distance_from_MTA_bp": distance,
                    "within_25kb_haplotype_set": distance <= HAPLOTYPE_WINDOW_BP,
                    "annotation": gene["annotation"],
                    "gff_line": gene["gff_line"],
                }
            )

    candidate_rows.sort(
        key=lambda row: (
            row["analysis"],
            row["chromosome"],
            row["marker_position"],
            row["gene_start"],
        )
    )
    haplotype_rows = [row for row in candidate_rows if row["within_25kb_haplotype_set"]]

    mta_columns = [
        "analysis", "trait", "chromosome", "rs", "marker_position", "methods",
        "method_count", "mean_effect", "max_LOD",
        "candidate_window_start_250kb", "candidate_window_end_250kb",
        "haplotype_window_start_25kb", "haplotype_window_end_25kb", "source_file",
    ]
    candidate_columns = mta_columns + [
        "RAP_ID", "gene_name", "gene_start", "gene_end", "strand",
        "distance_from_MTA_bp", "within_25kb_haplotype_set", "annotation",
    ]

    write_csv(output_root / "all_selected_MTAs.csv", mtas, mta_columns)
    write_csv(
        output_root / "all_candidate_genes_within_250kb.csv",
        candidate_rows,
        candidate_columns,
    )
    write_csv(
        output_root / "genes_retained_for_haplotype_analysis_within_25kb.csv",
        haplotype_rows,
        candidate_columns,
    )

    broad_ids = sorted({row["RAP_ID"] for row in candidate_rows if row["RAP_ID"]})
    hap_ids = sorted({row["RAP_ID"] for row in haplotype_rows if row["RAP_ID"]})
    (output_root / "all_candidate_gene_RAP_IDs_250kb.txt").write_text(
        "\n".join(broad_ids) + "\n", encoding="utf-8"
    )
    (output_root / "haplotype_gene_RAP_IDs_25kb.txt").write_text(
        "\n".join(hap_ids) + "\n", encoding="utf-8"
    )

    summary: list[dict] = []
    validation: list[dict] = []
    by_analysis = sorted({row["analysis"] for row in mtas})
    for analysis in by_analysis:
        analysis_mtas = [row for row in mtas if row["analysis"] == analysis]
        broad = [row for row in candidate_rows if row["analysis"] == analysis]
        hap = [row for row in haplotype_rows if row["analysis"] == analysis]
        folder = output_root / analysis
        write_csv(folder / "selected_MTAs.csv", analysis_mtas, mta_columns)
        write_csv(folder / "candidate_genes_250kb.csv", broad, candidate_columns)
        write_csv(folder / "haplotype_genes_25kb.csv", hap, candidate_columns)
        unique_gff = {row["gff_line"] for row in broad}
        (folder / "candidate_genes_250kb.gff").write_text(
            "\n".join(sorted(unique_gff)) + ("\n" if unique_gff else ""),
            encoding="utf-8",
        )
        hap_rap_ids = sorted({row["RAP_ID"] for row in hap if row["RAP_ID"]})
        (folder / "haplotype_gene_RAP_IDs_25kb.txt").write_text(
            "\n".join(hap_rap_ids) + ("\n" if hap_rap_ids else ""),
            encoding="utf-8",
        )

        old_ids = existing_25kb_ids(root / analysis)
        new_ids = set(hap_rap_ids)
        validation.append(
            {
                "analysis": analysis,
                "existing_25kb_unique_RAP_IDs": len(old_ids),
                "rebuilt_25kb_unique_RAP_IDs": len(new_ids),
                "missing_from_rebuilt": ";".join(sorted(old_ids - new_ids)),
                "new_in_rebuilt": ";".join(sorted(new_ids - old_ids)),
                "exact_match": old_ids == new_ids,
            }
        )
        summary.append(
            {
                "analysis": analysis,
                "selected_MTAs": len(analysis_mtas),
                "candidate_gene_rows_250kb": len(broad),
                "unique_candidate_genes_250kb": len({row["RAP_ID"] for row in broad}),
                "haplotype_gene_rows_25kb": len(hap),
                "unique_haplotype_genes_25kb": len(new_ids),
            }
        )

    write_csv(
        output_root / "candidate_gene_search_summary.csv",
        summary,
        [
            "analysis", "selected_MTAs", "candidate_gene_rows_250kb",
            "unique_candidate_genes_250kb", "haplotype_gene_rows_25kb",
            "unique_haplotype_genes_25kb",
        ],
    )
    write_csv(
        output_root / "validation_against_existing_25kb_gene_sets.csv",
        validation,
        [
            "analysis", "existing_25kb_unique_RAP_IDs",
            "rebuilt_25kb_unique_RAP_IDs", "missing_from_rebuilt",
            "new_in_rebuilt", "exact_match",
        ],
    )

    readme = f"""LD-based candidate-gene search

Broad candidate interval: +/- {BROAD_WINDOW_BP // 1000} kb around each retained lead MTA
Haplotype-analysis interval: genes overlapping +/- {HAPLOTYPE_WINDOW_BP // 1000} kb
Annotation: {args.gff.expanduser().resolve()}

The 250-kb files provide the LD-based candidate-gene search space. Only RAP IDs
listed in haplotype_gene_RAP_IDs_25kb.txt are retained for haplotype analysis.
Existing haplotype inputs and results were not changed.
"""
    (output_root / "README.txt").write_text(readme, encoding="utf-8")

    print(f"Selected MTAs: {len(mtas)}")
    print(f"Analyses: {len(by_analysis)}")
    print(f"Candidate-gene rows within 250 kb: {len(candidate_rows)}")
    print(f"Unique RAP IDs within 250 kb: {len(broad_ids)}")
    print(f"Haplotype-gene rows within 25 kb: {len(haplotype_rows)}")
    print(f"Unique RAP IDs retained for haplotype analysis: {len(hap_ids)}")
    print(f"Output: {output_root}")


if __name__ == "__main__":
    main()
