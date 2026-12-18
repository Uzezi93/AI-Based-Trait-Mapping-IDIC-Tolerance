#!/usr/bin/env python3
"""Crosswalk paired Day-45 phenotype accessions to the 372 GWAS accessions."""

import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path

from openpyxl import load_workbook


CHECKS = {"Anjali", "BPT5204", "IR64", "MTU1010", "Swarna", "Vandana"}


def clean_text(value):
    """Make spelling and spacing comparable without changing accession identity."""
    if value is None:
        return ""
    value = str(value).strip().upper()
    value = value.replace("–", "-").replace("—", "-").replace("_", " ")
    return re.sub(r"\s+", " ", value)


def iris_id(value):
    """Convert the published form 'IRIS 313-xxxx' to 'IRIS_313-xxxx'."""
    return str(value).strip().replace(" ", "_")


def add_to_map(mapping, key, record):
    key = clean_text(key)
    if key:
        mapping[key].append(record)


def unique_match(records):
    """Return one record only when all candidates refer to the same assay ID."""
    by_id = {record["assay_id"]: record for record in records}
    if len(by_id) == 1:
        return next(iter(by_id.values()))
    return None


def read_3k_metadata(metadata_file):
    """Read the accession table supplied with the 3,000 Rice Genomes paper."""
    workbook = load_workbook(metadata_file, read_only=True, data_only=True)
    records = []

    for sheet_name in ("Table-1A_IRRI", "Table-1B_CAAS"):
        sheet = workbook[sheet_name]
        rows = sheet.iter_rows(values_only=True)
        next(rows)  # table title
        header = list(next(rows))
        column = {str(value).strip(): i for i, value in enumerate(header) if value is not None}

        for row in rows:
            raw_id = row[column["DNA_UNIQUE_ID"]]
            if raw_id is None:
                continue

            records.append(
                {
                    "assay_id": iris_id(raw_id),
                    "dna_designation": row[column["DNA_Designation"]],
                    "source_accession": row[column["DNA_Accno_source"]],
                    "source_variety": row[column["DNA_VARNAME_source"]],
                    "genetic_stock_accession": row[column["Genetic_Stock_Accno"]],
                    "genetic_stock_designation": row[
                        column["Genetic_stock_Designation(varname)"]
                    ],
                }
            )

    return records


def build_metadata_maps(records):
    maps = {
        "exact genetic-stock designation": defaultdict(list),
        "exact DNA designation": defaultdict(list),
        "DNA designation without final propagation suffix": defaultdict(list),
    }

    for record in records:
        add_to_map(
            maps["exact genetic-stock designation"],
            record["genetic_stock_designation"],
            record,
        )
        add_to_map(maps["exact DNA designation"], record["dna_designation"], record)

        # Some phenotype records use, for example, IRGC 12485-1 while the DNA
        # metadata record is IRGC 12485-1-1. Removing only the final suffix
        # resolves these seed-propagation naming differences.
        dna_name = clean_text(record["dna_designation"])
        shortened_name = re.sub(r"-\d+$", "", dna_name)
        if shortened_name != dna_name:
            add_to_map(
                maps["DNA designation without final propagation suffix"],
                shortened_name,
                record,
            )

    return maps


def match_designation(designation, metadata_maps):
    key = clean_text(designation)
    for method, mapping in metadata_maps.items():
        if key in mapping:
            record = unique_match(mapping[key])
            if record is not None:
                return record, method
            raise ValueError(f"Ambiguous 3K metadata match for {designation!r} using {method}")
    raise ValueError(f"No 3K metadata match for {designation!r}")


def write_csv(path, rows, fieldnames):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--phenotype", required=True)
    parser.add_argument("--gwas-ids", required=True)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--output-dir", required=True)
    args = parser.parse_args()

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    metadata_records = read_3k_metadata(args.metadata)
    metadata_maps = build_metadata_maps(metadata_records)

    with open(args.gwas_ids, encoding="utf-8") as handle:
        gwas_ids = {iris_id(line) for line in handle if line.strip()}

    with open(args.phenotype, newline="", encoding="utf-8-sig") as handle:
        phenotype_rows = [
            row for row in csv.DictReader(handle) if str(row["Day"]).strip() == "45"
        ]

    crosswalk = []
    for row in phenotype_rows:
        record, method = match_designation(row["DESIGNATION"], metadata_maps)
        in_gwas = record["assay_id"] in gwas_ids
        crosswalk.append(
            {
                "phenotype_designation": row["DESIGNATION"],
                "assay_id": record["assay_id"],
                "in_GWAS_372": "Yes" if in_gwas else "No",
                "match_method": method,
                "source_accession": record["source_accession"],
                "source_variety": record["source_variety"],
                "genetic_stock_accession": record["genetic_stock_accession"],
                "genetic_stock_designation": record["genetic_stock_designation"],
                "sample_status": "non-check; checks were removed before treatment pairing",
            }
        )

    crosswalk.sort(key=lambda row: (row["in_GWAS_372"] == "Yes", row["assay_id"]))
    crosswalk_ids = {row["assay_id"] for row in crosswalk}
    non_gwas = [row for row in crosswalk if row["in_GWAS_372"] == "No"]
    missing_gwas_ids = sorted(gwas_ids - crosswalk_ids)

    # These checks make accidental use of the wrong input file visible.
    if len(phenotype_rows) != 408:
        raise ValueError(f"Expected 408 paired Day-45 accessions; found {len(phenotype_rows)}")
    if len(gwas_ids) != 372:
        raise ValueError(f"Expected 372 GWAS assay IDs; found {len(gwas_ids)}")
    if missing_gwas_ids:
        raise ValueError(
            "Some GWAS accessions were absent from the Day-45 phenotype set: "
            + ", ".join(missing_gwas_ids)
        )
    if len(non_gwas) != 36:
        raise ValueError(f"Expected 36 Day-45 non-GWAS accessions; found {len(non_gwas)}")

    fields = list(crosswalk[0])
    write_csv(output_dir / "day45_phenotype_to_GWAS_crosswalk.csv", crosswalk, fields)
    write_csv(output_dir / "day45_non_GWAS_accessions.csv", non_gwas, fields)

    summary = [
        {"measure": "Paired non-check accessions at 45 DAS", "count": len(crosswalk)},
        {"measure": "GWAS accessions", "count": len(gwas_ids)},
        {"measure": "GWAS accessions matched to the Day-45 set", "count": len(gwas_ids)},
        {"measure": "Day-45 accessions absent from the GWAS set", "count": len(non_gwas)},
        {"measure": "Check genotypes among the 408", "count": 0},
    ]
    write_csv(output_dir / "day45_GWAS_crosswalk_summary.csv", summary, ["measure", "count"])

    print(f"Day-45 paired non-check accessions: {len(crosswalk)}")
    print(f"Matched GWAS accessions: {len(gwas_ids)}")
    print(f"Day-45 accessions not in GWAS: {len(non_gwas)}")
    print("Check genotypes among the 408: 0")


if __name__ == "__main__":
    main()
