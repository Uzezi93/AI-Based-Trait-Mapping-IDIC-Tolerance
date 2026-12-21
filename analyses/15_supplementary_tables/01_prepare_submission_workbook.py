#!/usr/bin/env python3
"""Check the audited S1–S22 workbook and prepare a byte-identical submission copy."""

import argparse
import csv
import math
import re
import shutil
from collections import Counter
from pathlib import Path

from openpyxl import load_workbook


ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "analyses"
SUPPLEMENT = ROOT / "supplementary_tables"
WORKBOOK = SUPPLEMENT / "Temporal_Mapping_IDIC_Supplementary_Table.xlsx"
S9_VARIANT_HEADER = "Ordered variants (variant ID_counted allele)"


def populated_rows(sheet, start_row, end_row=None, columns=None):
    rows = sheet.iter_rows(
        min_row=start_row, max_row=end_row, max_col=columns, values_only=True
    )
    return [row for row in rows if row and row[0] is not None]


def matches(value, text):
    if value is None:
        return text == ""
    if isinstance(value, (float, int)):
        return math.isclose(value, float(text), rel_tol=1e-10, abs_tol=1e-12)
    return str(value) == text


def check_csv(label, rows, csv_path, columns=None):
    with csv_path.open(encoding="utf-8-sig", newline="") as stream:
        records = csv.reader(stream)
        next(records)
        reference = list(records)

    if len(rows) != len(reference):
        raise ValueError(f"{label} has {len(rows)} rows. Expected {len(reference)}.")
    for number, (row, record) in enumerate(zip(rows, reference), start=1):
        expected = record if columns is None else [record[index] for index in columns]
        if len(row) != len(expected) or not all(
            matches(value, text) for value, text in zip(row, expected)
        ):
            raise ValueError(f"{label}, data row {number}, differs from {csv_path.name}.")


def check_carriers(workbook):
    s9 = workbook["S9 Table"]
    if s9["J4"].value != S9_VARIANT_HEADER:
        raise ValueError(f"S9 J4 must read '{S9_VARIANT_HEADER}'.")
    carrier_header, = [i for i, row in enumerate(s9.values, 1)
                       if len(row) >= 8 and row[0] == "Context" and row[7] == "Panel"]
    definitions = populated_rows(s9, 5, carrier_header - 3, 15)
    carriers = populated_rows(s9, carrier_header + 1, columns=10)
    supported = {
        (row[0], row[4], haplotype)
        for row in populated_rows(workbook["S8 Table"], 4, columns=7)
        for haplotype in re.findall(r"(H\d+) \(adjusted mean", row[6] or "")
    }
    if supported != {(row[0], row[4], row[6]) for row in definitions}:
        raise ValueError("S9 carrier definitions must match the Tukey-supported haplotypes in S8.")
    if len(definitions) != len(supported):
        raise ValueError("S9 contains duplicate carrier definitions.")

    counts = Counter((row[0], row[4], row[6], row[7]) for row in carriers)
    for row in definitions:
        context = (row[0], row[4], row[6])
        for panel, expected in zip(
            ("372-accession experimental subset", "Full 3K Rice Genome panel"), row[13:15]
        ):
            if counts[(*context, panel)] != expected:
                raise ValueError(f"S9 carrier count differs for {context} in {panel}.")

    check_csv("S9 carrier list", carriers, SUPPLEMENT / "S9_haplotype_carriers.csv")


def check_workbook(source):
    workbook = load_workbook(source, read_only=True, data_only=True)
    try:
        if workbook.sheetnames != [f"S{number} Table" for number in range(1, 23)]:
            raise ValueError("The submission workbook must contain S1–S22 in order.")

        check_carriers(workbook)
        heritability = DATA / "07_snp_heritability" / "results"
        check_csv(
            "S11", populated_rows(workbook["S11 Table"], 4, columns=11),
            heritability / "Supplementary_Table_Profile_Heritability_and_LRT.csv",
        )
        check_csv(
            "S20", populated_rows(workbook["S20 Table"], 4, columns=10),
            heritability / "broad_sense_heritability.csv",
        )
        kinship = DATA / "13_pc_adjusted_haplotypes" / "results"
        check_csv(
            "S21 gene-context tests", populated_rows(workbook["S21 Table"], 4, 142, 13),
            kinship / "PC_and_kinship_haplotype_tests.csv",
            columns=[0, 4, 6, 7, 8, 9, 10, 15, 11, 12, 13, 14, 16],
        )
        check_csv(
            "S21 pairwise comparisons", populated_rows(workbook["S21 Table"], 147, columns=7),
            kinship / "Figure_8_kinship_pairwise_comparisons.csv",
            columns=[0, 2, 3, 4, 5, 6, 7],
        )
        check_csv(
            "S22", populated_rows(workbook["S22 Table"], 4, columns=6),
            DATA / "04_genotype_qc_and_pca" / "results" / "GWAS_5302_marker_inventory.csv",
        )

        for sheet in workbook:
            for row in sheet.iter_rows():
                for cell in row:
                    if cell.data_type == "e":
                        raise ValueError(f"Excel error at {sheet.title}!{cell.coordinate}.")
    finally:
        workbook.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workbook", type=Path, default=WORKBOOK)
    parser.add_argument("--output", type=Path, help="Write a verified submission copy.")
    args = parser.parse_args()

    check_workbook(args.workbook)
    print("Verified S1–S22, the S9 carrier definitions and rows, and the S11/S20–S22 results.")
    if args.output:
        if args.output.resolve() == args.workbook.resolve():
            parser.error("--output must be different from --workbook")
        with args.workbook.open("rb") as source, args.output.open("xb") as destination:
            shutil.copyfileobj(source, destination)
        print(f"Saved {args.output}")


if __name__ == "__main__":
    main()
