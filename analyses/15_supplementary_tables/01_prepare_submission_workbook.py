#!/usr/bin/env python3
"""Check the audited S1–S22 workbook and prepare a byte-identical submission copy."""

import argparse
import csv
import math
import re
import shutil
from collections import Counter, defaultdict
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


GWAS_TRAITS = {
    "CV score": "CV",
    "Rank-transformed FVR": "FVR",
    "FVR (rank-transformed)": "FVR",
    "Chlorophyll content": "CC",
}


def check_discovery_metadata(workbook):
    path = DATA / "06_gwas_diagnostics_and_figures" / "results" / "Updated_identified_MTAs.csv"
    with path.open(newline="") as stream:
        discoveries = {
            (row["Trait"], row["Day"], row["Env"], row["RS"]): row
            for row in csv.DictReader(stream)
        }

    for sheet, indices in (
        ("S4 Table", (0, 1, 2, 5, 3, 4, 8, 9)),
        ("S19 Table", (4, 6, 7, 10, 11, 12, 13, 14)),
    ):
        seen = set()
        for row in populated_rows(workbook[sheet], 4):
            trait, day, env, rs, models, count, effect, lod = (row[i] for i in indices)
            key = (GWAS_TRAITS[trait], str(day), env, str(rs))
            discovery = discoveries[key]
            if (
                set(re.split(r"[,;] *", models)) != set(re.split(r"[,;] *", discovery["GWAS_models"]))
                or not matches(count, discovery["Number_of_models"])
                or not matches(effect, discovery["Effect"])
                or not matches(lod, discovery["logP"])
            ):
                raise ValueError(f"{sheet} discovery metadata differ from the final GWAS for {key}.")
            seen.add(key)
        if sheet == "S4 Table" and seen != discoveries.keys():
            raise ValueError("S4 does not cover all MTA discoveries.")


def check_reaction_norms(workbook):
    folder = DATA / "08_gxe_and_reaction_norms" / "results"
    cases = [
        ("S15 Table", "MTA_GxE_PC_kinship_results.csv", False),
        ("S16 Table", "Weighted_CV_PC_kinship_reaction_norm_model_results.csv", True),
    ]
    for sheet, filename, weighted in cases:
        with (folder / filename).open(newline="") as stream:
            keys = ("Day", "RS") if weighted else ("Trait", "Day", "RS")
            fits = {tuple(row[k] for k in keys): row for row in csv.DictReader(stream)}
        rows = populated_rows(workbook[sheet], 4)
        if len(rows) != 2 * len(fits):
            raise ValueError(f"{sheet} does not have two endpoints per marker test.")
        for row in rows:
            key = (str(row[0]), str(row[1])) if weighted else (GWAS_TRAITS[row[0]], str(row[1]), str(row[2]))
            fit = fits[key]
            environment = row[4] if weighted else row[5]
            prefix = "Control" if environment == "Control" else "Fe_deficiency"
            y_offset, interaction_offset = (5, 18) if weighted else (7, 21)
            values = [fit[f"{prefix}_{field}"] for field in ("effect_SD", "SE", "lower95", "upper95", "P")]
            values += [fit[f"Interaction_{field}"] for field in ("difference_SD", "SE", "lower95", "upper95", "P")]
            observed = row[y_offset:y_offset+5] + row[interaction_offset:interaction_offset+5]
            if not all(matches(cell, value) for cell, value in zip(observed, values)):
                raise ValueError(f"{sheet} differs from the joint model for {key}, {environment}.")
            if not weighted:
                support = "Yes" if fit["Multi_model_supported"] == "TRUE" else "No"
                if row[15] != support or row[26] != fit["Evidence_class"]:
                    raise ValueError(f"{sheet} support or evidence class differs for {key}.")


def check_haplotype_bh(rows):
    """Independently verify the within-context BH-adjusted P values."""
    by_context = defaultdict(list)
    for row in rows:
        by_context[row["context_ID"]].append(row)
    for context, group in by_context.items():
        ranked = sorted(group, key=lambda row: float(row["kinship_P"]))
        adjusted = 1.0
        for rank, row in reversed(list(enumerate(ranked, 1))):
            adjusted = min(adjusted, float(row["kinship_P"]) * len(ranked) / rank)
            if not matches(adjusted, row["kinship_BH_P"]):
                raise ValueError(f"S21 P values do not match BH within {context}: {row['analysis_ID']}.")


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
            "S21 gene-context tests", populated_rows(workbook["S21 Table"], 4, 142, 11),
            kinship / "haplotype_PC_kinship_tests.csv",
            columns=[0, 4, 6, 7, 8, 13, 9, 10, 11, 12, 14],
        )
        with (kinship / "haplotype_PC_kinship_tests.csv").open(newline="") as stream:
            haplotype_tests = list(csv.DictReader(stream))
        check_haplotype_bh(haplotype_tests)
        significant = {(row["analysis_ID"], row["context_ID"]) for row in haplotype_tests
                       if float(row["kinship_BH_P"]) < .05}
        with (kinship / "PC_kinship_Tukey_comparisons.csv").open(newline="") as stream:
            comparisons = [row for row in csv.reader(stream) if tuple(row[:2]) in significant]
        actual_pairs = populated_rows(workbook["S21 Table"], 146, columns=8)
        if len(actual_pairs) != len(comparisons) or any(
            not all(matches(cell, value) for cell, value in zip(actual, expected))
            for actual, expected in zip(actual_pairs, comparisons)
        ):
            raise ValueError("S21 contrasts differ from the primary haplotype model.")
        check_discovery_metadata(workbook)
        check_reaction_norms(workbook)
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
    print("Verified S1–S22, the S9 carrier definitions and rows, and the S11/S15–S16/S20–S22 results.")
    if args.output:
        if args.output.resolve() == args.workbook.resolve():
            parser.error("--output must be different from --workbook")
        with args.workbook.open("rb") as source, args.output.open("xb") as destination:
            shutil.copyfileobj(source, destination)
        print(f"Saved {args.output}")


if __name__ == "__main__":
    main()
