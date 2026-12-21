#!/usr/bin/env python3
"""Replace only the five supplement tables derived from the PC and kinship fits."""
import argparse
import csv
import json
from copy import deepcopy
from pathlib import Path
from zipfile import ZipFile

from lxml import etree
from openpyxl import load_workbook
from openpyxl.utils import get_column_letter

NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"


def read_csv(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def set_value(cell, value):
    for child in list(cell):
        cell.remove(child)
    if value in (None, ""):
        cell.attrib.pop("t", None)
    elif isinstance(value, (int, float)):
        cell.set("t", "n")
        etree.SubElement(cell, NS + "v").text = str(value)
    else:
        cell.set("t", "inlineStr")
        etree.SubElement(etree.SubElement(cell, NS + "is"), NS + "t").text = str(value)


def find_row(tree, number):
    return tree.find(f".//{NS}row[@r='{number}']")


def update_cell(tree, address, value):
    set_value(tree.find(f".//{NS}c[@r='{address}']"), value)


def clone_row(template, number, values=None, height=None):
    row = deepcopy(template)
    row.set("r", str(number))
    if height:
        row.set("ht", str(height))
        row.set("customHeight", "1")
    for index, cell in enumerate(row, 1):
        cell.set("r", f"{get_column_letter(index)}{number}")
        if values is not None:
            set_value(cell, values[index - 1] if index <= len(values) else None)
    return row


def replace_rows(tree, start, rows):
    sheet_data = tree.find(NS + "sheetData")
    for row in list(sheet_data):
        if int(row.get("r")) >= start:
            sheet_data.remove(row)
    sheet_data.extend(rows)
    last_row = max(int(row.get("r")) for row in sheet_data)
    dimension = tree.find(NS + "dimension")
    if dimension is not None:
        col = dimension.get("ref").split(":")[-1].rstrip("0123456789")
        dimension.set("ref", f"A1:{col}{last_row}")


def workbook_row(base, number):
    return next(base.iter_rows(min_row=number, max_row=number, values_only=True))


def update_haplotype_summary(tree, data, means, tests):
    first = find_row(tree, 4)
    update_cell(tree, "A1", "S8 Table. Haplotype associations adjusted for population structure and genomic kinship")
    update_cell(tree, "A2", "Values are estimated marginal means with 95% confidence intervals, sample sizes and Tukey groups from the PC and kinship model. Favorable haplotypes had lower CV or FVR, or higher chlorophyll content, than at least one comparator at Tukey-adjusted P < 0.05.")
    find_row(tree, 2).set("ht", "55")
    update_cell(tree, "O3", "Null genomic variance fraction")
    update_cell(tree, "P3", "Haplotype numerator df")
    rows = []
    label = {"CV":"CV score", "FVR":"Rank-transformed FVR", "CC":"Chlorophyll content"}
    for i, entry in enumerate(data["s8"], 4):
        key = entry["context"], entry["gene"]
        t = tests[key]
        m = means[key]
        values = [key[0], label[t["phenotyping_method"]], int(t["day_DAS"]), t["environment"],
                  t["MSU_ID"], t["RAP_ID"], entry["qualified"], entry["others"],
                  "higher" if t["phenotyping_method"] == "CC" else "lower",
                  int(t["n"]), int(t["retained_haplotypes"]), float(t["kinship_F"]),
                  float(t["kinship_P"]), float(t["kinship_BH_P"]),
                  float(t["null_genomic_variance_fraction"]), int(t["numerator_df"]),
                  m["nominating_MTAs"], m["chromosomes"], m["GWAS_methods"]]
        rows.append(clone_row(first, i, values, 40 + 16 * max(len(values[6]), len(values[7])) // 95))
    replace_rows(tree, 4, rows)


def update_carriers(tree, data, base):
    update_cell(tree, "A2", "Haplotypes qualified under the PC and kinship model at Tukey-adjusted P < 0.05 in the desired direction against at least one comparator in the same gene context. Dosage 0 and 2 represent homozygous noncounted and counted alleles, respectively.")
    update_cell(tree, "L4", "PC and kinship-adjusted mean")
    old_head, = [i for i, row in enumerate(base.values, 1)
                 if len(row) > 7 and row[0] == "Context" and row[7] == "Panel"]
    definition, band, header, carrier = (find_row(tree, i) for i in (5, old_head-1, old_head, old_head+1))
    rows = []
    for i, rec in enumerate(data["definitions"], 5):
        variants = "|".join(f"{name.rsplit('_',1)[0]}:{name.rsplit('_',1)[1]}({dose})"
                            for name, dose in zip(rec["variant_order"].split("|"), rec["allele_pattern"].split("|")))
        values = [rec["context_ID"], rec["phenotyping_method"], int(rec["day_DAS"]), rec["environment"],
                  rec["MSU_ID"], rec["RAP_ID"], rec["study_haplotype"],
                  "higher" if rec["phenotyping_method"] == "CC" else "lower",
                  rec["allele_pattern"], rec["variant_order"], variants, float(rec["adjusted_mean"]),
                  float(rec["BH_P_within_context"]), rec["study_count"], rec["full_count"]]
        rows.append(clone_row(definition,i,values,48 if len(variants)>125 else 31))
    new_head = len(rows) + 7
    rows.extend((clone_row(band,new_head-1),clone_row(header,new_head)))
    for i, rec in enumerate(data["carriers"], new_head+1):
        rows.append(clone_row(carrier,i,[int(v) if k=="DAS" else v for k,v in rec.items()]))
    replace_rows(tree,5,rows)
    for cell in tree.findall(f".//{NS}mergeCell"):
        if cell.get("ref") == f"A{old_head-1}:J{old_head-1}":
            cell.set("ref", f"A{new_head-1}:J{new_head-1}")
    pane = tree.find(f".//{NS}pane")
    if pane is not None:
        pane.set("ySplit", str(new_head))
        pane.set("topLeftCell", f"A{new_head+1}")


def update_gxe(tree, base, fits, weighted=False):
    if weighted:
        key = ("Day","RS")
        cols = [5,6,7,8,9,18,19,20,21,22]
        title = "S16 Table. Weighted CV reaction norms adjusted for population structure and genomic kinship"
    else:
        key = ("Trait","Day","RS")
        cols = [7,8,9,10,11,21,22,23,24,25]
        title = "S15 Table. Reaction norms adjusted for population structure and genomic kinship"
    models = {tuple(x[i] for i in key):x for x in fits}
    endpoint_fields = ["effect_SD","SE","lower95","upper95","P"]
    interaction_fields = ["difference_SD","SE","lower95","upper95","P"]
    trait_map = {"CV score":"CV", "Rank-transformed FVR":"FVR", "Chlorophyll content":"CC",
                 "Field visual rating":"FVR", "Chlorophyll content (CC)":"CC",
                 "Field visual rating (FVR)":"FVR"}
    update_cell(tree, "A1", title)
    update_cell(tree, "A2", "A joint model fitted environment-specific SNP and PC1–PC4 effects, genomic kinship, and covariance between paired environments. The marker-by-environment test contrasts the two standardized marker effects. Standard errors, 95% Wald intervals, and nominal P values are shown.")
    find_row(tree,2).set("ht","54")
    for column, header in [(cols[0],"PC and kinship-adjusted marker effect (SD)"),(cols[1],"Model SE"),(cols[6],"Interaction model SE")]:
        update_cell(tree,f"{get_column_letter(column+1)}3",header)
    old_rows = [row for row in base.iter_rows(min_row=4,values_only=True) if row[0] is not None]
    assert len(old_rows)==2*len(fits)
    seen = set()
    for number, old in enumerate(old_rows,4):
        if weighted:
            match = (str(old[0]), str(old[1]).removeprefix("rs"))
            env = old[4]
        else:
            match = (trait_map[old[0]],str(old[1]),str(old[2]).removeprefix("rs"))
            env = old[5]
        assert (match,env) not in seen
        seen.add((match,env))
        fit = models[match]
        prefix = "Control" if env == "Control" else "Fe_deficiency"
        values = [float(fit[f"{prefix}_{field}"]) for field in endpoint_fields]
        values += [float(fit[f"Interaction_{field}"]) for field in interaction_fields]
        for column, value in zip(cols, values):
            update_cell(tree, f"{get_column_letter(column+1)}{number}", value)
        if not weighted:
            update_cell(tree, f"M{number}", "Yes" if values[4] < .05 else "No")
            update_cell(tree, f"AA{number}", fit["Evidence_class"])


def update_haplotype_tests(tree, tests, comparisons, base):
    update_cell(tree, "A1", "S21 Table. Candidate-gene haplotype tests accounting for genomic kinship")
    update_cell(tree, "A2", "PC1–PC4 and kinship based on the 5,302 GWAS SNPs were included. Variance components were estimated by REML in the null model. Haplotype F tests use the fitted null covariance with BH correction within each trait, timepoint, and environment. Tukey comparisons are reported for BH-significant associations.")
    find_row(tree,2).set("ht","56")
    headers = ["Phenotype, timepoint and environment","Gene","RAP ID","Accessions","Haplotypes",
               "Null genomic variance fraction","Haplotype F","Numerator df","Residual df","Haplotype P","BH-adjusted P"]
    fields = ["context_ID","analysis_ID","RAP_ID","n","retained_haplotypes",
              "null_genomic_variance_fraction","kinship_F","numerator_df","residual_df","kinship_P","kinship_BH_P"]
    header, template = find_row(tree,3),find_row(tree,4)
    old_header, = [
        i for i, row in enumerate(base.values, 1)
        if i > 3 and "Contrast" in row
    ]
    old_pair_title = max(
        i for i, row in enumerate(base.values, 1)
        if 3 < i < old_header and row and row[0] is not None
    )
    band, pair_head, pair_template = (
        find_row(tree, i) for i in (old_pair_title, old_header, old_header + 1)
    )
    rows = [clone_row(header,3,headers)]
    for i,t in enumerate(tests.values(),4):
        rows.append(clone_row(template,i,[t[k] if j<3 else float(t[k]) for j,k in enumerate(fields)]))
    title_row = len(tests) + 5
    rows.append(clone_row(band,title_row,["Tukey-adjusted contrasts for significant gene contexts"]))
    rows.append(clone_row(pair_head,title_row+1,["Gene","Context","Contrast","Estimate","SE","df","t ratio","Tukey-adjusted P"]))
    selected = [row for row in comparisons if float(tests[row["context_ID"],row["analysis_ID"]]["kinship_BH_P"]) < .05]
    for i,t in enumerate(selected,title_row+2):
        values = [t["analysis_ID"],t["context_ID"],t["contrast"],
                  *[float(t[k]) for k in ("estimate","SE","df","t.ratio","p.value")]]
        new = clone_row(pair_template,i,values)
        if len(new) < 8:
            extra = deepcopy(new[-1])
            extra.set("r",f"H{i}")
            set_value(extra,values[-1])
            new.append(extra)
        rows.append(new)
    head_row = rows[-len(selected)-1]
    if len(head_row) < 8:
        extra = deepcopy(head_row[-1])
        extra.set("r",f"H{title_row+1}")
        set_value(extra,"Tukey-adjusted P")
        head_row.append(extra)
    replace_rows(tree,3,rows)
    for cell in tree.findall(f".//{NS}mergeCell"):
        address = cell.get("ref")
        if address.startswith(f"A{old_pair_title}:"):
            cell.set("ref",f"A{title_row}:K{title_row}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("source","output","haplotype_results","distribution","gxe","weighted_gxe"):
        parser.add_argument(name,type=Path)
    parser.add_argument("--haplotypes-only", action="store_true")
    args = parser.parse_args()
    h = args.haplotype_results
    test = {(x["context_ID"],x["analysis_ID"]):x for x in read_csv(h/"haplotype_PC_kinship_tests.csv")}
    means = {(x["context_ID"],x["analysis_ID"]):x for x in read_csv(h/"ALL_BH_significant_haplotypes_detailed.csv")}
    comparisons = read_csv(h/"PC_kinship_Tukey_comparisons.csv")
    input_json = args.distribution/"workbook_data.json"
    data = json.loads(input_json.read_text()) if input_json.exists() else None
    if data is None:
        raise ValueError("Supply the workbook_data.json from the favorable-haplotype workflow.")
    base = load_workbook(args.source,read_only=True,data_only=True)
    editors = {
        "S8 Table": lambda t: update_haplotype_summary(t,data,means,test),
        "S9 Table": lambda t: update_carriers(t,data,base["S9 Table"]),
        "S21 Table": lambda t: update_haplotype_tests(t,test,comparisons,base["S21 Table"]),
    }
    if not args.haplotypes_only:
        model = read_csv(args.gxe / "MTA_GxE_PC_kinship_results.csv")
        weighted = read_csv(args.weighted_gxe / "Weighted_CV_PC_kinship_reaction_norm_model_results.csv")
        editors["S15 Table"] = lambda t: update_gxe(t, base["S15 Table"], model)
        editors["S16 Table"] = lambda t: update_gxe(t, base["S16 Table"], weighted, weighted=True)
    with ZipFile(args.source) as old:
        changes = {}
        for sheet, update in editors.items():
            path = base[sheet]._worksheet_path
            tree = etree.fromstring(old.read(path))
            update(tree)
            changes[path] = etree.tostring(tree)
        with ZipFile(args.output,"w") as new:
            for entry in old.infolist():
                new.writestr(entry,changes.get(entry.filename,old.read(entry)))
    base.close()


if __name__ == "__main__":
    main()
