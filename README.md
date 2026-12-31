# Temporal mapping of iron-deficiency-induced chlorosis in direct-seeded rice

This repository contains the final analysis scripts and audited supplementary tables for the manuscript **“Temporal Mapping of Iron-Deficiency-Induced Chlorosis in Direct-Seeded Rice (DSR).”** Scripts are numbered in the order in which the analysis proceeds. Superseded 408-accession, unmatched-distribution, earlier G×E, and unused temporal-haplotype workflows are not included.

## Resubmission files

- [Supplementary Tables S1–S22](supplementary_tables/Temporal_Mapping_IDIC_Supplementary_Table.xlsx)
- [Revised Figures 5, 6, 8, S2, S6, S9, S21–S22, and S25–S32](Figures/Resubmission/)
- [S9 carrier list](supplementary_tables/S9_haplotype_carriers.csv)

The [numbered analyses](analyses/) correspond to the revised manuscript. The files originally published in [Scripts](Scripts/) and the top-level [Figures](Figures/) are earlier versions.

To check the formatted workbook against the compact results and export an identical submission copy, install `openpyxl` and run:

```sh
python analyses/15_supplementary_tables/01_prepare_submission_workbook.py --output Temporal_Mapping_IDIC_Supplementary_Table_Resubmission.xlsx
```

This step verifies the curated workbook. The numbered analysis scripts generate the source results.

## Analysis order

1. `analyses/01_image_phenotyping/` — PlantCV classification, unweighted CV score, weighted CV score, and adjusted means.
2. `analyses/02_phenotype_comparisons/` — paired phenotype distributions, threshold McNemar tests, and correlations, including S6.
3. `analyses/03_machine_learning/` — five-by-five nested cross-validation in the 377 accessions with complete measurements and chlorophyll-content prediction, and Figs. 2–3.
4. `analyses/04_genotype_qc_and_pca/` — 3K panel filtering, GWAS input preparation, PCA, and accession crosswalks.
5. `analyses/05_single_timepoint_gwas/` — primary five-model mrMLM analyses, rank-normalized FVR GWAS, and weighted-CV GWAS.
6. `analyses/06_gwas_diagnostics_and_figures/` — Manhattan/Q–Q plots, FVR residual diagnostics, and Fig. 5.
7. `analyses/07_snp_heritability/` — SNP heritability using all 5,302 GWAS markers, population-structure sensitivity, and check-informed broad-sense heritability.
8. `analyses/08_gxe_and_reaction_norms/` — Joint two-environment PC and kinship models, SNP-by-environment contrasts, and Figures 6, S21B, and S22.
9. `analyses/09_temporal_change_gwas/` — unweighted and weighted CV change-score GWAS.
10. `analyses/10_ld_and_candidate_genes/` — LD decay and ±250-kb candidate-gene identification.
11. `analyses/11_rice_gene_enrichment/` — rice-specific single-timepoint and temporal-change enrichment.
12. `analyses/12_haplotype_extraction/` — ±25-kb gene selection, HIGH/MODERATE variant filtering, and haplotype construction.
13. `analyses/13_pc_adjusted_haplotypes/` — Primary PC and kinship haplotype tests, adjusted means, Tukey contrasts, and significant-context figures.
14. `analyses/14_full_3k_distribution_and_gene_models/` — full-3K haplotype distribution, subpopulation enrichment, gene models, and Fig. 8.
15. `analyses/15_supplementary_tables/` — verification and export of the audited S1–S22 supplementary workbook.

For the submitted Fig. 2, use `03_machine_learning/01_run_nested_cv.R`.
The earlier layout in `02_phenotype_comparisons/07_compose_figure_2.R` is for comparison.
The nested analysis refits the models by default. Set `IDIC_REUSE_ML_RESULTS=1` only
when the saved predictions and tuning files come from the same inputs and folds.

The following commands reproduce S2 and S25 from the documented workflow and
saved enrichment results. For S6, supply the plot-level phenotype file and the
377-accession cohort file as the first two arguments.

```sh
Rscript analyses/01_image_phenotyping/04_plot_plantcv_workflow.R .
Rscript analyses/02_phenotype_comparisons/06_weighted_unweighted_cv_correlations_377.R <phenotype.csv> <cohort.csv> .
Rscript analyses/11_rice_gene_enrichment/01_single_timepoint_enrichment.R --plot-only analyses/11_rice_gene_enrichment/results/Rice_enrichment_all_S7_gene_sets.csv
```

The manuscript-to-code mapping is in `MANUSCRIPT_ANALYSIS_MANIFEST.tsv`. Input-path configuration is described in `PATH_CONFIGURATION.md`.

## Running the workflows

Run scripts from the repository root unless a script states otherwise. Each script has a short input section near the beginning. Large image, genotype, VCF, annotation, phenotype, and mrMLM intermediate files are not stored on GitHub; place them under `data/external/` or update the input path variables.

The workflows use R, Python, PLINK 2.0, bcftools, SnpEff/SnpSift, and SLURM. Package requirements are listed in `R_packages.txt` and `requirements.txt`.

## Audited analysis choices

- Phenotype comparisons use paired accessions available in both environments at each timepoint: 400 at 15 DAS, 389 at 28 DAS, and 381 at 45 DAS.
- Machine-learning analyses use 377 accessions with complete measurements and keep every observation from the same accession in one cross-validation fold.
- GWAS, genomic heritability, G×E, temporal change, and haplotype analyses use the fixed 372-accession genotyped panel.
- The primary GWAS uses 5,302 SNPs and PC1–PC4; final FVR GWAS uses the rank-based inverse-normal-transformed phenotype.
- Of 98 marker–trait associations (95 unique SNPs), 44 were supported by at least two models. Of 98 joint tests, 43 showed nominally significant interactions.
- Candidate genes are identified within ±250 kb of MTAs supported by at least two models; genes within ±25 kb enter haplotype analysis.
- Haplotype construction retains SnpEff HIGH- or MODERATE-impact variants. Association models adjust for PC1–PC4 and genomic kinship and use BH correction across genes within each phenotype–timepoint–environment combination.
- The final workbook contains S1–S22 Tables. S19 gives candidate-gene contexts, S20 gives the check-informed broad-sense estimates, S21 contains the primary PC and kinship tests and Tukey contrasts, and S22 identifies all 5,302 GWAS markers. IRRI selected the GWAS markers using its in-house pipeline. The separate PCA reconstruction scripts do not document the selection of the original GWAS panel.

Full numerical reruns require the external source data described in `DATA_AVAILABILITY.md`.

## Favorable haplotypes and enrichment

A haplotype qualifies when its PC and kinship-adjusted mean is significantly lower for CV
score or FVR, or higher for chlorophyll content, than at least one other
haplotype in the same BH-significant gene context. Pairwise significance is
based on the Tukey groups. All qualifying haplotypes are retained.

Use [10_tukey_supported_haplotypes.py](analyses/14_full_3k_distribution_and_gene_models/10_tukey_supported_haplotypes.py)
with the detailed PC-adjusted haplotype table, all study-panel assignments,
all complete 3K haplotype assignments, and
[subpopulation panel sizes](analyses/14_full_3k_distribution_and_gene_models/results/subpopulation_panel_sizes.csv).
The earlier scripts in workflow 14 produce intermediate allele-pattern
assignments. Script 10 applies the final significance rule and corrects the
one-sided enrichment tests across haplotypes and subpopulations within each
gene context. Run script 05 on its output directory to regenerate the figures.


### Reproducing the joint models

Set `IDIC_ANALYSIS_ROOT` to the analysis data folder and `IDIC_GRM_RDS` to the
relationship matrix built with `analyses/07_snp_heritability/build_gwas_relationship_matrix.R`.
The G×E scripts use the same marker, phenotype, and PC inputs listed in
`PATH_CONFIGURATION.md`. Run `01_test_mta_by_environment.R` and
`03_weighted_cv_reaction_norms.R`, then pass the main G×E output folder
to `02_summarize_gxe_effects.R`.

For haplotypes, give `05_test_haplotypes_with_kinship.R` the analysis-accession
folder produced by the preprocessing workflow, the same GRM, and a results folder.
Run `07_prepare_primary_haplotype_outputs.py` to construct the significant-context
summary, the plotting data, and the study-panel assignments. Give the summary
and plotting data to `06_plot_kinship_haplotypes.R`. Use
`01_build_favorable_definitions.py` to nominate the supported ordered allele
patterns before extracting full-panel genotypes, then `10_tukey_supported_haplotypes.py`
to summarize carrier distributions and enrichment. The same final results feed
`analyses/15_supplementary_tables/02_update_primary_kinship_tables.py`.
