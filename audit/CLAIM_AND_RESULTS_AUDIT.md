# Claim, citation, and results audit

Results and figure checks updated on December 31, 2026.

## Citation verification

- The November 23 citation audit covered 88 references.
- Eighty-six DOI records were verified against Crossref or the corresponding primary bibliographic record, the augmentedRCBD Zenodo DOI was verified through DataCite, and the sole non-DOI source (Fukuoka, 1992) was checked against its bibliographic record.
- Every reference is cited in the manuscript body.
- No fabricated or unresolved reference was found.

The following bibliographic problems were corrected in the Google Doc:

1. Removed a duplicated 13-reference block.
2. Replaced a mixed Searle/emmeans record with the primary package reference (Lenth, 2016).
3. Replaced the unrelated OVP3 reference with the OsVP1/OsNHX1 paper that supports the OsAVP1 statement (Liu et al., 2010).
4. Corrected the PlantCV DOI to the article DOI rather than a figure DOI.
5. Removed the duplicated subtitle from the SnpEff reference.
6. Restored Fisher's original 1922 publication year.
7. Corrected the augmentedRCBD and Fukuoka bibliographic entries.

## Selected claim-level checks

- PlantCV multiclass Naive Bayes: the Gehan et al. (2017) article supports conversion of sampled RGB values to HSV, kernel-density estimation of class distributions, and pixel classification using the Pixel Inspection Tool training data.
- Paired threshold analysis: Pembury Smith and Ruxton (2020) supports McNemar testing for paired binary outcomes. The manuscript's exact two-sided implementation is conservative but valid.
- Estimated marginal means: Lenth (2016) is the appropriate primary software reference for the estimated marginal means and contrasts used in the haplotype analysis.
- OsAVP1: Liu et al. (2010) supports the cited connection to vacuolar pyrophosphatase activity and stress-related ion homeostasis. The previously listed OVP3 paper did not support that statement and was replaced.

Interpretive citations in the Discussion were checked for topic fit. They support the proposed biological context, but the manuscript appropriately labels enrichment and physiological explanations as hypotheses rather than evidence of pathway activation or causality.

## Results consistency

The manuscript, reviewer response, and final supplementary workbook agree on the following results.

- 377 accessions in the nested machine-learning analyses.
- Unweighted-CV XGBoost accuracy: 64.80% +/- 1.28%; macro-F1: 65.54% +/- 1.35%.
- 98 MTA records representing 95 unique SNPs.
- 44 MTAs supported by at least two GWAS models. All 44 have model-reported r-squared values.
- Mean phenotypic variation explained across supporting models: 1.22%-5.74% per MTA (median 2.91%); individual estimates: 0.92%-7.52%.
- 27 unweighted-CV MTAs and 22 weighted-CV MTAs.
- 15 higher-confidence unweighted temporal-change MTAs and 13 weighted temporal-change MTAs.
- 2,088 unique single-timepoint candidate genes; 2,070 recognized by g:Profiler and 18 unmapped (99.1%).
- 801 unique genes linked to the 15 unweighted temporal-change MTAs.
- 10 of 139 tested gene contexts were significant after within-context BH correction. Fourteen haplotypes met the directional Tukey criterion.

The final workbook contains S1–S22. S9 lists favorable haplotypes and carriers. S19 documents the 175 screened contexts, S20 reports check-informed broad-sense heritability, S21 gives the primary PC and kinship tests, and S22 lists all 5,302 GWAS markers. No spreadsheet formula errors were found.

The live manuscript and reviewer-response documents contain no unresolved `Lines XX`, `Figure X`, or `Table SX` placeholders. Their principal numerical claims and analysis descriptions agree; details are recorded in `REVIEWER_RESPONSE_ALIGNMENT.md`.

## Scope and cautions retained

- The 2,425 images in the image-analysis workflow include the complete experimental image set; the 2,232-image archive corresponds exactly to the 372-accession GWAS subset across two environments and three timepoints.
- The repository contains the final 372-accession GWAS and excludes the superseded 408-accession sensitivity analysis.
- FVR GWAS uses the rank-based inverse-normal-transformed phenotype; the original FVR values remain in descriptive and machine-learning analyses.
- Candidate-gene proximity, haplotype association, and enrichment are used for prioritization, not causal claims.
- The GxE classifications use nominal P < 0.05 as stated in the manuscript and supplementary tables.

## Repository validation

- Syntax checks passed for 43 R scripts, 17 Python scripts, and six SLURM scripts in the numbered analyses.
- The rerun of the primary and weighted joint models reproduced the saved results exactly. The profile-likelihood heritability analysis used all 5,302 SNPs.
- The final workbook contains 22 consecutively named sheets (`S1 Table` through `S22 Table`) and no spreadsheet error tokens.
- Complete numerical reruns require the external image, genotype, VCF, annotation, phenotype, and mrMLM files listed in `DATA_AVAILABILITY.md` and `PATH_CONFIGURATION.md`.

## Figure and text checks

- S2 shows 49 training pixels per class, matching S2 Table and Methods 2.3.
- S6 shows the six weighted and unweighted CV correlations for 377 paired accessions per comparison. The Pearson correlations range from 0.975 to 0.991.
- Section 3.5, S14, S16 and S21 agree on the weighted CV associations. rs267794104 was detected at 28 DAS under control conditions and rs286999874 at 45 DAS under Fe deficiency.
- S25 shows the 24 significant terms in S6 Table with a single legend for enrichment source and gene count.
- Figure 6 and S15 show a significant control effect for rs271384775 (P = 0.049), an open point under Fe deficiency (P = 0.228), and a nonsignificant interaction (P = 0.546).
