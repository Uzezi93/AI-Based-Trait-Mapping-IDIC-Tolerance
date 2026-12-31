# Reviewer-response alignment audit

Results and figure checks updated on December 31, 2026.

The reviewer-response document was compared with the revised manuscript, the final supplementary workbook, and the compact result tables retained in this repository.

## Outcome

- No unresolved placeholders such as `Lines XX`, `Figure X`, or `Table SX` remain.
- Numerical claims in the responses match the revised manuscript and final result tables.
- Figure and table references used in the responses point to items retained in the manuscript or supplementary material.
- Statements about causality, tolerance, enrichment, and candidate genes use the same cautious interpretation as the manuscript.

## Principal cross-checks

- Image analysis: 2,425 experimental images and 19 independent pilot training images, with 49 sampled pixels per class.
- Paired phenotype comparisons: 400, 389, and 381 accessions at 15, 28, and 45 DAS, respectively.
- Machine learning: 377 accessions; unweighted-CV XGBoost accuracy 64.80% +/- 1.28% and macro-F1 65.54% +/- 1.35%.
- GWAS: 98 MTA records, 95 unique SNPs, and 44 MTAs supported by at least two models.
- Phenotypic variation explained: mean model-reported r-squared of 1.22%-5.74% per higher-confidence MTA, with a median of 2.91%; individual estimates of 0.92%-7.52%.
- GxE: 43 of 98 interactions met the nominal P < 0.05 threshold. Forty were consistent with conditional neutrality, two showed opposite effects, and one had neither within-environment effect significant. Two additional loci showed apparently stable effects.
- Temporal GWAS: 15 higher-confidence unweighted-CV MTAs and 13 weighted-CV MTAs.
- Enrichment: 2,088 unique single-timepoint candidate genes, of which 2,070 were recognized and 18 were unmapped; 801 unique genes were linked to the unweighted temporal-change MTAs.
- Haplotype analysis: 10 significant annotated gene contexts after BH correction within phenotype-timepoint-environment combinations; S9 lists the 14 favorable haplotypes and carrier accessions. S19 covers 175 screened gene contexts (170 genes). S21 reports the 139 tested contexts and Tukey contrasts for the 10 significant contexts.

## Analysis choices

- The final FVR GWAS uses rank-based inverse-normal-transformed FVR.
- Candidate genes are prioritized from +/-250-kb intervals around MTAs supported by at least two models; the haplotype analysis uses genes within +/-25 kb.
- The enrichment analysis uses rice-specific annotations rather than Arabidopsis ortholog enrichment.
- RCK is not presented as a validated favorable-haplotype result.
- Candidate-gene proximity, haplotype association, and enrichment are not described as proof of causality.
- Reduced chlorosis is distinguished from agronomic Fe-deficiency tolerance.
- Global BH correction was removed from the primary haplotype interpretation; correction is applied across genes within each phenotype-timepoint-environment combination.

## Figure and text checks

- S2 shows 49 training pixels per class, matching S2 Table and Methods 2.3.
- S6 shows the six weighted and unweighted CV correlations for 377 paired accessions per comparison. The Pearson correlations range from 0.975 to 0.991.
- Section 3.5, S14, S16 and S21 agree on the weighted CV associations. rs267794104 was detected at 28 DAS under control conditions and rs286999874 at 45 DAS under Fe deficiency.
- S25 shows the 24 significant terms in S6 Table with a single legend for enrichment source and gene count.
- Figure 6 and S15 show a significant control effect for rs271384775 (P = 0.049), an open point under Fe deficiency (P = 0.228), and a nonsignificant interaction (P = 0.546).
