# SNP heritability

Use the original GWAS marker CSV with columns for marker ID, chromosome,
position, and the 372 accession genotypes. The GRM includes all 5,302 SNPs.
Genotypes are coded as 0 or 2 and missing calls are filled with the SNP mean
dosage for matrix construction.

```sh
Rscript build_gwas_relationship_matrix.R <GWAS marker CSV> <analysis directory>
Rscript 03_population_structure_sensitivity.R <analysis directory> <weighted GWAS directory>
```

The analysis directory also needs `analysis_input_manifest.csv` with the columns
`trait,day,environment,input_dir,pheno_file,pca_file,marker_file`. The weighted
GWAS directory supplies the adjusted weighted CV values. The fit writes the
44 adjusted and unadjusted model results and the 32 unweighted rows used in S11.
It also produces the figures for the primary and sensitivity estimates.
Scripts 01 and 02 retain the earlier Wald summaries for comparison. The
check-informed broad-sense results in S20 come from script 05 and its plot-level
input.

`GRM_marker_QC.csv` summarizes the observed calls in the GWAS matrix.
Its minimum call rate describes this file and does not specify the filtering used
to create it.
