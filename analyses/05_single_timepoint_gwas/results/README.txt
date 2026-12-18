Weighted adjusted CV score GWAS

Run from the Mac Terminal with the plantcv environment active:

Rscript "/Users/uzeziokinedo/Documents/Paper_Submissions/Plant_genome_figures/Plant_Phenome_Revision/GWAS_Weighted_CV_Score/run_weighted_cv_mrmlm_gwas.R"

The script runs six analyses:
- Day 15 Control
- Day 15 Treatment
- Day 28 Control
- Day 28 Treatment
- Day 45 Control
- Day 45 Treatment

Each analysis receives its own folder. The script uses the weighted adjusted means as phenotypes and reads marker and PCA data from the matching OneDrive analysis directory. It writes a combined MTA table and a run-summary table after all six analyses finish.
