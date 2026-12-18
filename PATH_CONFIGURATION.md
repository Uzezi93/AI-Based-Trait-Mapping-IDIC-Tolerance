# Configuring input paths

The repository contains the final analysis scripts, compact result tables, and supplementary workbook. Large source files are not duplicated in the repository. Before rerunning a workflow, update the input variables near the beginning of its script or define the indicated project directory for the HPC environment.

## Expected external inputs

- Raw field images and PlantCV training files.
- Adjusted phenotype and field-design files.
- 3K Rice Genome VCF, accession metadata, and rice annotation files.
- PLINK genotype files and principal components for the 372-accession panel.
- mrMLM intermediate and final-results files.
- SnpEff/SnpSift annotations and full-3K haplotype inputs.

Place portable inputs under `data/external/` when practical. Scripts that retain an original `/work/pi_brook_moyers_umb_edu/...` or local macOS path do so to preserve the exact analysis provenance. Change only the input/output path block; the statistical analysis code should not require alteration.

The compact result files under each numbered workflow allow the reported numerical summaries to be audited without distributing the large controlled input files.
