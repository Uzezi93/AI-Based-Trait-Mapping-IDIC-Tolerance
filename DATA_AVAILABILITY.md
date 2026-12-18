# Data availability for repository users

Large source files are not bundled with this GitHub repository.

Required external inputs include:

- 3K Rice Genome base SNP data and associated accession metadata;
- the 5,302-marker GWAS genotype panel and PC covariates;
- adjusted phenotype tables for each trait, environment, and timepoint;
- SnpEff-annotated variant files used for candidate-gene haplotypes; and
- raw image-derived phenotype tables used before accession-level adjustment.

Use the data sources and permanent repository links reported in the manuscript’s Data Availability statement. Place downloaded files under `data/external/` or update the input-path block at the beginning of the corresponding script.

Large mrMLM intermediate results, genotype matrices, relationship-matrix objects, and duplicate high-resolution figure formats were excluded because they can be regenerated from the source data and scripts.
