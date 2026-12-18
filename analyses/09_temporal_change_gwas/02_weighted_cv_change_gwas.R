#!/usr/bin/env Rscript

# Run the shared temporal change-score GWAS workflow with the weighted CV score.

arguments <- commandArgs(trailingOnly = FALSE)
script_argument <- arguments[grepl("^--file=", arguments)]
script_file <- sub("^--file=", "", script_argument[1])
# Rscript can encode spaces in the path it passes to commandArgs().
if (!file.exists(script_file)) {
  script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
}
script_dir <- dirname(normalizePath(script_file))

# Select the weighted inputs and outputs in the shared workflow. The GWAS
# settings stay the same as in the unweighted analysis.
Sys.setenv(TEMPORAL_CV_MODE = "weighted")
source(file.path(script_dir, "01_unweighted_cv_change_gwas.R"))
