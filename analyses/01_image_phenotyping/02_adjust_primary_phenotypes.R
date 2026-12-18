#!/usr/bin/env Rscript

# Estimate block-adjusted genotype means for FVR, CV score, and chlorophyll
# content in each environment and timepoint of the augmented RCBD.

suppressPackageStartupMessages({
  library(augmentedRCBD)
  library(dplyr)
  library(readr)
  library(tibble)
})

input_file <- Sys.getenv(
  "IDIC_RAW_PHENOTYPE_FILE",
  "data/external/3K_minicore_field_phenotypes.csv"
)
output_dir <- Sys.getenv(
  "IDIC_ADJUSTED_PHENOTYPE_DIR",
  "results/adjusted_phenotypes"
)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

field_data <- read_csv(input_file, show_col_types = FALSE) %>%
  mutate(
    Bed = factor(ceiling(as.numeric(`PLOT.NO.`) / 192)),
    ENTRY_NO = factor(ENTRY_NO)
  )

analysis_plan <- tribble(
  ~column, ~trait, ~day, ~environment,
  "CTRL_IDIC_1", "FVR", 15, "Control",
  "TRTD_IDIC_1", "FVR", 15, "Fe_deficiency",
  "CTRL_IDIC_2", "FVR", 28, "Control",
  "TRTD_IDIC_2", "FVR", 28, "Fe_deficiency",
  "CTRL_IDIC_3", "FVR", 45, "Control",
  "TRTD_IDIC_3", "FVR", 45, "Fe_deficiency",
  "CTRL_CV_SCORE_1", "CV", 15, "Control",
  "TRTD_CV_SCORE_1", "CV", 15, "Fe_deficiency",
  "CTRL_CV_SCORE_2", "CV", 28, "Control",
  "TRTD_CV_SCORE_2", "CV", 28, "Fe_deficiency",
  "CTRL_CV_SCORE_3", "CV", 45, "Control",
  "TRTD_CV_SCORE_3", "CV", 45, "Fe_deficiency",
  "CTRL_AVG_SPAD_1", "CC", 28, "Control",
  "TRTD_AVG_SPAD_1", "CC", 28, "Fe_deficiency",
  "CTRL_AVG_SPAD_2", "CC", 45, "Control",
  "TRTD_AVG_SPAD_2", "CC", 45, "Fe_deficiency"
)

# Fit each trait, day, and environment separately so block adjustment uses the
# plots from that analysis. Save adjusted genotype means for the GWAS inputs.
adjust_one_trait <- function(column, trait, day, environment) {
  analysis_data <- field_data %>%
    transmute(
      block = Bed,
      genotype = ENTRY_NO,
      phenotype = suppressWarnings(as.numeric(.data[[column]]))
    ) %>%
    filter(is.finite(phenotype))

  fit <- augmentedRCBD(
    analysis_data$block,
    analysis_data$genotype,
    analysis_data$phenotype,
    method.comp = "lsd",
    alpha = 0.05,
    group = TRUE,
    console = FALSE
  )

  adjusted_means <- as_tibble(fit[["Means"]])
  output_file <- file.path(
    output_dir,
    paste(day, environment, trait, "adjusted_means.csv", sep = "_")
  )
  write_csv(adjusted_means, output_file)

  tibble(
    trait = trait,
    day = day,
    environment = environment,
    source_column = column,
    observations = nrow(analysis_data),
    output_file = output_file
  )
}

run_log <- bind_rows(lapply(seq_len(nrow(analysis_plan)), function(index) {
  do.call(adjust_one_trait, as.list(analysis_plan[index, ]))
}))

write_csv(run_log, file.path(output_dir, "adjusted_phenotype_manifest.csv"))
