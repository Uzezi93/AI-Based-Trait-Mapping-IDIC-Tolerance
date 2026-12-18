#!/usr/bin/env Rscript

# Collate the PC1-PC4-adjusted haplotype results that remain significant after
# Benjamini-Hochberg correction within each phenotype/time/environment context.

suppressPackageStartupMessages(library(dplyr))

analysis_root <- Sys.getenv(
  "HAP_ANALYSIS_ROOT",
  unset = paste0(
    Sys.getenv("HOME"),
    "/Documents/Paper_Submissions/Plant_genome_figures/",
    "Plant_Phenome_Revision/haplotype_analysis_pop_structure/",
    "All_Methods_25kb_PC_Adjusted_Haplotype_Analysis"
  )
)

overall <- read.csv(file.path(analysis_root, "all_overall_haplotype_tests.csv"), check.names = FALSE)
means <- read.csv(file.path(analysis_root, "all_adjusted_haplotype_means.csv"), check.names = FALSE)

significant <- overall %>%
  filter(BH_P_within_context < 0.05) %>%
  arrange(day_DAS, environment, phenotyping_method, P)

format_haplotype <- function(x) {
  paste0(
    x$Hap_label, " (adjusted mean = ", sprintf("%.3f", x$emmean),
    "; 95% CI = ", sprintf("%.3f", x$lower.CL), " to ",
    sprintf("%.3f", x$upper.CL), "; n = ", x$n,
    "; Tukey group ", x$Tukey_group, ")"
  )
}

summary_rows <- vector("list", nrow(significant))

for (i in seq_len(nrow(significant))) {
  test <- significant[i, ]
  gene_means <- means %>%
    filter(
      .data$context_ID == test$context_ID,
      .data$analysis_ID == test$analysis_ID
    ) %>%
    arrange(emmean)

  # Rank adjusted means in the direction of interest. Tukey letters are
  # reported separately because overlapping letters do not define a rank.
  top_mean <- if (test$favorable_direction == "higher") {
    max(gene_means$emmean)
  } else {
    min(gene_means$emmean)
  }
  top_ranked <- gene_means %>% filter(.data$emmean == .env$top_mean)
  other <- gene_means %>% filter(.data$emmean != .env$top_mean)

  summary_rows[[i]] <- data.frame(
    Run = test$context_ID,
    Phenotyping_method = test$phenotyping_method,
    Day_DAS = test$day_DAS,
    Environment = test$environment,
    LOC_ID = ifelse(is.na(test$MSU_ID) || test$MSU_ID == "", test$analysis_ID, test$MSU_ID),
    Analysis_ID = test$analysis_ID,
    RAP_ID = test$RAP_ID,
    # Preserve the existing CSV column name for its downstream readers.
    Superior_adjusted_haplotype = paste(
      vapply(seq_len(nrow(top_ranked)), function(j) format_haplotype(top_ranked[j, ]), character(1)),
      collapse = "; "
    ),
    Other_haplotypes = paste(
      vapply(seq_len(nrow(other)), function(j) format_haplotype(other[j, ]), character(1)),
      collapse = "; "
    ),
    Favorable_direction = test$favorable_direction,
    Accessions_in_model = test$n,
    Retained_haplotypes = test$retained_haplotypes,
    Haplotype_F = test$F,
    Haplotype_P = test$P,
    BH_FDR_within_context = test$BH_P_within_context,
    Partial_eta_squared = test$partial_eta_squared,
    Incremental_R2 = test$incremental_R2,
    Nominating_MTAs = test$nominating_MTAs,
    MTA_positions = test$MTA_positions,
    Chromosomes = test$chromosomes,
    GWAS_methods = test$GWAS_methods,
    stringsAsFactors = FALSE
  )
}

summary_table <- bind_rows(summary_rows)

detailed_table <- means %>%
  inner_join(
    significant %>%
      dplyr::select(
        context_ID, analysis_ID, phenotype_scale, retained_haplotypes,
        F,
        partial_eta_squared, incremental_R2,
        nominating_MTAs, MTA_positions, chromosomes, GWAS_methods
      ),
    by = c("context_ID", "analysis_ID")
  ) %>%
  arrange(day_DAS, environment, phenotyping_method, analysis_ID, emmean)

write.csv(
  summary_table,
  file.path(analysis_root, "ALL_BH_significant_haplotypes_summary.csv"),
  row.names = FALSE, na = ""
)
write.csv(
  detailed_table,
  file.path(analysis_root, "ALL_BH_significant_haplotypes_detailed.csv"),
  row.names = FALSE, na = ""
)

cat("BH-significant gene-contexts:", nrow(summary_table), "\n")
cat("Unique analysis IDs:", length(unique(summary_table$Analysis_ID)), "\n")
cat("Detailed haplotype rows:", nrow(detailed_table), "\n")
