#!/usr/bin/env Rscript

# PC-adjusted haplotype analyses for all candidate-gene contexts.

suppressPackageStartupMessages({
  library(dplyr)
  library(emmeans)
  library(multcomp)
  library(ggplot2)
})

options(stringsAsFactors = FALSE)
emm_options(rg.limit = 100000)

analysis_root <- Sys.getenv(
  "HAP_ANALYSIS_ROOT",
  unset = paste0(
    Sys.getenv("HOME"),
    "/Documents/Paper_Submissions/Plant_genome_figures/",
    "Plant_Phenome_Revision/haplotype_analysis_pop_structure/",
    "All_Methods_25kb_PC_Adjusted_Haplotype_Analysis"
  )
)
haplotype_root <- Sys.getenv(
  "HAP_TABLE_ROOT",
  unset = paste0(
    Sys.getenv("HOME"),
    "/Documents/Paper_Submissions/Plant_genome_figures/",
    "Plant_Phenome_Revision/haplotype_analysis_pop_structure/",
    "All_Methods_25kb_MSU_named_haplotype_tables"
  )
)

context_file <- file.path(
  haplotype_root, "candidate_gene_contexts_with_MSU_IDs.csv"
)
manifest_file <- file.path(
  haplotype_root, "analysis_ready_haplotype_manifest.csv"
)
phenotype_manifest_file <- file.path(analysis_root, "phenotype_manifest.csv")
pc_file <- paste0(
  Sys.getenv("HOME"),
  "/Documents/Paper_Submissions/Plant_genome_figures/",
  "Plant_Phenome_Revision/FVR_Rank_Normal_GWAS_Sensitivity/",
  "Day_15_Control/inputs/pca_PC1_PC4.csv"
)

results_root <- file.path(analysis_root, "results")
dir.create(results_root, recursive = TRUE, showWarnings = FALSE)

required_files <- c(
  context_file, manifest_file, phenotype_manifest_file, pc_file
)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0) {
  stop("Missing required input files:\n", paste(missing_files, collapse = "\n"))
}

clean_accession <- function(x) {
  x <- trimws(as.character(x))
  x <- gsub("[ .-]+", "_", x)
  # The extracted haplotype tables contain PLINK FID and IID joined together
  # (for example, IRIS_313_7641_IRIS_313_7641). Collapse that duplicated ID.
  x <- sub("^(IRIS_313_[0-9]+)_\\1$", "\\1", x, perl = TRUE)
  gsub("^IRIS_313_", "IRIS_313-", x)
}

safe_name <- function(x) {
  gsub("[^A-Za-z0-9._-]", "_", x)
}

natural_haplotype_order <- function(x) {
  number <- suppressWarnings(as.integer(sub("^H", "", x)))
  order(is.na(number), number, x)
}

read_phenotype <- function(file) {
  x <- read.csv(file, check.names = FALSE)
  if (ncol(x) < 2) stop("Phenotype file has fewer than two columns: ", file)
  data.frame(
    Accession = clean_accession(x[[1]]),
    Phenotype = suppressWarnings(as.numeric(x[[2]])),
    stringsAsFactors = FALSE
  ) %>%
    filter(!is.na(Accession), Accession != "", is.finite(Phenotype)) %>%
    distinct(Accession, .keep_all = TRUE)
}

read_pcs <- function(file) {
  x <- read.csv(file, skip = 1, check.names = FALSE)
  if (ncol(x) < 5) stop("PC file does not contain ID and PC1-PC4: ", file)
  names(x)[1:5] <- c("Accession", "PC1", "PC2", "PC3", "PC4")
  x %>%
    transmute(
      Accession = clean_accession(Accession),
      across(PC1:PC4, as.numeric)
    ) %>%
    filter(if_all(c(Accession, PC1:PC4), ~ !is.na(.x))) %>%
    distinct(Accession, .keep_all = TRUE)
}

parse_context <- function(method, analysis, day, environment) {
  method_short <- case_when(
    method == "CV score" ~ "CV",
    method == "Chlorophyll content" ~ "CC",
    grepl("FVR", method) ~ "FVR",
    TRUE ~ method
  )

  day_value <- as.character(day)
  environment_value <- as.character(environment)
  if (is.na(day_value) || day_value == "") {
    day_value <- sub(".*Day_([0-9]+).*", "\\1", analysis)
  }
  if (is.na(environment_value) || environment_value == "") {
    environment_value <- ifelse(
      grepl("_Control_", analysis), "Control", "Fe-deficiency"
    )
  }
  data.frame(
    method_short = method_short,
    day_value = day_value,
    environment_value = environment_value,
    stringsAsFactors = FALSE
  )
}

contexts <- read.csv(context_file, check.names = FALSE)
manifest <- read.csv(manifest_file, check.names = FALSE)
phenotype_manifest <- read.csv(phenotype_manifest_file, check.names = FALSE)
pcs <- read_pcs(pc_file)

parsed <- Map(
  parse_context,
  contexts$phenotyping_method,
  contexts$analysis,
  contexts$day_DAS,
  contexts$environment
)
contexts$method_short <- vapply(parsed, `[[`, character(1), "method_short")
contexts$day_value <- vapply(parsed, `[[`, character(1), "day_value")
contexts$environment_value <- vapply(
  parsed, `[[`, character(1), "environment_value"
)

contexts <- contexts %>%
  mutate(
    day_value = as.integer(day_value),
    context_ID = paste0(
      "Day_", day_value, "_",
      ifelse(environment_value == "Control", "Control", "Fe_deficiency"),
      "_", method_short
    )
  )

# There is currently one MTA-gene record per test, but this grouping also makes
# the script safe if a gene is nominated by more than one nearby MTA later.
tests <- contexts %>%
  group_by(
    analysis_ID, RAP_ID, MSU_ID, mapping_status,
    method_short, day_value, environment_value, context_ID,
    phenotyping_method
  ) %>%
  summarise(
    nominating_analyses = paste(sort(unique(analysis)), collapse = "; "),
    nominating_MTAs = paste(sort(unique(RS)), collapse = "; "),
    MTA_positions = paste(sort(unique(MTA_position)), collapse = "; "),
    chromosomes = paste(sort(unique(chromosome)), collapse = "; "),
    GWAS_methods = paste(sort(unique(GWAS_methods)), collapse = "; "),
    candidate_sources = paste(sort(unique(candidate_source)), collapse = "; "),
    .groups = "drop"
  )

phenotype_cache <- list()
input_audit <- list()
for (i in seq_len(nrow(phenotype_manifest))) {
  item <- phenotype_manifest[i, ]
  key <- paste(item$phenotyping_method, item$day_DAS, item$environment, sep = "|")
  phenotype_cache[[key]] <- read_phenotype(item$phenotype_file)
  input_audit[[length(input_audit) + 1]] <- data.frame(
    phenotyping_method = item$phenotyping_method,
    day_DAS = item$day_DAS,
    environment = item$environment,
    phenotype_scale = item$phenotype_scale,
    phenotype_file = item$phenotype_file,
    phenotype_n = nrow(phenotype_cache[[key]]),
    pc_n = nrow(pcs),
    phenotype_pc_overlap = length(intersect(
      phenotype_cache[[key]]$Accession, pcs$Accession
    )),
    stringsAsFactors = FALSE
  )
}
write.csv(
  bind_rows(input_audit),
  file.path(analysis_root, "phenotype_and_PC_input_audit.csv"),
  row.names = FALSE
)

overall_results <- list()
mean_results <- list()
pairwise_results <- list()
analysis_audit <- list()

for (i in seq_len(nrow(tests))) {
  test <- tests[i, ]
  gene_id <- test$analysis_ID
  context_id <- test$context_ID
  audit_base <- data.frame(
    context_ID = context_id,
    phenotyping_method = test$method_short,
    day_DAS = test$day_value,
    environment = test$environment_value,
    analysis_ID = gene_id,
    MSU_ID = test$MSU_ID,
    RAP_ID = test$RAP_ID,
    stringsAsFactors = FALSE
  )

  manifest_row <- manifest %>%
    filter(.data$analysis_ID == .env$gene_id)
  if (nrow(manifest_row) != 1) {
    analysis_audit[[length(analysis_audit) + 1]] <- audit_base %>%
      mutate(status = "No analysis-ready haplotype table", n = NA, haplotypes = NA)
    next
  }

  hap_file <- file.path(
    haplotype_root, manifest_row$sample_haplotype_file[[1]]
  )
  if (!file.exists(hap_file)) {
    analysis_audit[[length(analysis_audit) + 1]] <- audit_base %>%
      mutate(status = "Haplotype file missing", n = NA, haplotypes = NA)
    next
  }

  phenotype_key <- paste(
    test$method_short, test$day_value, test$environment_value, sep = "|"
  )
  phenotype <- phenotype_cache[[phenotype_key]]
  if (is.null(phenotype)) {
    analysis_audit[[length(analysis_audit) + 1]] <- audit_base %>%
      mutate(status = "Phenotype was not resolved", n = NA, haplotypes = NA)
    next
  }

  haplotypes <- read.csv(hap_file, check.names = FALSE) %>%
    transmute(
      Accession = clean_accession(Accession),
      Hap_label = as.character(Hap_label),
      Haplotype_sequence = as.character(Haplotype_sequence)
    ) %>%
    distinct(Accession, .keep_all = TRUE)

  analysis_data <- haplotypes %>%
    inner_join(phenotype, by = "Accession") %>%
    inner_join(pcs, by = "Accession") %>%
    filter(if_all(c(Phenotype, PC1:PC4), ~ !is.na(.x)))

  # Reapply the minimum size after matching phenotype and PC data.
  retained_labels <- analysis_data %>%
    count(Hap_label, name = "n") %>%
    filter(n >= 3) %>%
    pull(Hap_label)
  analysis_data <- analysis_data %>%
    filter(Hap_label %in% retained_labels)

  label_order <- unique(analysis_data$Hap_label)
  label_order <- label_order[natural_haplotype_order(label_order)]
  analysis_data$Haplotype <- factor(
    analysis_data$Hap_label, levels = label_order
  )

  n_haplotypes <- nlevels(analysis_data$Haplotype)
  if (nrow(analysis_data) == 0 || n_haplotypes < 2) {
    analysis_audit[[length(analysis_audit) + 1]] <- audit_base %>%
      mutate(
        status = "Fewer than two retained haplotypes",
        n = nrow(analysis_data), haplotypes = n_haplotypes
      )
    next
  }

  # Test whether adding haplotype improves the model after accounting
  # for the four genetic PCs.
  reduced_model <- lm(
    Phenotype ~ PC1 + PC2 + PC3 + PC4,
    data = analysis_data
  )
  full_model <- lm(
    Phenotype ~ Haplotype + PC1 + PC2 + PC3 + PC4,
    data = analysis_data
  )
  model_comparison <- anova(reduced_model, full_model)
  haplotype_p <- model_comparison$`Pr(>F)`[2]
  haplotype_F <- model_comparison$F[2]
  haplotype_df <- model_comparison$Df[2]
  residual_df <- df.residual(full_model)
  ss_haplotype <- model_comparison$`Sum of Sq`[2]
  residual_ss <- deviance(full_model)
  partial_eta_squared <- ss_haplotype / (ss_haplotype + residual_ss)
  incremental_R2 <- summary(full_model)$r.squared - summary(reduced_model)$r.squared

  # Use the fitted model for PC-adjusted means and confidence intervals.
  # Tukey adjustment applies to the pairwise comparisons within this gene.
  emm <- emmeans(full_model, ~ Haplotype)
  emm_table <- as.data.frame(confint(emm)) %>%
    rename(Hap_label = Haplotype)
  pairwise_table <- as.data.frame(pairs(emm, adjust = "tukey"))

  letters_table <- tryCatch(
    as.data.frame(
      multcomp::cld(
        emm, adjust = "tukey", Letters = letters,
        sort = FALSE, rg.limit = 100000
      )
    ) %>%
      transmute(Hap_label = as.character(Haplotype), Tukey_group = trimws(.group)),
    error = function(e) data.frame(
      Hap_label = emm_table$Hap_label,
      Tukey_group = NA_character_
    )
  )

  observed <- analysis_data %>%
    group_by(Hap_label, Haplotype_sequence) %>%
    summarise(
      n = n(),
      observed_mean = mean(Phenotype),
      observed_sd = sd(Phenotype),
      observed_median = median(Phenotype),
      .groups = "drop"
    )

  favorable_direction <- ifelse(test$method_short == "CC", "higher", "lower")
  adjusted_means <- observed %>%
    left_join(emm_table, by = "Hap_label") %>%
    left_join(letters_table, by = "Hap_label") %>%
    mutate(
      context_ID = context_id,
      phenotyping_method = test$method_short,
      day_DAS = test$day_value,
      environment = test$environment_value,
      analysis_ID = gene_id,
      MSU_ID = test$MSU_ID,
      RAP_ID = test$RAP_ID,
      favorable_direction = favorable_direction,
      favorable_rank = ifelse(
        favorable_direction == "higher",
        rank(-emmean, ties.method = "min"),
        rank(emmean, ties.method = "min")
      ),
      is_best_adjusted_mean = favorable_rank == 1
    ) %>%
    arrange(favorable_rank, Hap_label)

  overall <- data.frame(
    context_ID = context_id,
    phenotyping_method = test$method_short,
    phenotype_scale = phenotype_manifest %>%
      filter(
        .data$phenotyping_method == test$method_short,
        .data$day_DAS == test$day_value,
        .data$environment == test$environment_value
      ) %>% pull(.data$phenotype_scale) %>% first(),
    day_DAS = test$day_value,
    environment = test$environment_value,
    analysis_ID = gene_id,
    MSU_ID = test$MSU_ID,
    RAP_ID = test$RAP_ID,
    mapping_status = test$mapping_status,
    n = nrow(analysis_data),
    retained_haplotypes = n_haplotypes,
    F = haplotype_F,
    numerator_df = haplotype_df,
    residual_df = residual_df,
    P = haplotype_p,
    partial_eta_squared = partial_eta_squared,
    incremental_R2 = incremental_R2,
    favorable_direction = favorable_direction,
    nominating_MTAs = test$nominating_MTAs,
    MTA_positions = test$MTA_positions,
    chromosomes = test$chromosomes,
    GWAS_methods = test$GWAS_methods,
    stringsAsFactors = FALSE
  )

  gene_dir <- file.path(results_root, context_id, safe_name(gene_id))
  dir.create(gene_dir, recursive = TRUE, showWarnings = FALSE)

  write.csv(analysis_data, file.path(gene_dir, "analysis_accessions.csv"), row.names = FALSE)
  write.csv(overall, file.path(gene_dir, "overall_haplotype_test.csv"), row.names = FALSE)
  write.csv(adjusted_means, file.path(gene_dir, "adjusted_haplotype_means.csv"), row.names = FALSE)
  write.csv(pairwise_table, file.path(gene_dir, "Tukey_pairwise_comparisons.csv"), row.names = FALSE)

  capture.output(
    {
      cat("Reduced model (PC1-PC4 only)\n\n")
      print(summary(reduced_model))
      cat("\nFull model (haplotype and PC1-PC4)\n\n")
      print(summary(full_model))
      cat("\nNested-model test of the haplotype term\n\n")
      print(model_comparison)
    },
    file = file.path(gene_dir, "model_summary.txt")
  )

  # Match the manuscript plot style: order haplotypes from the lowest to the
  # highest PC-adjusted mean and place sample sizes and Tukey groups above them.
  plot_order <- adjusted_means %>%
    arrange(emmean) %>%
    pull(Hap_label)
  plot_means <- adjusted_means %>%
    mutate(Hap_label = factor(Hap_label, levels = plot_order)) %>%
    arrange(Hap_label)
  plot_data <- analysis_data %>%
    mutate(Hap_label = factor(Hap_label, levels = plot_order))
  y_range <- diff(range(
    c(plot_data$Phenotype, plot_means$lower.CL, plot_means$upper.CL),
    na.rm = TRUE
  ))
  if (!is.finite(y_range) || y_range == 0) y_range <- 1
  annotation_y <- max(
    plot_data$Phenotype, plot_means$upper.CL, na.rm = TRUE
  ) + 0.08 * y_range
  plot_labels <- plot_means %>%
    mutate(
      letter_y = annotation_y,
      sample_size_y = annotation_y + 0.08 * y_range
    )
  y_label <- ifelse(
    test$method_short == "FVR",
    "Rank-transformed adjusted FVR",
    ifelse(test$method_short == "CC", "Adjusted chlorophyll content", "Adjusted CV score")
  )
  p <- ggplot(plot_data, aes(Hap_label, Phenotype, fill = Hap_label)) +
    geom_boxplot(width = 0.65, outlier.shape = NA, alpha = 0.65) +
    geom_jitter(width = 0.10, alpha = 0.32, size = 1.2) +
    geom_pointrange(
      data = plot_means,
      aes(x = Hap_label, y = emmean, ymin = lower.CL, ymax = upper.CL),
      inherit.aes = FALSE, colour = "black", linewidth = 0.8, size = 0.7
    ) +
    geom_text(
      data = plot_labels,
      aes(x = Hap_label, y = sample_size_y, label = paste0("n = ", n)),
      inherit.aes = FALSE, fontface = "bold", size = 5
    ) +
    geom_text(
      data = plot_labels,
      aes(x = Hap_label, y = letter_y, label = Tukey_group),
      inherit.aes = FALSE, fontface = "bold", size = 5
    ) +
    scale_fill_viridis_d(option = "D", end = 0.90) +
    scale_y_continuous(expand = expansion(mult = c(0.04, 0.20))) +
    labs(
      title = paste0(test$day_value, " DAS, ", test$environment_value),
      subtitle = gene_id,
      x = "Haplotype", y = y_label
    ) +
    theme_bw(base_size = 14) +
    theme(
      legend.position = "none",
      plot.title = element_text(face = "bold", hjust = 0.5, size = 17),
      plot.subtitle = element_text(face = "bold", hjust = 0.5, size = 19),
      axis.title = element_text(face = "bold"),
      axis.text = element_text(colour = "black", face = "bold"),
      axis.text.x = element_text(angle = 45, hjust = 1),
      panel.grid.major = element_line(colour = "grey85", linewidth = 0.45),
      panel.grid.minor = element_line(colour = "grey93", linewidth = 0.30),
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.7)
    )
  figure_width <- max(7, n_haplotypes * 0.70)
  ggsave(file.path(gene_dir, "PC_adjusted_haplotype_plot.png"), p,
         width = figure_width, height = 6, dpi = 600)
  ggsave(file.path(gene_dir, "PC_adjusted_haplotype_plot.pdf"), p,
         width = figure_width, height = 6)

  pairwise_table <- pairwise_table %>%
    mutate(
      context_ID = context_id,
      analysis_ID = gene_id,
      MSU_ID = test$MSU_ID,
      RAP_ID = test$RAP_ID
    )
  overall_results[[length(overall_results) + 1]] <- overall
  mean_results[[length(mean_results) + 1]] <- adjusted_means
  pairwise_results[[length(pairwise_results) + 1]] <- pairwise_table
  analysis_audit[[length(analysis_audit) + 1]] <- audit_base %>%
    mutate(status = "Completed", n = nrow(analysis_data), haplotypes = n_haplotypes)
}

# Apply BH correction to the overall haplotype tests across genes within
# each phenotype, day, and environment.
overall_combined <- bind_rows(overall_results) %>%
  group_by(context_ID) %>%
  mutate(BH_P_within_context = p.adjust(P, method = "BH")) %>%
  ungroup() %>%
  arrange(P)

means_combined <- bind_rows(mean_results) %>%
  left_join(
    overall_combined %>%
      dplyr::select(context_ID, analysis_ID, P, BH_P_within_context),
    by = c("context_ID", "analysis_ID")
  )
pairwise_combined <- bind_rows(pairwise_results)
audit_combined <- bind_rows(analysis_audit)

context_summary <- audit_combined %>%
  count(context_ID, phenotyping_method, day_DAS, environment, status, name = "tests") %>%
  tidyr::pivot_wider(names_from = status, values_from = tests, values_fill = 0) %>%
  left_join(
    overall_combined %>%
      group_by(context_ID) %>%
      summarise(
        nominal_P_below_0.05 = sum(P < 0.05, na.rm = TRUE),
        BH_within_context_below_0.05 = sum(BH_P_within_context < 0.05, na.rm = TRUE),
        .groups = "drop"
      ),
    by = "context_ID"
  ) %>%
  mutate(across(c(nominal_P_below_0.05, BH_within_context_below_0.05), ~ tidyr::replace_na(.x, 0)))

write.csv(overall_combined, file.path(analysis_root, "all_overall_haplotype_tests.csv"), row.names = FALSE)
write.csv(means_combined, file.path(analysis_root, "all_adjusted_haplotype_means.csv"), row.names = FALSE)
write.csv(pairwise_combined, file.path(analysis_root, "all_Tukey_pairwise_comparisons.csv"), row.names = FALSE)
write.csv(audit_combined, file.path(analysis_root, "analysis_audit.csv"), row.names = FALSE)
write.csv(context_summary, file.path(analysis_root, "context_summary.csv"), row.names = FALSE)
write.csv(
  overall_combined %>% filter(P < 0.05),
  file.path(analysis_root, "nominally_significant_haplotype_tests.csv"),
  row.names = FALSE
)
write.csv(
  overall_combined %>% filter(BH_P_within_context < 0.05),
  file.path(analysis_root, "BH_significant_within_context_tests.csv"),
  row.names = FALSE
)
summary_lines <- c(
  "PC1-PC4-adjusted candidate-gene haplotype analysis",
  paste0("Candidate gene-context records requested: ", nrow(tests)),
  paste0("Completed haplotype tests: ", nrow(overall_combined)),
  paste0("Nominal P < 0.05: ", sum(overall_combined$P < 0.05, na.rm = TRUE)),
  paste0(
    "BH-adjusted P < 0.05 within phenotype-timepoint-environment context: ",
    sum(overall_combined$BH_P_within_context < 0.05, na.rm = TRUE)
  ),
  "",
  "Haplotype effects are tested after adjustment for PC1-PC4.",
  "FVR input: rank-based inverse-normal-transformed adjusted FVR",
  "Day 28 Fe-deficiency CV input: corrected Day_28_Treatment_CV_Adjusted2.csv",
  "Day 45 Fe-deficiency CV input: corrected day_45_trd_CV_adjusted_redo.csv",
  "Haplotypes with fewer than three matched accessions were excluded."
)
writeLines(summary_lines, file.path(analysis_root, "README_results.txt"))
capture.output(sessionInfo(), file = file.path(analysis_root, "sessionInfo.txt"))
cat(paste(summary_lines, collapse = "\n"), "\n")
