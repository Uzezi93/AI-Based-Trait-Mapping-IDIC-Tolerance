#!/usr/bin/env Rscript

# Subpopulation distribution of favorable haplotypes from the new PC1-PC4-
# adjusted analysis. The current functional-haplotype tables contain the 372
# matched study accessions, so this script analyzes the study panel only.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(ggplot2)
  library(colorspace)
})

analysis_root <- Sys.getenv(
  "HAP_ANALYSIS_ROOT",
  unset = paste0(
    Sys.getenv("HOME"),
    "/Documents/Paper_Submissions/Plant_genome_figures/",
    "Plant_Phenome_Revision/haplotype_analysis_pop_structure/",
    "All_Methods_25kb_PC_Adjusted_Haplotype_Analysis"
  )
)
output_dir <- file.path(analysis_root, "haplotype_distribution_analysis")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

subpopulation_file <- Sys.getenv(
  "HAP_SUBPOPULATION_FILE",
  unset = file.path(analysis_root, "study_panel_subpopulation_map.csv")
)
overall_file <- file.path(analysis_root, "all_overall_haplotype_tests.csv")
means_file <- file.path(analysis_root, "all_adjusted_haplotype_means.csv")

required <- c(subpopulation_file, overall_file, means_file)
if (any(!file.exists(required))) {
  stop("Missing required input file(s):\n", paste(required[!file.exists(required)], collapse = "\n"))
}

clean_id <- function(x) toupper(gsub("[^A-Za-z0-9]", "", as.character(x)))

subpopulation_order <- c(
  "aro", "trop", "ind1A", "indx", "aus", "ind1B",
  "ind3", "ind2", "admix", "subtrop", "temp", "japx"
)
subpopulation_colors <- setNames(
  qualitative_hcl(length(subpopulation_order), palette = "Dark 3"),
  subpopulation_order
)

subpopulation_map <- read.csv(
  subpopulation_file, check.names = TRUE, stringsAsFactors = FALSE
) %>%
  transmute(
    Accession_key = clean_id(ASSAY.ID),
    Subpopulation = as.character(SUBPOPULATION)
  ) %>%
  filter(Accession_key != "", !is.na(Subpopulation), Subpopulation != "") %>%
  distinct(Accession_key, .keep_all = TRUE)

overall <- read.csv(overall_file, check.names = FALSE)
means <- read.csv(means_file, check.names = FALSE)

# Exclude genes whose annotation consists exclusively of hypothetical
# protein/gene descriptions. The exclusion table is produced by
# filter_hypothetical_haplotype_results.py.
exclusion_file <- file.path(analysis_root, "hypothetical_gene_exclusions.csv")
if (!file.exists(exclusion_file)) stop("Missing annotation-exclusion table: ", exclusion_file)
exclusion_table <- read.csv(exclusion_file, check.names = FALSE)
excluded_genes <- unique(c(
  exclusion_table$analysis_ID,
  exclusion_table$RAP_ID,
  exclusion_table$MSU_ID
))
excluded_genes <- excluded_genes[!is.na(excluded_genes) & excluded_genes != ""]

# Only gene contexts surviving BH correction within the corresponding
# phenotype/time/environment context enter the distribution analysis.
significant <- overall %>%
  filter(BH_P_within_context < 0.05) %>%
  mutate(
    Trait = recode(
      phenotyping_method,
      CV = "CV score", FVR = "FVR", CC = "Chlorophyll content"
    ),
    Gene_label = ifelse(is.na(MSU_ID) | MSU_ID == "", analysis_ID, MSU_ID),
    Day_condition = paste0(day_DAS, " DAS, ", environment)
  ) %>%
  filter(
    !analysis_ID %in% excluded_genes,
    !coalesce(MSU_ID, "") %in% excluded_genes
  ) %>%
  arrange(day_DAS, environment, phenotyping_method, analysis_ID)

best_means <- means %>%
  filter(is_best_adjusted_mean) %>%
  dplyr::select(
    context_ID, analysis_ID, Best_haplotype = Hap_label,
    Best_adjusted_mean = emmean, Best_SE = SE, Best_Tukey_group = Tukey_group
  )

significant <- significant %>%
  left_join(best_means, by = c("context_ID", "analysis_ID"))

read_one_context <- function(context_ID, analysis_ID, Gene_label, Trait,
                             day_DAS, environment, Day_condition,
                             Best_haplotype, Best_adjusted_mean, Best_SE,
                             Best_Tukey_group, P, BH_P_within_context) {
  f <- file.path(
    analysis_root, "results", context_ID, analysis_ID, "analysis_accessions.csv"
  )
  if (!file.exists(f)) stop("Missing analysis accession file: ", f)

  read.csv(f, check.names = FALSE) %>%
    transmute(
      Accession,
      Accession_key = clean_id(Accession),
      Haplotype = as.character(Hap_label),
      context_ID, analysis_ID, Gene_label, Trait,
      Day_DAS = day_DAS,
      Environment = environment,
      Day_condition,
      Best_haplotype,
      Best_adjusted_mean,
      Best_SE,
      Best_Tukey_group,
      Haplotype_P = P,
      BH_FDR_within_context = BH_P_within_context,
      Is_best = Haplotype == Best_haplotype
    ) %>%
    left_join(subpopulation_map, by = "Accession_key") %>%
    distinct(context_ID, analysis_ID, Accession, .keep_all = TRUE)
}

haplotype_data <- pmap_dfr(
  significant %>%
    dplyr::select(
      context_ID, analysis_ID, Gene_label, Trait, day_DAS, environment,
      Day_condition, Best_haplotype, Best_adjusted_mean, Best_SE,
      Best_Tukey_group, P, BH_P_within_context
    ),
  read_one_context
)

join_diagnostics <- haplotype_data %>%
  group_by(context_ID, analysis_ID, Gene_label) %>%
  summarise(
    N_accessions = n_distinct(Accession),
    N_with_subpopulation = n_distinct(Accession[!is.na(Subpopulation)]),
    N_missing_subpopulation = n_distinct(Accession[is.na(Subpopulation)]),
    .groups = "drop"
  )

write.csv(
  join_diagnostics,
  file.path(output_dir, "subpopulation_join_diagnostics.csv"),
  row.names = FALSE
)

haplotype_data <- haplotype_data %>%
  filter(!is.na(Subpopulation)) %>%
  mutate(Subpopulation = factor(Subpopulation, levels = subpopulation_order))

write.csv(
  haplotype_data,
  file.path(output_dir, "study_panel_haplotype_accessions_with_subpopulations.csv"),
  row.names = FALSE
)

all_haplotype_counts <- haplotype_data %>%
  count(
    context_ID, analysis_ID, Gene_label, Trait, Day_DAS, Environment,
    Haplotype, Subpopulation, name = "N"
  ) %>%
  group_by(context_ID, analysis_ID, Haplotype) %>%
  mutate(
    Haplotype_total = sum(N),
    Proportion_of_haplotype = N / Haplotype_total
  ) %>%
  ungroup()

write.csv(
  all_haplotype_counts,
  file.path(output_dir, "all_haplotype_subpopulation_counts.csv"),
  row.names = FALSE
)

best_distribution <- haplotype_data %>%
  filter(Is_best) %>%
  count(
    context_ID, analysis_ID, Gene_label, Trait, Day_DAS, Environment,
    Day_condition, Best_haplotype, Subpopulation, name = "N"
  ) %>%
  group_by(context_ID, analysis_ID) %>%
  mutate(
    N_best_total = sum(N),
    Proportion = N / N_best_total,
    Plot_label = paste0(Gene_label, ": ", Best_haplotype, " (n = ", N_best_total, ")")
  ) %>%
  ungroup()

write.csv(
  best_distribution,
  file.path(output_dir, "BH_favorable_haplotype_subpopulation_distribution.csv"),
  row.names = FALSE
)

# For each subpopulation, compare the fraction with the selected haplotype
# with the fraction in the rest of the study panel. The one-sided test
# checks for enrichment.
test_one_context <- function(x) {
  best_haplotype <- unique(x$Best_haplotype)
  overall_frequency <- mean(x$Is_best)

  map_dfr(subpopulation_order, function(pop) {
    in_pop <- x$Subpopulation == pop
    a <- sum(in_pop & x$Is_best)
    b <- sum(in_pop & !x$Is_best)
    c <- sum(!in_pop & x$Is_best)
    d <- sum(!in_pop & !x$Is_best)
    n_pop <- a + b

    ft <- if (n_pop > 0 && (c + d) > 0) {
      fisher.test(matrix(c(a, b, c, d), nrow = 2, byrow = TRUE), alternative = "greater")
    } else NULL

    tibble(
      context_ID = unique(x$context_ID),
      analysis_ID = unique(x$analysis_ID),
      Gene_label = unique(x$Gene_label),
      Trait = unique(x$Trait),
      Day_DAS = unique(x$Day_DAS),
      Environment = unique(x$Environment),
      Best_haplotype = best_haplotype,
      Subpopulation = pop,
      N_subpopulation = n_pop,
      N_best = a,
      Observed_frequency = ifelse(n_pop > 0, a / n_pop, NA_real_),
      Expected_frequency = overall_frequency,
      Observed_expected_ratio = ifelse(overall_frequency > 0 && n_pop > 0, (a / n_pop) / overall_frequency, NA_real_),
      Odds_ratio = if (is.null(ft)) NA_real_ else unname(ft$estimate),
      P_value = if (is.null(ft)) NA_real_ else ft$p.value
    )
  })
}

enrichment <- haplotype_data %>%
  group_split(context_ID, analysis_ID) %>%
  map_dfr(test_one_context) %>%
  group_by(context_ID, analysis_ID) %>%
  mutate(P_adjusted_within_context = p.adjust(P_value, method = "BH")) %>%
  ungroup() %>%
  mutate(
    Significant_within_context = !is.na(P_adjusted_within_context) & P_adjusted_within_context < 0.05,
    Significance = case_when(
      P_adjusted_within_context < 0.001 ~ "***",
      P_adjusted_within_context < 0.01 ~ "**",
      P_adjusted_within_context < 0.05 ~ "*",
      TRUE ~ ""
    )
  )

write.csv(
  enrichment,
  file.path(output_dir, "BH_favorable_haplotype_subpopulation_enrichment_tests.csv"),
  row.names = FALSE
)
write.csv(
  enrichment %>% filter(Significant_within_context),
  file.path(output_dir, "significant_enrichments_within_gene_context.csv"),
  row.names = FALSE
)
distribution_order <- best_distribution %>%
  distinct(Day_DAS, Environment, Trait, Gene_label, Plot_label) %>%
  arrange(Day_DAS, Environment, Trait, Gene_label) %>%
  pull(Plot_label)

distribution_plot <- best_distribution %>%
  mutate(Plot_label = factor(Plot_label, levels = rev(distribution_order))) %>%
  ggplot(aes(Proportion, Plot_label, fill = Subpopulation)) +
  geom_col(width = 0.72) +
  facet_wrap(vars(Day_condition, Trait), ncol = 2, scales = "free_y") +
  scale_x_continuous(labels = scales::percent, breaks = seq(0, 1, 0.25), expand = c(0, 0)) +
  scale_fill_manual(values = subpopulation_colors, drop = FALSE, name = "Subpopulation") +
  labs(x = "Distribution of favorable-haplotype carriers", y = NULL) +
  theme_bw(base_size = 12) +
  theme(
    strip.text = element_text(face = "bold"),
    axis.text.y = element_text(size = 8.5, colour = "black"),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "bottom"
  )

heatmap_data <- enrichment %>%
  mutate(
    Subpopulation = factor(Subpopulation, levels = subpopulation_order),
    Context = paste0(Gene_label, ": ", Best_haplotype, "\n", Day_DAS, " DAS, ", Environment, ", ", Trait),
    Context = factor(Context, levels = rev(unique(Context))),
    Log2_enrichment = ifelse(
      is.na(Observed_expected_ratio) | Observed_expected_ratio <= 0,
      NA_real_, log2(Observed_expected_ratio)
    ),
    Count_label = ifelse(N_subpopulation > 0, paste0(N_best, "/", N_subpopulation, Significance), "")
  )

enrichment_plot <- ggplot(
  heatmap_data,
  aes(Subpopulation, Context, fill = Log2_enrichment)
) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = Count_label), size = 3) +
  scale_fill_gradient2(
    low = "#3B6FB6", mid = "white", high = "#C43C39",
    midpoint = 0, na.value = "grey92",
    name = expression(log[2](Observed/Expected))
  ) +
  labs(x = "Rice subpopulation", y = NULL) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.text.y = element_text(size = 8.5, colour = "black"),
    panel.grid = element_blank(),
    legend.position = "bottom"
  )

save_plot <- function(plot, stem, width, height) {
  ggsave(file.path(output_dir, paste0(stem, ".png")), plot, width = width, height = height, dpi = 400)
  ggsave(file.path(output_dir, paste0(stem, ".pdf")), plot, width = width, height = height)
  ggsave(
    file.path(output_dir, paste0(stem, ".tiff")), plot,
    width = width, height = height, units = "in", dpi = 300, compression = "lzw"
  )
}

save_plot(distribution_plot, "BH_favorable_haplotype_subpopulation_distribution", 14, 10)
save_plot(enrichment_plot, "BH_favorable_haplotype_subpopulation_enrichment", 14, 8)

if (requireNamespace("openxlsx", quietly = TRUE)) {
  openxlsx::write.xlsx(
    list(
      Favorable_distribution = best_distribution,
      Enrichment_tests = enrichment,
      All_haplotype_counts = all_haplotype_counts,
      Join_diagnostics = join_diagnostics
    ),
    file.path(output_dir, "BH_haplotype_distribution_tables.xlsx"),
    overwrite = TRUE
  )
}

summary_lines <- c(
  "BH-significant favorable-haplotype distribution analysis",
  paste0("Exclusively hypothetical genes excluded: ", nrow(exclusion_table)),
  paste0("Gene contexts analyzed: ", nrow(significant)),
  paste0("Study accessions represented across contexts: ", n_distinct(haplotype_data$Accession)),
  paste0("Accessions missing subpopulation assignments: ", sum(join_diagnostics$N_missing_subpopulation)),
  paste0("Within-gene-context BH-significant enrichment tests: ", sum(enrichment$Significant_within_context, na.rm = TRUE)),
  "",
  "These outputs describe the 372-accession study panel.",
  "The corresponding full-3K distributions are stored in the full_3K_haplotype_distribution subfolder."
)
writeLines(summary_lines, file.path(output_dir, "README_results.txt"))
cat(paste(summary_lines, collapse = "\n"), "\n")
