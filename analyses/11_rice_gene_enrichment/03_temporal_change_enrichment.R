#!/usr/bin/env Rscript

# Rice-specific enrichment for genes near temporal change-score MTAs.

suppressPackageStartupMessages({
  library(gprofiler2)
  library(tidyverse)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  stop("Usage: Rscript run_temporal_change_rice_enrichment.R <gene_sets.csv> <output_dir>")
}

input_file <- normalizePath(args[1])
output_dir <- args[2]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(output_dir, "tables_by_gene_set"), showWarnings = FALSE)

genes_long <- readr::read_csv(input_file, show_col_types = FALSE) %>%
  transmute(
    score_type = as.character(score_type),
    gene_set = as.character(gene_set),
    interval = as.character(interval),
    environment = as.character(environment),
    RAP_gene_ID = str_trim(as.character(RAP_gene_ID))
  ) %>%
  filter(!is.na(RAP_gene_ID), RAP_gene_ID != "") %>%
  distinct()

all_ids <- sort(unique(genes_long$RAP_gene_ID))
cat("Mapping", length(all_ids), "unique RAP gene IDs...\n")

mapping <- gconvert(
  query = all_ids,
  organism = "osativa",
  target = "ENSG",
  mthreshold = Inf,
  filter_na = FALSE
) %>%
  as_tibble()

readr::write_csv(mapping, file.path(output_dir, "rice_gene_ID_mapping.csv"))

mapped_ids <- mapping %>%
  filter(!is.na(target), target != "", target != "N/A") %>%
  distinct(input) %>%
  pull(input)

mapping_qc <- genes_long %>%
  mutate(mapped = RAP_gene_ID %in% mapped_ids) %>%
  group_by(score_type, gene_set, interval, environment) %>%
  summarise(
    input_genes = n(),
    mapped_genes = sum(mapped),
    unmapped_genes = sum(!mapped),
    mapping_percent = round(100 * mapped_genes / input_genes, 1),
    .groups = "drop"
  )

readr::write_csv(mapping_qc, file.path(output_dir, "Temporal_change_gene_mapping_QC.csv"))
readr::write_csv(
  genes_long %>% filter(!RAP_gene_ID %in% mapped_ids),
  file.path(output_dir, "unmapped_RAP_gene_IDs.csv")
)

set_metadata <- genes_long %>%
  distinct(score_type, gene_set, interval, environment)

# Keep each score, interval, and environment separate so terms for one
# chlorosis change are tied to the GWAS for that change.
run_one_set <- function(score_type, gene_set, interval, environment) {
  genes <- genes_long %>%
    filter(.data$gene_set == .env$gene_set) %>%
    pull(RAP_gene_ID) %>%
    unique() %>%
    intersect(mapped_ids)

  cat("Running", gene_set, "with", length(genes), "mapped genes...\n")
  if (length(genes) < 2) return(tibble())

  result <- tryCatch(
    gost(
      query = genes,
      organism = "osativa",
      ordered_query = FALSE,
      significant = TRUE,
      user_threshold = 0.05,
      correction_method = "g_SCS",
      domain_scope = "annotated",
      sources = c("GO:BP", "GO:MF", "GO:CC", "KEGG"),
      evcodes = TRUE
    ),
    error = function(error) {
      warning(gene_set, ": ", conditionMessage(error))
      NULL
    }
  )

  if (is.null(result) || is.null(result$result) || nrow(result$result) == 0) {
    return(tibble())
  }

  result$result %>%
    as_tibble() %>%
    mutate(
      score_type = score_type,
      gene_set = gene_set,
      interval = interval,
      environment = environment,
      organism = "osativa",
      correction_method = "g_SCS",
      tested_background = "all annotated Oryza sativa genes",
      .before = 1
    )
}

results <- pmap_dfr(set_metadata, run_one_set)
readr::write_csv(results, file.path(output_dir, "Temporal_change_rice_enrichment_all.csv"))

walk(set_metadata$gene_set, function(set_name) {
  set_result <- results %>% filter(gene_set == set_name)
  output_file <- file.path(
    output_dir, "tables_by_gene_set", paste0(set_name, "_rice_enrichment.csv")
  )
  if (nrow(set_result) == 0) {
    readr::write_csv(
      tibble(note = "No GO or KEGG terms were significant at g:SCS-adjusted P < 0.05"),
      output_file
    )
  } else {
    readr::write_csv(set_result, output_file)
  }
})

summary <- mapping_qc %>%
  left_join(
    results %>%
      group_by(score_type, gene_set, interval, environment) %>%
      summarise(
        significant_terms = n(),
        top_adjusted_P = min(p_value),
        top_terms = paste(head(term_name[order(p_value)], 5), collapse = "; "),
        .groups = "drop"
      ),
    by = c("score_type", "gene_set", "interval", "environment")
  ) %>%
  mutate(
    significant_terms = replace_na(significant_terms, 0L),
    top_adjusted_P = replace_na(top_adjusted_P, NA_real_),
    top_terms = replace_na(top_terms, "No significant GO or KEGG terms")
  )

readr::write_csv(summary, file.path(output_dir, "Temporal_change_enrichment_summary.csv"))

if (nrow(results) > 0) {
  # Show only unweighted CV in the manuscript figure. Save enrichment
  # results by gene set regardless of which score is plotted.
  plot_data <- results %>%
    filter(score_type == "Unweighted CV change") %>%
    group_by(gene_set) %>%
    arrange(p_value, desc(intersection_size), .by_group = TRUE) %>%
    slice_head(n = 5) %>%
    ungroup() %>%
    mutate(
      display_set = paste(interval, environment, score_type, sep = " | "),
      term_label = str_wrap(term_name, 45),
      minus_log10_adjusted_P = -log10(p_value)
    )

  enrichment_plot <- ggplot(
    plot_data,
    aes(minus_log10_adjusted_P, reorder(term_label, minus_log10_adjusted_P),
        size = intersection_size, color = source)
  ) +
    geom_point(alpha = 0.85) +
    facet_wrap(~display_set, scales = "free_y", ncol = 2) +
    labs(
      x = expression(-log[10]("g:SCS-adjusted " * italic(P))),
      y = NULL,
      size = "Genes",
      color = "Source"
    ) +
    theme_bw(base_size = 11) +
    theme(
      panel.grid.minor = element_blank(),
      strip.text = element_text(face = "bold"),
      legend.position = "bottom"
    )

  ggsave(
    file.path(output_dir, "S26_Fig_Temporal_change_rice_enrichment_unweighted.png"),
    enrichment_plot, width = 14, height = 4 + 3 * ceiling(n_distinct(plot_data$display_set) / 2),
    dpi = 300, bg = "white", limitsize = FALSE
  )
}

writeLines(
  c(
    "Rice enrichment of temporal change-score candidate genes",
    "Candidate genes: within +/-250 kb of MTAs supported by at least two GWAS models",
    "Organism: Oryza sativa Japonica Group (g:Profiler code osativa)",
    "Sources: GO:BP, GO:MF, GO:CC, KEGG",
    "Background: all annotated Oryza sativa genes",
    "Correction: g:SCS; adjusted P < 0.05"
  ),
  file.path(output_dir, "README_enrichment.txt")
)

cat("Analysis complete. Results:", output_dir, "\n")
