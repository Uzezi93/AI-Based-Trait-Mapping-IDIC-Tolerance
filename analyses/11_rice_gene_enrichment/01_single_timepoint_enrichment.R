#!/usr/bin/env Rscript

# Gene enrichment of the S7 candidate-gene sets in rice
# Candidate genes are within +/-250 kb of MTAs supported by >=2 GWAS models.

suppressPackageStartupMessages({
  library(gprofiler2)
  library(tidyverse)
  library(patchwork)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
})

script_arg <- commandArgs(trailingOnly = FALSE)
script_file <- sub("^--file=", "", script_arg[grep("^--file=", script_arg)])
script_dir <- if (length(script_file) == 1) dirname(normalizePath(script_file)) else getwd()

input_file <- file.path(script_dir, "S7_gene_sets_long.csv")
output_dir <- file.path(script_dir, "results")
table_dir <- file.path(output_dir, "tables_by_gene_set")

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(table_dir, showWarnings = FALSE, recursive = TRUE)

if (!file.exists(input_file)) {
  stop("Input file was not found: ", input_file)
}

# g:Profiler's official code for Oryza sativa Japonica Group is "osativa".
rice_organism <- "osativa"
sources_to_test <- c("GO:BP", "GO:MF", "GO:CC", "KEGG")

genes_long <- readr::read_csv(input_file, show_col_types = FALSE) %>%
  transmute(
    gene_set = as.character(gene_set),
    RAP_gene_ID = str_trim(as.character(RAP_gene_ID))
  ) %>%
  filter(!is.na(RAP_gene_ID), RAP_gene_ID != "") %>%
  distinct(gene_set, RAP_gene_ID)

gene_set_order <- c(
  "Day15_Control", "Day15_Fe_deficiency",
  "Day28_Control", "Day28_Fe_deficiency",
  "Day45_Control", "Day45_Fe_deficiency"
)

missing_sets <- setdiff(gene_set_order, unique(genes_long$gene_set))
if (length(missing_sets) > 0) {
  stop("These expected S7 gene sets are missing: ", paste(missing_sets, collapse = ", "))
}

genes_long <- genes_long %>%
  mutate(gene_set = factor(gene_set, levels = gene_set_order)) %>%
  arrange(gene_set, RAP_gene_ID)

gene_sets <- split(genes_long$RAP_gene_ID, genes_long$gene_set)
gene_sets <- gene_sets[gene_set_order]

cat("Mapping", length(unique(genes_long$RAP_gene_ID)), "unique RAP gene IDs to rice genes...\n")

mapping <- gconvert(
  query = unique(genes_long$RAP_gene_ID),
  organism = rice_organism,
  target = "ENSG",
  mthreshold = Inf,
  filter_na = FALSE
) %>%
  as_tibble()

readr::write_csv(mapping, file.path(output_dir, "rice_gene_ID_mapping.csv"))

mapped_inputs <- mapping %>%
  filter(!is.na(target), target != "N/A", target != "") %>%
  distinct(input) %>%
  pull(input)

mapping_qc <- genes_long %>%
  mutate(mapped = RAP_gene_ID %in% mapped_inputs) %>%
  group_by(gene_set) %>%
  summarise(
    input_genes = n(),
    mapped_genes = sum(mapped),
    unmapped_genes = sum(!mapped),
    mapping_percent = round(100 * mapped_genes / input_genes, 1),
    .groups = "drop"
  )

readr::write_csv(mapping_qc, file.path(output_dir, "rice_gene_mapping_QC_by_set.csv"))

unmapped <- genes_long %>% filter(!RAP_gene_ID %in% mapped_inputs)
readr::write_csv(unmapped, file.path(output_dir, "unmapped_RAP_gene_IDs.csv"))

# Test each day-and-environment gene list on its own against annotated
# rice genes. The gene lists combine the phenotyping methods.
run_enrichment <- function(gene_ids, set_name) {
  valid_ids <- intersect(unique(gene_ids), mapped_inputs)

  cat("Running", set_name, "with", length(valid_ids), "mapped genes...\n")

  result <- gost(
    query = valid_ids,
    organism = rice_organism,
    ordered_query = FALSE,
    significant = TRUE,
    user_threshold = 0.05,
    correction_method = "g_SCS",
    domain_scope = "annotated",
    sources = sources_to_test,
    evcodes = TRUE
  )

  if (is.null(result$result) || nrow(result$result) == 0) {
    return(tibble())
  }

  result$result %>%
    as_tibble() %>%
    mutate(
      gene_set = set_name,
      organism = rice_organism,
      correction_method = "g_SCS",
      tested_background = "all annotated Oryza sativa genes",
      .before = 1
    )
}

enrichment_results <- purrr::imap(gene_sets, run_enrichment)

purrr::iwalk(enrichment_results, function(result, set_name) {
  output_file <- file.path(table_dir, paste0(set_name, "_rice_enrichment.csv"))
  if (nrow(result) == 0) {
    readr::write_csv(
      tibble(note = "No GO or KEGG terms were significant at g:SCS-adjusted P < 0.05"),
      output_file
    )
  } else {
    readr::write_csv(result, output_file)
  }
})

all_results <- bind_rows(enrichment_results)
readr::write_csv(all_results, file.path(output_dir, "Rice_enrichment_all_S7_gene_sets.csv"))

term_summary <- tibble(gene_set = gene_set_order) %>%
  left_join(
    all_results %>%
      count(gene_set, source, name = "significant_terms") %>%
      tidyr::pivot_wider(
        names_from = source,
        values_from = significant_terms,
        values_fill = 0
      ),
    by = "gene_set"
  ) %>%
  mutate(across(-gene_set, ~replace_na(.x, 0))) %>%
  left_join(
    all_results %>% count(gene_set, name = "all_significant_terms"),
    by = "gene_set"
  ) %>%
  mutate(all_significant_terms = replace_na(all_significant_terms, 0))

readr::write_csv(term_summary, file.path(output_dir, "significant_term_counts_by_set.csv"))

pretty_set_names <- c(
  Day15_Control = "15 DAS, Control",
  Day15_Fe_deficiency = "15 DAS, Fe-deficiency",
  Day28_Control = "28 DAS, Control",
  Day28_Fe_deficiency = "28 DAS, Fe-deficiency",
  Day45_Control = "45 DAS, Control",
  Day45_Fe_deficiency = "45 DAS, Fe-deficiency"
)

maximum_intersection_size <- if (nrow(all_results) == 0) 1 else max(all_results$intersection_size)

make_enrichment_plot <- function(result, set_name, top_n = 10) {
  title_text <- unname(pretty_set_names[set_name])

  if (nrow(result) == 0) {
    return(
      ggplot() +
        annotate("text", x = 0.5, y = 0.5,
                 label = "No significant GO or KEGG terms",
                 size = 4.5) +
        xlim(0, 1) + ylim(0, 1) +
        labs(title = title_text) +
        theme_void(base_size = 13) +
        theme(plot.title = element_text(face = "bold", hjust = 0.5))
    )
  }

  plot_data <- result %>%
    arrange(p_value, desc(intersection_size)) %>%
    slice_head(n = top_n) %>%
    mutate(
      term_label = str_wrap(term_name, width = 43),
      term_label = factor(term_label, levels = rev(unique(term_label))),
      minus_log10_adjusted_p = -log10(p_value)
    )

  ggplot(
    plot_data,
    aes(
      x = minus_log10_adjusted_p,
      y = term_label,
      size = intersection_size,
      color = source
    )
  ) +
    geom_point(alpha = 0.85) +
    scale_color_manual(
      values = c("GO:BP" = "#1b9e77", "GO:MF" = "#7570b3",
                 "GO:CC" = "#d95f02", "KEGG" = "#e7298a"),
      limits = c("GO:BP", "GO:MF", "GO:CC", "KEGG"),
      drop = FALSE
    ) +
    scale_size_continuous(
      range = c(2.5, 8),
      limits = c(1, maximum_intersection_size),
      breaks = c(2, 4, 8, 16)
    ) +
    labs(
      title = title_text,
      x = expression(-log[10]("g:SCS-adjusted " * italic(P))),
      y = NULL,
      color = "Source",
      size = "Genes"
    ) +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
      axis.text.y = element_text(size = 9),
      legend.position = "bottom",
      panel.grid.minor = element_blank()
    )
}

plots <- purrr::imap(enrichment_results, make_enrichment_plot)
combined_plot <- wrap_plots(plots, ncol = 2, guides = "collect") +
  plot_annotation(
    title = "Functional enrichment of rice candidate-gene sets",
    subtitle = "Top significant GO and KEGG terms; g:SCS-adjusted P < 0.05"
  ) &
  theme(legend.position = "bottom")

ggsave(
  file.path(output_dir, "Rice_enrichment_all_panels.png"),
  combined_plot, width = 16, height = 20, dpi = 300, bg = "white"
)
ggsave(
  file.path(output_dir, "Rice_enrichment_all_panels.pdf"),
  combined_plot, width = 16, height = 20, device = "pdf"
)
ggsave(
  file.path(output_dir, "Rice_enrichment_all_panels.tiff"),
  combined_plot, width = 16, height = 20, dpi = 300,
  compression = "lzw", bg = "white"
)

# Gene overlap among the same six S7 sets.
combination_matrix <- make_comb_mat(gene_sets)
upset_plot <- UpSet(
  combination_matrix,
  set_order = gene_set_order,
  comb_order = order(comb_size(combination_matrix), decreasing = TRUE),
  top_annotation = upset_top_annotation(combination_matrix, add_numbers = TRUE),
  right_annotation = upset_right_annotation(combination_matrix, add_numbers = TRUE),
  column_title = "Overlap among S7 rice candidate-gene sets"
)

save_upset <- function(filename, device = c("png", "pdf", "tiff")) {
  device <- match.arg(device)
  if (device == "png") png(filename, width = 4200, height = 2600, res = 300)
  if (device == "pdf") pdf(filename, width = 14, height = 8.7)
  if (device == "tiff") tiff(filename, width = 4200, height = 2600,
                              res = 300, compression = "lzw")
  draw(upset_plot)
  dev.off()
}

save_upset(file.path(output_dir, "S7_gene_set_overlap_UpSet.png"), "png")
save_upset(file.path(output_dir, "S7_gene_set_overlap_UpSet.pdf"), "pdf")
save_upset(file.path(output_dir, "S7_gene_set_overlap_UpSet.tiff"), "tiff")

summary_lines <- c(
  "Rice enrichment analysis of S7 candidate-gene sets",
  paste0("Organism code: ", rice_organism, " (Oryza sativa Japonica Group)"),
  paste0("Sources: ", paste(sources_to_test, collapse = ", ")),
  "Multiple-testing correction: g:SCS",
  "Significance threshold: adjusted P < 0.05",
  "Background: all annotated Oryza sativa genes in g:Profiler",
  "",
  capture.output(print(mapping_qc, n = Inf)),
  "",
  capture.output(print(term_summary, n = Inf))
)
writeLines(summary_lines, file.path(output_dir, "analysis_summary.txt"))

cat("\nAnalysis complete. Outputs are in:\n", output_dir, "\n", sep = "")
