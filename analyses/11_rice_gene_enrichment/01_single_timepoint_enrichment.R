#!/usr/bin/env Rscript

# Gene enrichment of the S5 candidate-gene sets in rice
# Candidate genes are within +/-250 kb of MTAs supported by >=2 GWAS models.

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(grid)
})

script_arg <- commandArgs(trailingOnly = FALSE)
script_file <- sub("^--file=", "", script_arg[grep("^--file=", script_arg)])
script_dir <- if (length(script_file) == 1) dirname(normalizePath(script_file)) else getwd()

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 2L && args[1] == "--plot-only") {
  source(file.path(script_dir, "04_plot_enrichment.R"))
  plot_enrichment(readr::read_csv(args[2], show_col_types = FALSE), getwd())
  quit(save = "no")
}
library(gprofiler2)
library(ComplexHeatmap)
library(circlize)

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
  stop("These expected S5 gene sets are missing: ", paste(missing_sets, collapse = ", "))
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

source(file.path(script_dir, "04_plot_enrichment.R"))
plot_enrichment(all_results, output_dir)

# Gene overlap among the same six S5 sets.
combination_matrix <- make_comb_mat(gene_sets)
upset_plot <- UpSet(
  combination_matrix,
  set_order = gene_set_order,
  comb_order = order(comb_size(combination_matrix), decreasing = TRUE),
  top_annotation = upset_top_annotation(combination_matrix, add_numbers = TRUE),
  right_annotation = upset_right_annotation(combination_matrix, add_numbers = TRUE),
  column_title = "Overlap among S5 rice candidate-gene sets"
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

save_upset(file.path(output_dir, "Gene_set_overlap_UpSet.png"), "png")
save_upset(file.path(output_dir, "Gene_set_overlap_UpSet.pdf"), "pdf")
save_upset(file.path(output_dir, "Gene_set_overlap_UpSet.tiff"), "tiff")

summary_lines <- c(
  "Rice enrichment analysis of S5 candidate-gene sets",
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
