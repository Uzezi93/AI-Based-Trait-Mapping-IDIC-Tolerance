#!/usr/bin/env Rscript

## Estimate SNP-based genomic heritability for the weighted CV score.
## This uses the same 372 accessions, relationship matrix, and first four
## principal components as the original heritability analysis.

suppressPackageStartupMessages({
  library(data.table)
  library(sommer)
  library(rrBLUP)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
analysis_dir <- if (length(args)) args[1] else paste0(
  "/Users/uzeziokinedo/Documents/Paper_Submissions/Plant_genome_figures/",
  "Plant_Phenome_Revision/SNP_Based_Genomic_Heritability"
)

weighted_gwas_dir <- if (length(args) >= 2L) args[2] else paste0(
  "/Users/uzeziokinedo/Documents/Paper_Submissions/Plant_genome_figures/",
  "Plant_Phenome_Revision/GWAS_Weighted_CV_Score"
)

## The original manifest provides the matching PC file for each day and
## environment. Only the CV rows are needed here.
manifest <- fread(
  file.path(analysis_dir, "analysis_input_manifest.csv"),
  data.table = FALSE
)
manifest <- manifest[manifest$trait == "CV score", ]

manifest$run <- paste0(
  "Day_", manifest$day, "_",
  ifelse(manifest$environment == "Control", "Control", "Treatment")
)

manifest$weighted_pheno_file <- file.path(
  weighted_gwas_dir,
  manifest$run,
  "clean_input",
  "pheno_clean.csv"
)

## Load the relationship matrix constructed from the complete 5,302-SNP GWAS input.
G <- readRDS(file.path(analysis_dir, "genomic_relationship_matrix.rds"))
marker_qc <- fread(
  file.path(analysis_dir, "GRM_marker_QC.csv"),
  data.table = FALSE
)
number_of_snps <- marker_qc$retained_markers[1]
if (number_of_snps != 5302L || length(attr(G, "marker_ids")) != number_of_snps) {
  stop("Build the relationship matrix from the complete 5,302-SNP GWAS input first.")
}

read_pcs <- function(file_name) {
  pcs <- fread(file_name, skip = 1, data.table = FALSE)
  names(pcs)[1] <- "id"
  pcs$id <- gsub("\\.", "-", pcs$id)
  pcs$PC1 <- as.numeric(pcs$PC1)
  pcs$PC2 <- as.numeric(pcs$PC2)
  pcs$PC3 <- as.numeric(pcs$PC3)
  pcs$PC4 <- as.numeric(pcs$PC4)
  pcs[, c("id", "PC1", "PC2", "PC3", "PC4")]
}

all_results <- vector("list", nrow(manifest))

for (i in seq_len(nrow(manifest))) {

  info <- manifest[i, ]
  message(
    "Running weighted CV score, ", info$day, " DAS, ", info$environment
  )

  phenotype <- fread(info$weighted_pheno_file, data.table = FALSE)
  names(phenotype)[1:2] <- c("id", "y")
  phenotype$id <- gsub("\\.", "-", phenotype$id)
  phenotype$y <- as.numeric(phenotype$y)

  pcs <- read_pcs(info$pca_file)
  dat <- merge(
    phenotype[, c("id", "y")],
    pcs,
    by = "id",
    all = FALSE
  )
  dat <- dat[complete.cases(dat), ]
  dat <- dat[!duplicated(dat$id), ]

  if (nrow(dat) != 372) {
    stop("Expected 372 accessions but found ", nrow(dat), " for ", info$run)
  }
  if (!all(dat$id %in% rownames(G))) {
    stop("Some accessions are missing from the relationship matrix.")
  }

  G_sub <- G[dat$id, dat$id, drop = FALSE]
  dat$id <- factor(dat$id, levels = dat$id)

  # Fit a genomic variance component using the relationship matrix and
  # include the four PCs as fixed effects.
  model <- mmer(
    fixed = y ~ PC1 + PC2 + PC3 + PC4,
    random = ~ vsr(id, Gu = G_sub),
    rcov = ~ units,
    data = dat,
    verbose = FALSE
  )

  variance_table <- summary(model)$varcomp
  genetic_row <- grep("^u:id", rownames(variance_table))
  residual_row <- grep("^units", rownames(variance_table))
  if (length(genetic_row) != 1 || length(residual_row) != 1) {
    stop("Could not identify the genetic and residual variance components.")
  }
  genetic_variance <- as.numeric(variance_table$VarComp[genetic_row])
  residual_variance <- as.numeric(variance_table$VarComp[residual_row])
  total_variance <- genetic_variance + residual_variance
  h2 <- genetic_variance / total_variance

  component_rows <- c(genetic_row, residual_row)
  variance_covariance <- as.matrix(model$sigmaSE)[
    component_rows,
    component_rows,
    drop = FALSE
  ]
  gradient <- c(
    residual_variance / total_variance^2,
    -genetic_variance / total_variance^2
  )
  h2_variance <- as.numeric(
    t(gradient) %*% variance_covariance %*% gradient
  )
  h2_se <- sqrt(max(h2_variance, 0))

  ## Check the point estimate independently with rrBLUP.
  check_model <- mixed.solve(
    y = dat$y,
    X = cbind(
      Intercept = 1,
      as.matrix(dat[, c("PC1", "PC2", "PC3", "PC4")])
    ),
    K = G_sub,
    method = "REML"
  )
  h2_check <- check_model$Vu / (check_model$Vu + check_model$Ve)

  all_results[[i]] <- data.frame(
    trait = "Weighted CV score",
    day_DAS = info$day,
    environment = info$environment,
    n = nrow(dat),
    SNPs = number_of_snps,
    genetic_variance = genetic_variance,
    genetic_variance_SE = as.numeric(variance_table$VarCompSE[genetic_row]),
    residual_variance = residual_variance,
    residual_variance_SE = as.numeric(variance_table$VarCompSE[residual_row]),
    h2_SNP = h2,
    h2_rrBLUP_check = h2_check,
    absolute_method_difference = abs(h2 - h2_check),
    h2_SE = h2_se,
    CI95_lower = max(0, h2 - 1.96 * h2_se),
    CI95_upper = min(1, h2 + 1.96 * h2_se),
    converged = model$convergence
  )
}

weighted_results <- do.call(rbind, all_results)
weighted_results <- weighted_results[
  order(
    weighted_results$day_DAS,
    match(weighted_results$environment, c("Control", "Fe-deficiency"))
  ),
]

fwrite(
  weighted_results,
  file.path(
    analysis_dir,
    "Weighted_CV_SNP_based_genomic_heritability_results.csv"
  )
)

## Put weighted and unweighted CV estimates together for a descriptive check.
unweighted_results <- fread(
  file.path(analysis_dir, "SNP_based_genomic_heritability_full_results.csv"),
  data.table = FALSE
)
unweighted_results <- unweighted_results[
  unweighted_results$trait == "CV score",
]

comparison <- merge(
  unweighted_results[, c(
    "day_DAS", "environment", "h2_SNP", "h2_SE",
    "CI95_lower", "CI95_upper"
  )],
  weighted_results[, c(
    "day_DAS", "environment", "h2_SNP", "h2_SE",
    "CI95_lower", "CI95_upper"
  )],
  by = c("day_DAS", "environment"),
  suffixes = c("_unweighted", "_weighted")
)
comparison$weighted_minus_unweighted <-
  comparison$h2_SNP_weighted - comparison$h2_SNP_unweighted

fwrite(
  comparison,
  file.path(
    analysis_dir,
    "Weighted_vs_Unweighted_CV_SNP_heritability.csv"
  )
)

## Plot the weighted CV estimates.
plot_data <- weighted_results
plot_data$day_label <- paste0(plot_data$day_DAS, " DAS")
plot_data$environment <- factor(
  plot_data$environment,
  levels = c("Control", "Fe-deficiency")
)

p <- ggplot(
  plot_data,
  aes(x = h2_SNP, y = day_label, color = environment)
) +
  geom_vline(xintercept = 0, color = "grey70", linewidth = 0.4) +
  geom_errorbar(
    aes(xmin = CI95_lower, xmax = CI95_upper),
    orientation = "y",
    width = 0.15,
    position = position_dodge(width = 0.45),
    linewidth = 0.7
  ) +
  geom_point(position = position_dodge(width = 0.45), size = 2.7) +
  scale_color_manual(
    values = c("Control" = "#4DAF4A", "Fe-deficiency" = "#E41A1C")
  ) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  labs(
    x = expression("SNP-based genomic heritability (" * h[SNP]^2 * ")"),
    y = NULL,
    color = "Environment",
    title = "Weighted CV score"
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    plot.title = element_text(face = "bold", hjust = 0.5)
  )

ggsave(
  file.path(analysis_dir, "Weighted_CV_SNP_based_genomic_heritability.png"),
  p,
  width = 5.2,
  height = 4.3,
  dpi = 600,
  bg = "white"
)

ggsave(
  file.path(analysis_dir, "Weighted_CV_SNP_based_genomic_heritability.pdf"),
  p,
  width = 5.2,
  height = 4.3,
  bg = "white"
)

print(weighted_results[, c(
  "day_DAS", "environment", "n", "h2_SNP", "h2_SE",
  "CI95_lower", "CI95_upper"
)], row.names = FALSE)
