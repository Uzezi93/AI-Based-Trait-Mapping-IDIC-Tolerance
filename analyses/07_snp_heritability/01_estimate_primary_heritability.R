#!/usr/bin/env Rscript

# Estimate SNP heritability for the block-adjusted phenotypes. Include
# PC1-PC4 as fixed effects and use the genomic relationship matrix to
# estimate how much variance is associated with additive SNP effects.

suppressPackageStartupMessages({
  library(data.table)
  library(sommer)
  library(ggplot2)
})

## Folder containing this script and the saved relationship matrix.
args <- commandArgs(trailingOnly = TRUE)
analysis_dir <- if (length(args)) args[1] else "/Users/uzeziokinedo/Documents/Paper_Submissions/Plant_genome_figures/Plant_Phenome_Revision/SNP_Based_Genomic_Heritability"

## The manifest lists the phenotype and PCA files for every analysis.
input_table <- fread(
  file.path(analysis_dir, "analysis_input_manifest.csv"),
  data.table = FALSE
)

# Build the GRM from the original GWAS marker file if no valid cache exists.
grm_path <- file.path(analysis_dir, "genomic_relationship_matrix.rds")
G <- if (file.exists(grm_path)) readRDS(grm_path) else NULL
if (length(attr(G, "marker_ids")) != 5302L ||
    !identical(attr(G, "marker_md5"), unname(tools::md5sum(input_table$marker_file[1])))) {
  script_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  builder <- file.path(dirname(script_file), "build_gwas_relationship_matrix.R")
  status <- system2("Rscript", shQuote(c(builder, input_table$marker_file[1], analysis_dir)))
  if (status != 0L) stop("The GWAS relationship matrix could not be built.")
  G <- readRDS(grm_path)
}
number_of_snps <- length(attr(G, "marker_ids"))

## Function for reading the first four PCs from a GAPIT PCA file.
read_pcs <- function(file_name) {
  pcs <- fread(file_name, skip = 1, data.table = FALSE)
  names(pcs)[1] <- "id"

  pcs$PC1 <- as.numeric(pcs$PC1)
  pcs$PC2 <- as.numeric(pcs$PC2)
  pcs$PC3 <- as.numeric(pcs$PC3)
  pcs$PC4 <- as.numeric(pcs$PC4)

  pcs[, c("id", "PC1", "PC2", "PC3", "PC4")]
}

## Store the result from each phenotype, day, and environment.
all_results <- list()

for (i in seq_len(nrow(input_table))) {

  info <- input_table[i, ]

  message(
    "Running ", info$trait, ", ", info$day, " DAS, ", info$environment
  )

  ## Read the adjusted phenotype values.
  phenotype <- fread(info$pheno_file, data.table = FALSE)
  names(phenotype)[1:2] <- c("id", "y")
  ## Some corrected phenotype files use periods instead of hyphens in IDs.
  phenotype$id <- gsub("\\.", "-", phenotype$id)
  phenotype$y <- as.numeric(phenotype$y)

  ## Read the genetic PCs and combine them with the phenotype.
  pcs <- read_pcs(info$pca_file)
  dat <- merge(
    phenotype[, c("id", "y")],
    pcs,
    by = "id",
    all = FALSE
  )

  ## Remove incomplete or duplicated accessions.
  dat <- dat[complete.cases(dat), ]
  dat <- dat[!duplicated(dat$id), ]

  ## Make sure every accession is present in the relationship matrix.
  if (!all(dat$id %in% rownames(G))) {
    stop("Some accessions are missing from the relationship matrix.")
  }

  ## Put G in the same accession order as the phenotype data.
  G_sub <- G[dat$id, dat$id, drop = FALSE]
  dat$id <- factor(dat$id, levels = dat$id)

  ## Fit the genomic mixed model using REML.
  model <- mmer(
    fixed = y ~ PC1 + PC2 + PC3 + PC4,
    random = ~ vsr(id, Gu = G_sub),
    rcov = ~ units,
    data = dat,
    verbose = FALSE
  )

  ## Extract the genetic and residual variance.
  variance_table <- summary(model)$varcomp
  genetic_row <- grep("^u:id", rownames(variance_table))
  residual_row <- grep("^units", rownames(variance_table))
  if (length(genetic_row) != 1 || length(residual_row) != 1) {
    stop("Could not identify the genetic and residual variance components.")
  }
  genetic_variance <- as.numeric(variance_table$VarComp[genetic_row])
  residual_variance <- as.numeric(variance_table$VarComp[residual_row])
  total_variance <- genetic_variance + residual_variance

  ## Calculate SNP-based genomic heritability.
  h2 <- genetic_variance / total_variance

  ## Calculate the standard error of h2 with the delta method.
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

  ## Calculate a 95% confidence interval and keep it between 0 and 1.
  lower_ci <- max(0, h2 - 1.96 * h2_se)
  upper_ci <- min(1, h2 + 1.96 * h2_se)

  all_results[[i]] <- data.frame(
    trait = info$trait,
    day_DAS = info$day,
    environment = info$environment,
    n = nrow(dat),
    SNPs = number_of_snps,
    genetic_variance = genetic_variance,
    genetic_variance_SE = as.numeric(variance_table$VarCompSE[genetic_row]),
    residual_variance = residual_variance,
    residual_variance_SE = as.numeric(variance_table$VarCompSE[residual_row]),
    h2_SNP = h2,
    h2_SE = h2_se,
    CI95_lower = lower_ci,
    CI95_upper = upper_ci
  )
}

## Combine and arrange all results.
results <- do.call(rbind, all_results)

trait_order <- c("CV score", "FVR", "Chlorophyll content")
environment_order <- c("Control", "Fe-deficiency")

results <- results[
  order(
    match(results$trait, trait_order),
    results$day_DAS,
    match(results$environment, environment_order)
  ),
]

## Save the complete results.
fwrite(
  results,
  file.path(analysis_dir, "SNP_based_genomic_heritability_full_results.csv")
)

## Make a shorter supplementary table.
supplementary_table <- results[, c(
  "trait", "day_DAS", "environment", "n", "SNPs",
  "h2_SNP", "h2_SE", "CI95_lower", "CI95_upper"
)]

supplementary_table$estimate_SE <- sprintf(
  "%.3f (%.3f)",
  supplementary_table$h2_SNP,
  supplementary_table$h2_SE
)

supplementary_table$CI95 <- sprintf(
  "%.3f-%.3f",
  supplementary_table$CI95_lower,
  supplementary_table$CI95_upper
)

fwrite(
  supplementary_table,
  file.path(analysis_dir, "Supplementary_Table_SNP_heritability.csv")
)

## Plot the heritability estimates and their 95% confidence intervals.
plot_data <- results
plot_data$day_label <- paste0(plot_data$day_DAS, " DAS")
plot_data$trait <- factor(plot_data$trait, levels = trait_order)
plot_data$environment <- factor(
  plot_data$environment,
  levels = environment_order
)

heritability_plot <- ggplot(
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
  geom_point(
    position = position_dodge(width = 0.45),
    size = 2.7
  ) +
  facet_wrap(~ trait, nrow = 1) +
  scale_color_manual(
    values = c("Control" = "#4DAF4A", "Fe-deficiency" = "#E41A1C")
  ) +
  scale_x_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2)
  ) +
  labs(
    x = expression("SNP-based genomic heritability (" * h[SNP]^2 * ")"),
    y = NULL,
    color = "Environment"
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    legend.position = "bottom"
  )

ggsave(
  file.path(analysis_dir, "SNP_based_genomic_heritability.png"),
  heritability_plot,
  width = 10,
  height = 4.3,
  dpi = 600,
  bg = "white"
)

ggsave(
  file.path(analysis_dir, "SNP_based_genomic_heritability.pdf"),
  heritability_plot,
  width = 10,
  height = 4.3,
  bg = "white"
)

capture.output(
  sessionInfo(),
  file = file.path(analysis_dir, "sessionInfo.txt")
)

message("Finished. Results were saved in: ", analysis_dir)

print(
  supplementary_table[, c(
    "trait", "day_DAS", "environment", "n", "estimate_SE", "CI95"
  )],
  row.names = FALSE
)
