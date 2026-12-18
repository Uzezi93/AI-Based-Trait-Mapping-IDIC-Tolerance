#!/usr/bin/env Rscript

# Compare SNP heritability between CV and each other phenotyping method.
# Fit genomic and residual covariance jointly and use a Wald test for the
# difference in heritability.

suppressPackageStartupMessages({
  library(data.table)
  library(sommer)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
parent_dir <- if (length(args)) args[1] else "/Users/uzeziokinedo/Documents/Paper_Submissions/Plant_genome_figures/Plant_Phenome_Revision/SNP_Based_Genomic_Heritability"
output_dir <- file.path(parent_dir, "Phenotyping_Method_Heritability_Comparison")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

manifest <- fread(
  file.path(parent_dir, "analysis_input_manifest.csv"),
  data.table = FALSE
)

G <- readRDS(file.path(parent_dir, "genomic_relationship_matrix.rds"))
if (length(attr(G, "marker_ids")) != 5302L) {
  stop("Build the relationship matrix from the complete 5,302-SNP GWAS input first.")
}

## Comparisons available within the Fe-deficiency environment.
comparison_table <- data.frame(
  day_DAS = c(15, 28, 45, 28, 45),
  other_method = c("FVR", "FVR", "FVR",
                   "Chlorophyll content", "Chlorophyll content"),
  stringsAsFactors = FALSE
)

read_phenotype <- function(trait_name, day_value) {

  row <- manifest[
    manifest$trait == trait_name &
    manifest$day == day_value &
    manifest$environment == "Fe-deficiency",
  ]

  if (nrow(row) != 1) {
    stop("Expected one phenotype file for ", trait_name,
         " at ", day_value, " DAS.")
  }

  phenotype <- fread(row$pheno_file, data.table = FALSE)
  names(phenotype)[1:2] <- c("id", "value")
  phenotype$id <- gsub("\\.", "-", phenotype$id)
  phenotype$value <- as.numeric(phenotype$value)

  phenotype[, c("id", "value")]
}

read_pcs <- function(day_value) {

  row <- manifest[
    manifest$trait == "CV score" &
    manifest$day == day_value &
    manifest$environment == "Fe-deficiency",
  ]

  pcs <- fread(row$pca_file[1], skip = 1, data.table = FALSE)
  names(pcs)[1] <- "id"

  for (pc in paste0("PC", 1:4)) {
    pcs[[pc]] <- as.numeric(pcs[[pc]])
  }

  pcs[, c("id", "PC1", "PC2", "PC3", "PC4")]
}

all_results <- list()

# Fit both phenotypes on the same accessions so the test of their
# heritability difference can use the covariance between estimates.
for (i in seq_len(nrow(comparison_table))) {

  day_value <- comparison_table$day_DAS[i]
  other_name <- comparison_table$other_method[i]

  message(
    "Comparing CV score with ", other_name,
    " at ", day_value, " DAS"
  )

  cv <- read_phenotype("CV score", day_value)
  other <- read_phenotype(other_name, day_value)
  pcs <- read_pcs(day_value)

  names(cv)[2] <- "CV"
  names(other)[2] <- "Other"

  dat <- Reduce(
    function(x, y) merge(x, y, by = "id", all = FALSE),
    list(cv, other, pcs)
  )

  dat <- dat[complete.cases(dat), ]
  dat <- dat[!duplicated(dat$id), ]
  dat <- dat[dat$id %in% rownames(G), ]

  ## Scaling does not change heritability, but it helps the bivariate
  ## model handle measurements that use different numerical scales.
  dat$CV <- as.numeric(scale(dat$CV))
  dat$Other <- as.numeric(scale(dat$Other))

  G_sub <- G[dat$id, dat$id, drop = FALSE]
  dat$id <- factor(dat$id, levels = dat$id)

  ## CV and FVR can support an unstructured genomic covariance matrix.
  ## Chlorophyll genomic variance is on the zero boundary, so its genomic
  ## covariance with CV cannot be estimated reliably. For that comparison,
  ## separate genomic variances are fitted and genomic covariance is fixed
  ## at zero. Residual covariance is estimated in every model.
  if (other_name == "Chlorophyll content") {

    genomic_structure <- "Diagonal genomic; unstructured residual"

    model <- mmer(
      cbind(CV, Other) ~ PC1 + PC2 + PC3 + PC4,
      random = ~ vsr(id, Gu = G_sub, Gtc = diag(2)),
      rcov = ~ vsr(units, Gtc = unsm(2)),
      data = dat,
      nIters = 50,
      dateWarning = FALSE,
      verbose = FALSE
    )

    ## Order: genomic CV, genomic other, residual CV,
    ## residual covariance, residual other.
    variance_components <- as.numeric(model$sigmaVector)
    genomic_cv <- variance_components[1]
    genomic_other <- variance_components[2]
    residual_cv <- variance_components[3]
    residual_other <- variance_components[5]

  } else {

    genomic_structure <- "Unstructured genomic and residual"

    model <- mmer(
      cbind(CV, Other) ~ PC1 + PC2 + PC3 + PC4,
      random = ~ vsr(id, Gu = G_sub, Gtc = unsm(2)),
      rcov = ~ vsr(units, Gtc = unsm(2)),
      data = dat,
      nIters = 50,
      dateWarning = FALSE,
      verbose = FALSE
    )

    ## Order: genomic CV, genomic covariance, genomic other,
    ## residual CV, residual covariance, residual other.
    variance_components <- as.numeric(model$sigmaVector)
    genomic_cv <- variance_components[1]
    genomic_other <- variance_components[3]
    residual_cv <- variance_components[4]
    residual_other <- variance_components[6]
  }

  h2_cv <- genomic_cv / (genomic_cv + residual_cv)
  h2_other <- genomic_other / (genomic_other + residual_other)
  difference <- h2_cv - h2_other

  ## Delta-method standard error for h2_CV - h2_other.
  total_cv <- genomic_cv + residual_cv
  total_other <- genomic_other + residual_other

  if (other_name == "Chlorophyll content") {
    gradient <- c(
      residual_cv / total_cv^2,
      -residual_other / total_other^2,
      -genomic_cv / total_cv^2,
      0,
      genomic_other / total_other^2
    )
  } else {
    gradient <- c(
      residual_cv / total_cv^2,
      0,
      -residual_other / total_other^2,
      -genomic_cv / total_cv^2,
      0,
      genomic_other / total_other^2
    )
  }

  variance_difference <- as.numeric(
    t(gradient) %*% as.matrix(model$sigmaSE) %*% gradient
  )

  se_difference <- sqrt(max(variance_difference, 0))
  wald_z <- difference / se_difference
  p_value <- 2 * pnorm(-abs(wald_z))

  if (other_name == "Chlorophyll content" ||
      genomic_cv <= 1e-8 || genomic_other <= 1e-8) {
    genetic_correlation <- NA_real_
  } else {
    genomic_covariance <- variance_components[2]
    genetic_correlation <- genomic_covariance /
      sqrt(genomic_cv * genomic_other)
  }

  all_results[[i]] <- data.frame(
    day_DAS = day_value,
    environment = "Fe-deficiency",
    comparison = paste("CV score vs", other_name),
    other_method = other_name,
    n_paired_accessions = nrow(dat),
    h2_CV = h2_cv,
    h2_other = h2_other,
    difference_CV_minus_other = difference,
    difference_SE = se_difference,
    Wald_z = wald_z,
    p_value = p_value,
    genetic_correlation = genetic_correlation,
    covariance_structure = genomic_structure,
    convergence = model$convergence,
    stringsAsFactors = FALSE
  )
}

results <- do.call(rbind, all_results)
results$BH_adjusted_p <- p.adjust(results$p_value, method = "BH")

fwrite(
  results,
  file.path(output_dir, "SNP_heritability_method_comparisons.csv")
)

## Long table for a simple comparison figure.
plot_data <- rbind(
  data.frame(
    day_DAS = results$day_DAS,
    other_method = results$other_method,
    method = "CV score",
    h2 = results$h2_CV
  ),
  data.frame(
    day_DAS = results$day_DAS,
    other_method = results$other_method,
    method = results$other_method,
    h2 = results$h2_other
  )
)

plot_data$comparison_group <- ifelse(
  plot_data$other_method == "FVR",
  "CV score compared with FVR",
  "CV score compared with chlorophyll content"
)

plot_data$day_label <- paste0(plot_data$day_DAS, " DAS")

p_labels <- results
p_labels$comparison_group <- ifelse(
  p_labels$other_method == "FVR",
  "CV score compared with FVR",
  "CV score compared with chlorophyll content"
)
p_labels$day_label <- paste0(p_labels$day_DAS, " DAS")
p_labels$label <- paste0(
  "Wald P = ",
  ifelse(p_labels$p_value < 0.001, "< 0.001",
         sprintf("%.3f", p_labels$p_value))
)
p_labels$label_y <- pmax(p_labels$h2_CV, p_labels$h2_other) + 0.045

comparison_plot <- ggplot(
  plot_data,
  aes(x = day_label, y = h2, color = method, group = method)
) +
  geom_point(size = 3, position = position_dodge(width = 0.35)) +
  geom_text(
    data = p_labels,
    aes(x = day_label, y = label_y, label = label),
    inherit.aes = FALSE,
    color = "black",
    size = 3.5
  ) +
  facet_wrap(~ comparison_group, scales = "free_x") +
  scale_color_manual(
    values = c(
      "CV score" = "#7B3294",
      "FVR" = "#008837",
      "Chlorophyll content" = "#0571B0"
    )
  ) +
  scale_y_continuous(
    limits = c(0, max(p_labels$label_y) + 0.05),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    x = NULL,
    y = expression("Joint-model SNP heritability (" * h[SNP]^2 * ")"),
    color = "Phenotyping method"
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    legend.position = "bottom"
  )

ggsave(
  file.path(output_dir, "SNP_heritability_method_comparisons.png"),
  comparison_plot,
  width = 9,
  height = 4.8,
  dpi = 600,
  bg = "white"
)

ggsave(
  file.path(output_dir, "SNP_heritability_method_comparisons.pdf"),
  comparison_plot,
  width = 9,
  height = 4.8,
  bg = "white"
)

capture.output(
  sessionInfo(),
  file = file.path(output_dir, "sessionInfo.txt")
)

print(results, row.names = FALSE)
message("Finished. Results saved in: ", output_dir)
