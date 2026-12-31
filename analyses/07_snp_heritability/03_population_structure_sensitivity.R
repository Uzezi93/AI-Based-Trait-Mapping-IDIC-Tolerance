#!/usr/bin/env Rscript

## SNP heritability with and without PC1-PC4

suppressPackageStartupMessages({
  library(data.table)
  library(sommer)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 0L && length(args) != 2L) {
  stop("Usage: Rscript 03_population_structure_sensitivity.R <analysis directory> <weighted GWAS directory>")
}
if (length(args) == 2L) {
  analysis_folder <- args[1]
  weighted_folder <- args[2]
} else {
  revision_folder <- path.expand(
    "~/Documents/Paper_Submissions/Plant_genome_figures/Plant_Phenome_Revision"
  )
  analysis_folder <- file.path(revision_folder, "SNP_Based_Genomic_Heritability")
  weighted_folder <- file.path(revision_folder, "GWAS_Weighted_CV_Score")
}

## Read the phenotype file list
input_files <- fread(
  file.path(analysis_folder, "analysis_input_manifest.csv"),
  data.table = FALSE
)

## Add the adjusted weighted CV files
weighted_files <- input_files[input_files$trait == "CV score", ]
weighted_files$trait <- "Weighted CV score"
weighted_run <- paste0(
  "Day_", weighted_files$day, "_",
  ifelse(weighted_files$environment == "Control", "Control", "Treatment")
)
weighted_files$pheno_file <- file.path(
  weighted_folder, weighted_run, "clean_input", "pheno_clean.csv"
)
input_files <- rbind(input_files, weighted_files)

## Relationship matrix from the complete 5,302-SNP GWAS input
G_all <- readRDS(file.path(
  analysis_folder,
  "genomic_relationship_matrix.rds"
))
if (length(attr(G_all, "marker_ids")) != 5302L) {
  stop("Build the relationship matrix from all 5,302 GWAS SNPs before fitting the models.")
}


# R can turn hyphens in marker-file column names into periods. Apply the
# same convention to the GRM, PCA and phenotype IDs before matching.
rownames(G_all) <- colnames(G_all) <- gsub("\\.", "-", rownames(G_all))
stopifnot(nrow(G_all) == 372L, !anyDuplicated(rownames(G_all)))

## Read the first four PCs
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


## Restricted log likelihood for a possible heritability value
make_reml_function <- function(y, X, G) {
  G_eigen <- eigen(G, symmetric = TRUE)
  eigenvalues <- G_eigen$values
  y_rotated <- as.numeric(crossprod(G_eigen$vectors, y))
  X_rotated <- crossprod(G_eigen$vectors, X)
  n <- length(y)
  p <- ncol(X)

  function(h2) {
    if (h2 < 0 || h2 >= 1) return(-Inf)

    weights <- (1 - h2) + h2 * eigenvalues
    if (any(weights <= 0)) return(-Inf)

    XtVinvX <- crossprod(X_rotated, X_rotated / weights)
    XtVinvy <- crossprod(X_rotated, y_rotated / weights)
    beta <- tryCatch(solve(XtVinvX, XtVinvy), error = function(e) NULL)
    if (is.null(beta)) return(-Inf)

    residuals <- as.numeric(y_rotated - X_rotated %*% beta)
    residual_sum <- sum(residuals^2 / weights)
    logdet_X <- as.numeric(determinant(
      XtVinvX,
      logarithm = TRUE
    )$modulus)

    -0.5 * (
      (n - p) * (log(2 * pi) + 1 + log(residual_sum / (n - p))) +
      sum(log(weights)) +
      logdet_X
    )
  }
}


## Profile estimate, confidence interval, and boundary-corrected LRT
# Profile the REML likelihood over possible heritabilities. The likelihood
# ratio test accounts for zero genomic variance being on the boundary.
profile_heritability <- function(y, X, G) {
  reml <- make_reml_function(y, X, G)
  highest_value <- 0.999999

  best_fit <- optimize(
    function(h2) -reml(h2),
    c(0, highest_value),
    tol = 1e-10
  )
  h2 <- best_fit$minimum
  if (h2 < 1e-7) h2 <- 0

  full_loglik <- reml(h2)
  null_loglik <- reml(0)
  lrt <- max(0, 2 * (full_loglik - null_loglik))

  ## The variance is tested at zero, which is a boundary.
  if (lrt < 1e-10) {
    lrt_p <- 1
  } else {
    lrt_p <- 0.5 * pchisq(lrt, 1, lower.tail = FALSE)
  }

  ## Find the limits where the profile drops by 1.92 units.
  target <- full_loglik - qchisq(0.95, 1) / 2
  root_function <- function(value) reml(value) - target

  if (h2 == 0 || root_function(0) >= 0) {
    lower <- 0
  } else {
    lower <- uniroot(root_function, c(0, h2))$root
  }

  if (root_function(highest_value) >= 0) {
    upper <- 1
  } else {
    upper <- uniroot(root_function, c(h2, highest_value))$root
  }

  data.frame(
    h2_profile = h2,
    profile_CI95_lower = lower,
    profile_CI95_upper = upper,
    restricted_logLik_full = full_loglik,
    restricted_logLik_null = null_loglik,
    LRT = lrt,
    LRT_mixture_p = lrt_p
  )
}


## Fit one model
fit_one_model <- function(data, G, include_pcs) {
  if (include_pcs) {
    fixed_model <- y ~ PC1 + PC2 + PC3 + PC4
    model_name <- "PC1-PC4 adjusted"
  } else {
    fixed_model <- y ~ 1
    model_name <- "No PC adjustment"
  }

  fit <- mmer(
    fixed = fixed_model,
    random = ~ vsr(id, Gu = G),
    rcov = ~ units,
    data = data,
    verbose = FALSE
  )

  ## Find the components by name, not by row number.
  variance_table <- summary(fit)$varcomp
  genetic_row <- grep("^u:id", rownames(variance_table))
  residual_row <- grep("^units", rownames(variance_table))

  if (length(genetic_row) != 1 || length(residual_row) != 1) {
    stop("Could not find the genetic and residual variance components.")
  }

  genetic_variance <- variance_table$VarComp[genetic_row]
  residual_variance <- variance_table$VarComp[residual_row]
  h2_sommer <- genetic_variance / (genetic_variance + residual_variance)

  ## Keep the old delta-method SE for reference only.
  rows <- c(genetic_row, residual_row)
  variance_covariance <- as.matrix(fit$sigmaSE)[rows, rows, drop = FALSE]
  gradient <- c(
    residual_variance / (genetic_variance + residual_variance)^2,
    -genetic_variance / (genetic_variance + residual_variance)^2
  )
  h2_se <- sqrt(max(
    as.numeric(t(gradient) %*% variance_covariance %*% gradient),
    0
  ))

  X <- model.matrix(fixed_model, data)
  profile_results <- profile_heritability(data$y, X, G)

  data.frame(
    population_structure_model = model_name,
    genetic_variance = genetic_variance,
    residual_variance = residual_variance,
    h2_sommer = h2_sommer,
    h2_delta_SE = h2_se,
    profile_results,
    absolute_profile_sommer_difference = abs(
      profile_results$h2_profile - h2_sommer
    ),
    converged = isTRUE(fit$convergence)
  )
}


## Run all phenotypes
all_results <- list()
result_number <- 0

for (i in seq_len(nrow(input_files))) {
  current_input <- input_files[i, ]

  message(
    "Running ", current_input$trait, ", ", current_input$day,
    " DAS, ", current_input$environment
  )

  phenotype <- fread(current_input$pheno_file, data.table = FALSE)
  names(phenotype)[1:2] <- c("id", "y")
  phenotype$id <- gsub("\\.", "-", phenotype$id)
  phenotype$y <- as.numeric(phenotype$y)

  pcs <- read_pcs(current_input$pca_file)
  data <- merge(phenotype[, c("id", "y")], pcs, by = "id")
  data <- data[complete.cases(data), ]
  data <- data[!duplicated(data$id), ]

  if (nrow(data) != 372L || !setequal(data$id, rownames(G_all))) {
    stop("The phenotype, PC and GRM inputs must match the same 372 accessions.")
  }

  G <- G_all[data$id, data$id, drop = FALSE]
  data$id <- factor(data$id, levels = data$id)

  for (include_pcs in c(TRUE, FALSE)) {
    model_results <- fit_one_model(data, G, include_pcs)
    result_number <- result_number + 1

    all_results[[result_number]] <- cbind(
      data.frame(
        trait = current_input$trait,
        day_DAS = current_input$day,
        environment = current_input$environment,
        n = nrow(data)
      ),
      model_results
    )
  }
}


## Combine and arrange results
results <- rbindlist(all_results, fill = TRUE)
results[, LRT_BH_p := p.adjust(LRT_mixture_p, "BH"),
        by = population_structure_model]

trait_levels <- c(
  "CV score", "Weighted CV score", "FVR", "Chlorophyll content"
)
results$trait_order <- match(results$trait, trait_levels)
results$environment_order <- match(
  results$environment, c("Control", "Fe-deficiency")
)
results$model_order <- match(
  results$population_structure_model,
  c("PC1-PC4 adjusted", "No PC adjustment")
)

setorder(results, trait_order, day_DAS, environment_order, model_order)
results[, c("trait_order", "environment_order", "model_order") := NULL]


## Save full and supplementary tables
fwrite(
  results,
  file.path(
    analysis_folder,
    "SNP_heritability_PC_adjusted_vs_unadjusted_profile_LRT.csv"
  )
)

supplementary_table <- results[
  trait != "Weighted CV score",
  .(
    trait, day_DAS, environment, population_structure_model, n,
    h2_profile, profile_CI95_lower, profile_CI95_upper,
    LRT, LRT_mixture_p, LRT_BH_p
  )
]

fwrite(
  supplementary_table,
  file.path(
    analysis_folder,
    "Supplementary_Table_Profile_Heritability_and_LRT.csv"
  )
)


## Plot the adjusted and unadjusted estimates
plot_data <- copy(results)
plot_data$day_label <- paste0(plot_data$day_DAS, " DAS")
plot_data$trait <- factor(plot_data$trait, levels = trait_levels)
plot_data$population_structure_model <- factor(
  plot_data$population_structure_model,
  levels = c("PC1-PC4 adjusted", "No PC adjustment")
)

heritability_plot <- ggplot(
  plot_data,
  aes(x = h2_profile, y = day_label, color = population_structure_model)
) +
  geom_vline(xintercept = 0, color = "grey70", linewidth = 0.4) +
  geom_errorbar(
    aes(xmin = profile_CI95_lower, xmax = profile_CI95_upper),
    orientation = "y",
    width = 0.12,
    linewidth = 0.65,
    position = position_dodge(width = 0.45)
  ) +
  geom_point(size = 2.5, position = position_dodge(width = 0.45)) +
  facet_grid(environment ~ trait) +
  scale_color_manual(values = c(
    "PC1-PC4 adjusted" = "#377EB8",
    "No PC adjustment" = "#984EA3"
  )) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  labs(
    x = expression("SNP-based genomic heritability (" * h[SNP]^2 * ")"),
    y = NULL,
    color = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    legend.position = "bottom"
  )

ggsave(
  file.path(
    analysis_folder,
    "S9_Fig.png"
  ),
  heritability_plot,
  width = 12,
  height = 7,
  dpi = 600,
  bg = "white"
)

ggsave(
  file.path(
    analysis_folder,
    "S9_Fig.pdf"
  ),
  heritability_plot,
  width = 12,
  height = 7,
  bg = "white"
)


## Make a separate figure for the models without population-structure control
no_pc_data <- results[
  population_structure_model == "No PC adjustment" &
    trait != "Weighted CV score"
]

no_pc_data$day_label <- factor(
  paste0(no_pc_data$day_DAS, " DAS"),
  levels = c("15 DAS", "28 DAS", "45 DAS")
)
no_pc_data$trait <- factor(
  no_pc_data$trait,
  levels = c("CV score", "FVR", "Chlorophyll content")
)
no_pc_data$environment <- factor(
  no_pc_data$environment,
  levels = c("Control", "Fe-deficiency")
)

no_pc_plot <- ggplot(
  no_pc_data,
  aes(x = h2_profile, y = day_label, color = environment)
) +
  geom_vline(xintercept = 0, color = "grey70", linewidth = 0.4) +
  geom_errorbar(
    aes(xmin = profile_CI95_lower, xmax = profile_CI95_upper),
    orientation = "y",
    width = 0.15,
    linewidth = 0.7,
    position = position_dodge(width = 0.45)
  ) +
  geom_point(
    size = 2.7,
    position = position_dodge(width = 0.45)
  ) +
  facet_wrap(~ trait, nrow = 1) +
  scale_color_manual(values = c(
    "Control" = "#4DAF4A",
    "Fe-deficiency" = "#E41A1C"
  )) +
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
  file.path(
    analysis_folder,
    "SNP_heritability_without_population_structure.png"
  ),
  no_pc_plot,
  width = 10,
  height = 4.3,
  dpi = 600,
  bg = "white"
)

ggsave(
  file.path(
    analysis_folder,
    "SNP_heritability_without_population_structure.pdf"
  ),
  no_pc_plot,
  width = 10,
  height = 4.3,
  bg = "white"
)

## Plot the primary estimates for Figure 5A.
primary_data <- results[
  population_structure_model == "PC1-PC4 adjusted" &
    trait != "Weighted CV score"
]

primary_data$day_label <- factor(
  paste0(primary_data$day_DAS, " DAS"),
  levels = c("15 DAS", "28 DAS", "45 DAS")
)
primary_data$trait <- factor(
  primary_data$trait,
  levels = c("CV score", "FVR", "Chlorophyll content")
)
primary_data$environment <- factor(
  primary_data$environment,
  levels = c("Control", "Fe-deficiency")
)

primary_plot <- ggplot(
  primary_data,
  aes(x = h2_profile, y = day_label, color = environment)
) +
  geom_vline(xintercept = 0, color = "grey70", linewidth = 0.4) +
  geom_errorbar(
    aes(xmin = profile_CI95_lower, xmax = profile_CI95_upper),
    orientation = "y",
    width = 0.15,
    linewidth = 0.7,
    position = position_dodge(width = 0.45)
  ) +
  geom_point(
    size = 2.7,
    position = position_dodge(width = 0.45)
  ) +
  facet_wrap(~ trait, nrow = 1) +
  scale_color_manual(values = c(
    "Control" = "#4DAF4A",
    "Fe-deficiency" = "#E41A1C"
  )) +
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
  file.path(
    analysis_folder,
    "SNP_heritability_PC_adjusted_profile_CI.png"
  ),
  primary_plot,
  width = 10,
  height = 4.3,
  dpi = 600,
  bg = "white"
)

ggsave(
  file.path(
    analysis_folder,
    "SNP_heritability_PC_adjusted_profile_CI.pdf"
  ),
  primary_plot,
  width = 10,
  height = 4.3,
  bg = "white"
)

capture.output(
  sessionInfo(),
  file = file.path(analysis_folder, "sessionInfo_profile_LRT.txt")
)

message("Finished. Results were saved in: ", analysis_folder)
