#!/usr/bin/env Rscript

# Usage: Rscript 05_test_haplotypes_with_kinship.R <PC haplotype analysis directory> <GRM RDS> <output directory>
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Supply the PC haplotype analysis directory, 5,302-SNP GRM RDS, and output directory.")
}
analysis_dir <- args[1]
G <- readRDS(args[2])
output_dir <- args[3]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
if (length(attr(G, "marker_ids")) != 5302L) stop("Expected the full 5,302-SNP GRM.")

normalize_id <- function(x) gsub("[^[:alnum:]]", "", x)
rownames(G) <- colnames(G) <- normalize_id(rownames(G))
stopifnot(!anyDuplicated(rownames(G)))

# Estimate the genomic variance fraction by REML in the PC-only model.
# Hold this covariance fixed for the nested generalized least-squares test.
fit_null_kinship <- function(y, X, eigenvalues) {
  residual_df <- length(y) - ncol(X)
  log_reml <- function(h) {
    variance <- (1 - h) + h * eigenvalues
    w <- 1 / sqrt(variance)
    fit <- lm.fit(X * w, y * w)
    if (fit$rank != ncol(X)) stop("The PC-only design matrix is rank deficient.")
    log_design_determinant <- 2 * sum(log(abs(diag(qr.R(fit$qr)))))
    residual_ss <- sum(fit$residuals^2)
    -0.5 * (residual_df * log(residual_ss / residual_df) +
              sum(log(variance)) + log_design_determinant)
  }

  upper <- 1 - 1e-8
  best <- optimize(log_reml, interval = c(0, upper), maximum = TRUE, tol = 1e-8)
  candidates <- c(0, best$maximum, upper)
  candidates[which.max(vapply(candidates, log_reml, numeric(1)))]
}

tests <- read.csv(file.path(analysis_dir, "all_overall_haplotype_tests.csv"))
pairwise <- list()
result <- vector("list", nrow(tests))
for (i in seq_len(nrow(tests))) {
  test <- tests[i, ]
  accessions <- read.csv(file.path(
    analysis_dir, "results", test$context_ID, test$analysis_ID, "analysis_accessions.csv"
  ))
  ids <- normalize_id(accessions$Accession)
  if (nrow(accessions) != test$n || anyDuplicated(ids) || any(!ids %in% rownames(G))) {
    stop("The GRM and PC-only fit do not contain the same accessions for ", test$analysis_ID)
  }
  accessions$Haplotype <- factor(accessions$Haplotype)
  null_formula <- Phenotype ~ PC1 + PC2 + PC3 + PC4
  full_formula <- Phenotype ~ Haplotype + PC1 + PC2 + PC3 + PC4
  primary_p <- anova(lm(null_formula, accessions), lm(full_formula, accessions))$'Pr(>F)'[2]
  if (!isTRUE(all.equal(primary_p, test$P, tolerance = 1e-9))) {
    stop("Failed to reproduce the PC-only test for ", test$analysis_ID)
  }

  eig <- eigen(G[ids, ids], symmetric = TRUE)
  if (min(eig$values) < -1e-8) stop("The genomic relationship matrix is not positive semidefinite.")
  eigenvalues <- pmax(eig$values, 0)
  y <- drop(crossprod(eig$vectors, accessions$Phenotype))
  null_design <- model.matrix(null_formula, accessions)
  full_design <- model.matrix(full_formula, accessions)
  null_rotated <- crossprod(eig$vectors, null_design)
  full_rotated <- crossprod(eig$vectors, full_design)
  h <- fit_null_kinship(y, null_rotated, eigenvalues)
  w <- 1 / sqrt((1 - h) + h * eigenvalues)
  null_fit <- lm.fit(null_rotated * w, y * w)
  full_weighted <- full_rotated * w
  full_fit <- lm.fit(full_weighted, y * w)
  df <- full_fit$rank - null_fit$rank
  residual_df <- length(y) - full_fit$rank
  full_ss <- sum(full_fit$residuals^2)
  null_ss <- sum(null_fit$residuals^2)
  residual_ms <- full_ss / residual_df
  F <- max(0, (null_ss - full_ss) / df / residual_ms)
  p <- pf(F, df, residual_df, lower.tail = FALSE)
  if (h == 0 && !isTRUE(all.equal(p, primary_p, tolerance = 1e-9))) {
    stop("The kinship test at zero genomic variance differs from the PC-only fit.")
  }

  result[[i]] <- data.frame(
    test[, c("context_ID", "phenotyping_method", "day_DAS", "environment",
             "analysis_ID", "MSU_ID", "RAP_ID", "n", "retained_haplotypes")],
    PC_only_P = primary_p,
    PC_only_BH_P = test$BH_P_within_context,
    kinship_F = F,
    numerator_df = df,
    residual_df = residual_df,
    kinship_P = p,
    null_genomic_variance_fraction = h
  )

  if (test$context_ID == "Day_15_Control_CV" &&
      test$analysis_ID %in% c("LOC_Os02g55870", "LOC_Os02g55890")) {
    reference_grid <- emmeans::qdrg(
      formula = full_formula, data = accessions, coef = full_fit$coefficients,
      vcov = solve(crossprod(full_weighted)) * residual_ms, df = residual_df
    )
    comparisons <- as.data.frame(pairs(emmeans::emmeans(reference_grid, ~ Haplotype),
                                       adjust = "tukey"))
    pairwise[[test$analysis_ID]] <- data.frame(
      analysis_ID = test$analysis_ID, context_ID = test$context_ID, comparisons
    )
  }
}

result <- do.call(rbind, result)
result$kinship_BH_P <- ave(result$kinship_P, result$context_ID, FUN = p.adjust, method = "BH")
write.csv(result, file.path(output_dir, "PC_and_kinship_haplotype_tests.csv"), row.names = FALSE)
write.csv(do.call(rbind, pairwise), file.path(output_dir, "Figure_8_kinship_pairwise_comparisons.csv"),
          row.names = FALSE)
message("Compared ", nrow(result), " gene-context tests with and without kinship.")
