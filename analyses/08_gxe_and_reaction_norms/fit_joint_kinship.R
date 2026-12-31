# Two-environment REML/GLS with kinship and paired residual covariance.
G <- readRDS(Sys.getenv("IDIC_GRM_RDS", unset = file.path(
  Sys.getenv("IDIC_ANALYSIS_ROOT", unset = getwd()),
  "SNP_Based_Genomic_Heritability/genomic_relationship_matrix.rds"
)))
rownames(G) <- colnames(G) <- normalize_id(rownames(G))
stopifnot(nrow(G) == 372L, length(attr(G, "marker_ids")) == 5302L,
          !anyDuplicated(rownames(G)))

# Each pair of environments has a positive-definite 2 x 2 covariance matrix.
covariance_matrix <- function(parameters) {
  lower <- matrix(c(exp(parameters[1]), parameters[2], 0, exp(parameters[3])), 2, 2)
  tcrossprod(lower)
}

# Rotating by the kinship eigenvectors leaves one covariance block per
# eigenvalue. Apply its inverse Cholesky factor to both the design and response.
whiten <- function(parameters, eigenvalues, design, phenotypes) {
  genomic <- covariance_matrix(parameters[1:3])
  residual <- covariance_matrix(parameters[4:6])
  control_var <- genomic[1, 1] * eigenvalues + residual[1, 1]
  fe_var <- genomic[2, 2] * eigenvalues + residual[2, 2]
  covariance <- genomic[1, 2] * eigenvalues + residual[1, 2]
  control_sd <- sqrt(control_var)
  cross <- covariance / control_sd
  fe_sd <- sqrt(pmax(fe_var - covariance^2 / control_var, .Machine$double.eps))

  zeros <- matrix(0, nrow(design), ncol(design))
  model <- rbind(
    cbind(design / control_sd, zeros),
    cbind(-design * (cross / (control_sd * fe_sd)), design / fe_sd)
  )
  response <- c(phenotypes[, 1] / control_sd,
                (phenotypes[, 2] - cross * phenotypes[, 1] / control_sd) / fe_sd)
  list(model = model, response = response,
       logdet = 2 * sum(log(control_sd) + log(fe_sd)))
}

# Reuse the null fit only when the paired accessions and phenotypes match.
kin_cache <- new.env(parent = emptyenv())
kinship_test <- function(wide) {
  ids <- wide$IID
  phenotypes <- cbind(wide$Value_z_Control, wide$Value_z_Fe)
  null_design <- model.matrix(~ PC1 + PC2 + PC3 + PC4, wide)
  design <- cbind(null_design, Genotype = wide$Genotype)
  cache_key <- digest::digest(list(ids, phenotypes, null_design), algo = "xxhash64")

  if (!exists(cache_key, kin_cache, inherits = FALSE)) {
    kinship <- eigen(G[ids, ids], symmetric = TRUE)
    eigenvalues <- pmax(kinship$values, 0)
    rotated_y <- crossprod(kinship$vectors, phenotypes)
    rotated_design <- crossprod(kinship$vectors, null_design)

    # Minimize the restricted negative log-likelihood up to a constant.
    loss <- function(parameters) {
      data <- whiten(parameters, eigenvalues, rotated_design, rotated_y)
      fit <- lm.fit(data$model, data$response)
      if (fit$rank < ncol(data$model)) return(1e30)
      data$logdet + 2 * sum(log(abs(diag(qr.R(fit$qr))))) + sum(fit$residuals^2)
    }
    start <- c(log(0.3), 0, log(0.3), log(0.9), cov(phenotypes)[1, 2], log(0.7))
    fit <- optim(start, loss, method = "L-BFGS-B",
                 lower = c(-12, -3, -12, -6, -3, -6),
                 upper = c(2, 3, 2, 2, 3, 2),
                 control = list(maxit = 400, factr = 1e5))
    if (fit$convergence != 0L) stop("Joint null fit did not converge: ", fit$message)
    kin_cache[[cache_key]] <- list(vectors = kinship$vectors, values = eigenvalues,
                                   phenotypes = rotated_y, parameters = fit$par)
  }

  null <- kin_cache[[cache_key]]
  data <- whiten(null$parameters, null$values, crossprod(null$vectors, design),
                 null$phenotypes)
  fit <- lm.fit(data$model, data$response)
  stopifnot(fit$rank == ncol(data$model))

  # The marker is the last coefficient in each environment's design block.
  marker_columns <- c(ncol(design), 2 * ncol(design))
  effects <- fit$coefficients[marker_columns]
  covariance <- chol2inv(chol(crossprod(data$model)))[marker_columns, marker_columns]
  # Fe deficiency minus control, accounting for the paired estimates.
  contrast_variance <- covariance[1, 1] + covariance[2, 2] - 2 * covariance[1, 2]
  list(
    control = wald_summary(effects[1], covariance[1, 1]),
    fe = wald_summary(effects[2], covariance[2, 2]),
    interaction = wald_summary(diff(effects), contrast_variance)
  )
}
