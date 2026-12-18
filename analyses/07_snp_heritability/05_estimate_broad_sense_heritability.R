#!/usr/bin/env Rscript

# Run with:
# Rscript 05_estimate_broad_sense_heritability.R <plot_csv> [output_csv]
# The plot CSV is the idc_scores_with_weighted_cv_scores.csv export from
# analyses/01_image_phenotyping/03_adjust_weighted_cv_means.R. The adjacent
# cohort CSV maps the manuscript's 372 GWAS accessions to the plot file.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1 || length(args) > 2) {
  stop("Usage: Rscript 05_estimate_broad_sense_heritability.R <plot_csv> [output_csv]")
}
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
script_dir <- dirname(normalizePath(script_file, mustWork = TRUE))
source_path <- args[1]
output_path <- if (length(args) == 2) args[2] else {
  file.path(script_dir, "results", "broad_sense_heritability.csv")
}

raw <- read.csv(source_path, check.names = FALSE, na.strings = c("", "NA", "NaN", "#DIV/0!"))
panel <- read.csv(file.path(script_dir, "broad_sense_heritability_cohort.csv"))
checks <- c("ANJALI", "BPT5204", "IR64", "MTU1010", "SWARNA", "VANDANA")
designation <- toupper(trimws(raw$DESIGNATION))
panel_match <- match(designation, toupper(trimws(panel$phenotype_designation)))
raw$panel <- !is.na(panel_match)
raw$check <- designation %in% checks
raw$group <- ifelse(raw$panel, "GWAS panel", designation)
check_layout <- table(designation[raw$check], raw$Bed[raw$check])
stopifnot(nrow(panel) == 372L, !anyDuplicated(panel$assay_id),
          sum(raw$panel) == 372L,
          !anyDuplicated(panel_match[raw$panel]), !any(raw$check & raw$panel),
          identical(dim(check_layout), c(6L, 3L)), all(check_layout == 4L))

# With one record per test accession, integrating out its random genotype
# effect gives marginal variance V_G + V_E. Replicated checks are fixed
# cultivars whose records have residual variance V_E.
fit_trait <- function(column) {
  data <- raw[(raw$panel | raw$check) & !is.na(raw[[column]]), ]
  score <- data[[column]]
  design <- model.matrix(~ factor(Bed) + factor(group), data)
  df <- nrow(data) - ncol(design)
  stopifnot(is.numeric(score), all(is.finite(score)), df > 0,
            length(unique(data$group[data$check])) == 6L,
            qr(design)$rank == ncol(design))

  profile <- function(h2) {
    relative_var <- ifelse(data$panel, 1, 1 - h2)
    scaled_design <- design / sqrt(relative_var)
    fit <- lm.fit(scaled_design, score / sqrt(relative_var))
    total_var <- sum(fit$residuals^2) / df
    log_det <- 2 * sum(log(abs(diag(qr.R(fit$qr)))))
    reml_deviance <- df * log(total_var) + sum(log(relative_var)) + log_det
    list(deviance = reml_deviance, total_var = total_var)
  }

  upper_bound <- 1 - 1e-8
  optimum <- optimize(function(h2) profile(h2)$deviance,
                      c(0, upper_bound), tol = 1e-9)
  h2 <- if (profile(0)$deviance <= optimum$objective) 0 else optimum$minimum
  estimated <- profile(h2)
  ci_target <- function(h2_value) {
    profile(h2_value)$deviance - estimated$deviance - qchisq(.95, df = 1)
  }
  lower <- if (ci_target(0) <= 0) 0 else uniroot(ci_target, c(0, h2))$root
  upper <- if (ci_target(upper_bound) <= 0) 1 else {
    uniroot(ci_target, c(h2, upper_bound))$root
  }

  # Validate the two marginal variance estimates against an independent GLS
  # fit. If its unconstrained variance difference is negative, H2 is zero.
  data$score <- score
  data$variance_group <- ifelse(data$panel, "panel", "check")
  gls <- nlme::gls(score ~ factor(Bed) + factor(group), data = data,
                  weights = nlme::varIdent(form = ~ 1 | variance_group),
                  method = "REML")
  scales <- coef(gls$modelStruct$varStruct, unconstrained = FALSE, allCoef = TRUE)
  gls_h2 <- max(0, 1 - (scales[["check"]] / scales[["panel"]])^2)
  stopifnot(abs(h2 - gls_h2) < 1e-4, lower <= h2, upper >= h2)

  data.frame(n_panel = sum(data$panel), n_check_plots = sum(data$check),
             genotypic_variance = h2 * estimated$total_var,
             residual_variance = (1 - h2) * estimated$total_var,
             plot_H2 = h2, profile_95_lower = lower, profile_95_upper = upper)
}

traits <- rbind(
  data.frame(trait = rep(c("CV score", "Weighted CV score", "FVR"), each = 3),
             day = rep(c(15, 28, 45), 3),
             stub = paste0(rep(c("CV_SCORE", "WEIGHTED_CV_SCORE", "IDIC"), each = 3),
                           "_", rep(1:3, 3))),
  data.frame(trait = "Chlorophyll content", day = c(28, 45), stub = c("AVG_SPAD_1", "AVG_SPAD_2"))
)

results <- do.call(rbind, lapply(c("CTRL", "TRTD"), function(prefix) {
  environment <- if (prefix == "CTRL") "Fe-supplemented control" else "Fe-deficient"
  estimates <- do.call(rbind, lapply(paste(prefix, traits$stub, sep = "_"), fit_trait))
  cbind(traits[c("trait", "day")], environment, estimates)
}))
dir.create(dirname(output_path), showWarnings = FALSE, recursive = TRUE)
write.csv(results, output_path, row.names = FALSE)
print(results[, c("trait", "day", "environment", "n_panel", "n_check_plots",
                  "plot_H2", "profile_95_lower", "profile_95_upper")], digits = 3,
      row.names = FALSE)
