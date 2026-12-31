#!/usr/bin/env Rscript

# FVR distribution and null-model residual diagnostics.
# This figure shows how the rank-based inverse-normal transformation changes
# the adjusted FVR phenotype and the residuals used to assess the linear-model
# assumption for the rank-normalized FVR GWAS.

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

analysis_dir <- paste0(
  "/Users/uzeziokinedo/Documents/Paper_Submissions/",
  "Plant_genome_figures/Plant_Phenome_Revision/",
  "FVR_Rank_Normal_GWAS_Sensitivity"
)

rint <- function(x) {
  ok <- is.finite(x)
  out <- rep(NA_real_, length(x))
  n <- sum(ok)
  out[ok] <- qnorm((rank(x[ok], ties.method = "average") - 0.5) / n)
  out
}

z_score <- function(x) {
  (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
}

manifest <- read.csv(
  file.path(analysis_dir, "analysis_manifest.csv"),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

phenotype_list <- lapply(seq_len(nrow(manifest)), function(i) {
  x <- read.csv(manifest$pheno_file[i], stringsAsFactors = FALSE)
  adjusted <- as.numeric(x[[2]])
  transformed <- rint(adjusted)
  panel <- paste0(manifest$day[i], " DAS, ", manifest$environment[i])

  rbind(
    data.frame(
      Panel = panel,
      Scale = "Adjusted FVR",
      Value = z_score(adjusted)
    ),
    data.frame(
      Panel = panel,
      Scale = "Rank-normalized FVR",
      Value = z_score(transformed)
    )
  )
})

phenotypes <- do.call(rbind, phenotype_list)

panel_levels <- c(
  "15 DAS, Control", "15 DAS, Fe-deficiency",
  "28 DAS, Control", "28 DAS, Fe-deficiency",
  "45 DAS, Control", "45 DAS, Fe-deficiency"
)

phenotypes$Panel <- factor(phenotypes$Panel, levels = panel_levels)
phenotypes$Scale <- factor(
  phenotypes$Scale,
  levels = c("Adjusted FVR", "Rank-normalized FVR")
)

residuals <- read.csv(
  file.path(analysis_dir, "Null_model_residuals.csv"),
  stringsAsFactors = FALSE
)
residuals$Panel <- paste0(residuals$Day, " DAS, ", residuals$Environment)
residuals$Panel <- factor(residuals$Panel, levels = panel_levels)
residuals$Scale <- factor(
  residuals$Phenotype_scale,
  levels = c("Adjusted FVR", "Rank-normalized FVR")
)

# Compare the null-model residuals with normal quantiles separately for
# each day, environment, and version of FVR.
qq_list <- lapply(
  split(residuals, interaction(residuals$Panel, residuals$Scale, drop = TRUE)),
  function(x) {
    z <- sort(z_score(x$Residual))
    data.frame(
      Panel = x$Panel[1],
      Scale = x$Scale[1],
      Theoretical = qnorm(ppoints(length(z))),
      Observed = z
    )
  }
)
qq_data <- do.call(rbind, qq_list)

colors <- c(
  "Adjusted FVR" = "#D55E00",
  "Rank-normalized FVR" = "#0072B2"
)

common_theme <- theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    legend.position = "bottom",
    legend.title = element_blank(),
    plot.tag = element_text(face = "bold", size = 16)
  )

distribution_plot <- ggplot(
  phenotypes,
  aes(x = Value, color = Scale, fill = Scale)
) +
  geom_density(alpha = 0.18, linewidth = 0.75, adjust = 0.9) +
  stat_function(
    fun = dnorm,
    color = "black",
    linetype = "dashed",
    linewidth = 0.55
  ) +
  facet_wrap(~ Panel, ncol = 3) +
  scale_color_manual(values = colors) +
  scale_fill_manual(values = colors) +
  coord_cartesian(xlim = c(-3.5, 3.5)) +
  labs(
    x = "Standardized phenotype value",
    y = "Density"
  ) +
  common_theme +
  theme(legend.position = "none")

qq_plot <- ggplot(
  qq_data,
  aes(x = Theoretical, y = Observed, color = Scale)
) +
  geom_abline(slope = 1, intercept = 0, color = "black", linetype = "dashed") +
  geom_point(alpha = 0.55, size = 0.9) +
  facet_wrap(~ Panel, ncol = 3) +
  scale_color_manual(values = colors) +
  coord_equal(xlim = c(-3.2, 3.2), ylim = c(-3.2, 3.2)) +
  labs(
    x = "Theoretical normal quantiles",
    y = "Standardized null-model residual quantiles"
  ) +
  common_theme

combined <- distribution_plot / qq_plot +
  plot_annotation(tag_levels = "A") +
  plot_layout(guides = "keep") &
  theme(legend.position = "bottom")

png_file <- file.path(analysis_dir, "S4_Fig_FVR_distribution_and_residual_diagnostics.png")
pdf_file <- file.path(analysis_dir, "S4_Fig_FVR_distribution_and_residual_diagnostics.pdf")

ggsave(png_file, combined, width = 12, height = 11, dpi = 400, bg = "white")
ggsave(pdf_file, combined, width = 12, height = 11, bg = "white")

write.csv(
  phenotypes,
  file.path(analysis_dir, "FVR_adjusted_and_rank_normalized_values.csv"),
  row.names = FALSE
)

message("Saved: ", png_file)
message("Saved: ", pdf_file)
