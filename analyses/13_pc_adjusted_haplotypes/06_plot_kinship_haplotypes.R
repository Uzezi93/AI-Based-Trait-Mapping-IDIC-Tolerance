#!/usr/bin/env Rscript
library(ggplot2)
library(patchwork)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("Supply adjusted means CSV, fitted accessions CSV, and output directory.")
means <- read.csv(args[1])
accessions <- read.csv(args[2])
out <- args[3]
dir.create(out, recursive = TRUE, showWarnings = FALSE)

plot_haplotypes <- function(context, gene, y_label) {
  observed <- subset(accessions, context_ID == context & analysis_ID == gene)
  estimates <- subset(means, context_ID == context & analysis_ID == gene)
  stopifnot(nrow(observed) > 0L, nrow(estimates) > 1L, !anyDuplicated(estimates$Hap_label))

  # Match Figure 8A–B. The boxes summarize observations; the black
  # point-ranges use the fitted PC and kinship model.
  estimates <- estimates[order(estimates$emmean), ]
  haplotypes <- estimates$Hap_label
  observed$Hap_label <- factor(observed$Haplotype, levels = haplotypes)
  estimates$Hap_label <- factor(estimates$Hap_label, levels = haplotypes)
  stopifnot(!anyNA(observed$Hap_label), all(as.integer(table(observed$Hap_label)) == estimates$n))

  limits <- range(observed$Phenotype, estimates$lower.CL, estimates$upper.CL)
  y_range <- diff(limits)
  if (y_range == 0) y_range <- 1
  estimates$letter_y <- limits[2] + 0.08 * y_range
  estimates$sample_size_y <- limits[2] + 0.16 * y_range
  label_size <- if (length(haplotypes) > 6L) 4 else 5

  ggplot(observed, aes(Hap_label, Phenotype, fill = Hap_label)) +
    geom_boxplot(width = 0.65, outlier.shape = NA, alpha = 0.65) +
    geom_jitter(position = position_jitter(width = 0.10, height = 0, seed = 12),
                alpha = 0.32, size = 1.2) +
    geom_pointrange(
      data = estimates, aes(x = Hap_label, y = emmean, ymin = lower.CL, ymax = upper.CL),
      inherit.aes = FALSE, colour = "black", linewidth = 0.8, size = 0.7
    ) +
    geom_text(
      data = estimates, aes(x = Hap_label, y = sample_size_y, label = paste0("n = ", n)),
      inherit.aes = FALSE, fontface = "bold", size = label_size
    ) +
    geom_text(
      data = estimates, aes(x = Hap_label, y = letter_y, label = Tukey_group),
      inherit.aes = FALSE, fontface = "bold", size = label_size
    ) +
    scale_fill_viridis_d(option = "D", end = 0.90) +
    scale_y_continuous(expand = expansion(mult = c(0.04, 0.14))) +
    labs(
      title = paste0(estimates$day_DAS[1], " DAS, ", estimates$environment[1]),
      subtitle = gene, x = "Haplotype", y = y_label
    ) +
    theme_bw(base_size = 14) +
    theme(
      legend.position = "none",
      plot.tag = element_text(face = "bold", size = 19),
      plot.title = element_text(face = "bold", hjust = 0.5, size = 17),
      plot.subtitle = element_text(face = "bold", hjust = 0.5, size = 19),
      axis.title = element_text(face = "bold"),
      axis.text = element_text(colour = "black", face = "bold"),
      axis.text.x = element_text(angle = 45, hjust = 1),
      panel.grid.major = element_line(colour = "grey85", linewidth = 0.45),
      panel.grid.minor = element_line(colour = "grey93", linewidth = 0.30),
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.7)
    )
}

save_plot <- function(plot, figure, width, height = 5.2) {
  ggsave(file.path(out, paste0(figure, ".png")), plot, width = width, height = height,
         dpi = 350, bg = "white")
  ggsave(file.path(out, paste0(figure, ".pdf")), plot, width = width, height = height,
         bg = "white")
  ggsave(file.path(out, paste0(figure, ".tiff")), plot, width = width, height = height,
         dpi = 300, compression = "lzw", bg = "white")
}

panel_tags <- plot_annotation(tag_levels = "A")
cv_label <- "Adjusted CV score"
fvr_label <- "Rank-transformed adjusted FVR"
cc_label <- "Adjusted chlorophyll content"

save_plot(
  plot_haplotypes("Day_15_Control_CV", "LOC_Os02g55870", cv_label) +
    plot_haplotypes("Day_15_Control_CV", "LOC_Os02g55890", cv_label) + panel_tags,
  "S27_Fig", 11
)
save_plot(plot_haplotypes("Day_15_Fe_deficiency_FVR", "LOC_Os04g50850", fvr_label),
          "S28_Fig", 6)
save_plot(
  wrap_plots(
    A = plot_haplotypes("Day_28_Control_CC", "LOC_Os11g19100", cc_label),
    B = plot_haplotypes("Day_28_Control_CC", "LOC_Os11g19130", cc_label),
    C = plot_haplotypes("Day_28_Control_CC", "LOC_Os11g19140", cc_label),
    design = "AABB\n#CC#"
  ) + panel_tags,
  "S29_Fig", 11, height = 10.4
)
save_plot(
  wrap_plots(
    plot_haplotypes("Day_45_Fe_deficiency_FVR", "LOC_Os04g38550", fvr_label),
    plot_haplotypes("Day_45_Fe_deficiency_FVR", "LOC_Os08g32690", fvr_label),
    plot_haplotypes("Day_45_Fe_deficiency_CC", "LOC_Os10g06760", cc_label),
    plot_haplotypes("Day_45_Fe_deficiency_CC", "LOC_Os10g06770", cc_label),
    ncol = 2
  ) + panel_tags,
  "S30_Fig", 11, height = 10.4
)
