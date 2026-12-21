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
  stopifnot(nrow(observed) > 0, nrow(estimates) > 1)
  labels <- paste0(estimates$Hap_label, "\n(n = ", estimates$n, ")")
  names(labels) <- estimates$Hap_label
  axis_label_size <- if (nrow(estimates) > 6L) 8 else 9.6
  ggplot(observed, aes(x = Haplotype)) +
    geom_jitter(aes(y = Phenotype), alpha = .35, color = "grey50",
                position = position_jitter(width = .12, height = 0, seed = 12)) +
    geom_pointrange(data = estimates, aes(x = Hap_label, y = emmean, ymin = lower.CL,
                                        ymax = upper.CL), inherit.aes = FALSE, linewidth = .5) +
    geom_text(data = estimates, aes(x = Hap_label, y = upper.CL, label = Tukey_group),
              inherit.aes = FALSE, vjust = -.6, size = 4) +
    scale_x_discrete(labels = labels) +
    scale_y_continuous(expand = expansion(mult = c(.07, .16))) +
    labs(title = gene, x = "Haplotype", y = y_label) +
    theme_classic(base_size = 12) +
    theme(plot.title = element_text(face = "bold"),
          axis.text.x = element_text(size = axis_label_size))
}
save_plot <- function(plot, figure, width, height = 4.1) {
  ggsave(file.path(out, paste0(figure, ".png")), plot, width = width, height = height,
         dpi = 350, bg = "white")
  ggsave(file.path(out, paste0(figure, ".pdf")), plot, width = width, height = height,
         bg = "white")
  ggsave(file.path(out, paste0(figure, ".tiff")), plot, width = width, height = height,
         dpi = 300, compression = "lzw", bg = "white")
}

save_plot(plot_haplotypes("Day_15_Control_CV", "LOC_Os02g55870", "Adjusted CV score") +
          plot_haplotypes("Day_15_Control_CV", "LOC_Os02g55890", "Adjusted CV score") +
          plot_annotation(tag_levels = "A"), "S27_Fig", 8)
save_plot(plot_haplotypes("Day_15_Fe_deficiency_FVR", "LOC_Os04g50850",
                          "Rank-transformed FVR"), "S28_Fig", 5)
save_plot(
  plot_haplotypes("Day_28_Control_CC", "LOC_Os11g19100", "Chlorophyll content") +
    plot_haplotypes("Day_28_Control_CC", "LOC_Os11g19130", "Chlorophyll content") +
    plot_haplotypes("Day_28_Control_CC", "LOC_Os11g19140", "Chlorophyll content") +
    plot_annotation(tag_levels = "A"), "S29_Fig", 12
)
late_deficiency_plots <- wrap_plots(
  plot_haplotypes("Day_45_Fe_deficiency_FVR", "LOC_Os04g38550", "Rank-transformed FVR"),
  plot_haplotypes("Day_45_Fe_deficiency_FVR", "LOC_Os08g32690", "Rank-transformed FVR"),
  plot_haplotypes("Day_45_Fe_deficiency_CC", "LOC_Os10g06760", "Chlorophyll content"),
  plot_haplotypes("Day_45_Fe_deficiency_CC", "LOC_Os10g06770", "Chlorophyll content"),
  ncol = 2
) + plot_annotation(tag_levels = "A")
save_plot(late_deficiency_plots, "S30_Fig", 10, height = 8.2)
