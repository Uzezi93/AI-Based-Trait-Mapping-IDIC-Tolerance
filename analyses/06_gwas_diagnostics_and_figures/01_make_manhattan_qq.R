#!/usr/bin/env Rscript

# Recreate S7-S14 in the same format as the original mrMLM output figures:
# one row per environment, with the mrMLM-package Manhattan plot on the left
# and its corresponding Q-Q plot on the right.

suppressPackageStartupMessages({
  library(mrMLM)
  library(grid)
  library(png)
})

analysis_root <- "~/Documents/Paper_Submissions/Plant_genome_figures/Plant_Phenome_Revision"
output_dir <- file.path(analysis_root, "Primary_GWAS_Manhattan_QQ")
panel_dir <- file.path(output_dir, "mrMLM_panels")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(panel_dir, recursive = TRUE, showWarnings = FALSE)

primary_root <- file.path(analysis_root, "GWAS_372_No_Manual_Imputation")
fvr_root <- file.path(analysis_root, "FVR_Rank_Normal_GWAS_Sensitivity")

manifest <- data.frame(
  figure = c("S7", "S8", "S9", "S10", "S11", "S12", "S13", "S14"),
  trait = c(rep("CV score", 3), rep("Rank-transformed FVR", 3), rep("Chlorophyll content", 2)),
  day = c(15, 28, 45, 15, 28, 45, 28, 45),
  control_dir = c(
    file.path(primary_root, "Day_15_Control_CV_score", "results"),
    file.path(primary_root, "Day_28_Control_CV_score", "results"),
    file.path(primary_root, "Day_45_Control_CV_score", "results"),
    file.path(fvr_root, "Day_15_Control", "RINT_GWAS_results"),
    file.path(fvr_root, "Day_28_Control", "RINT_GWAS_results"),
    file.path(fvr_root, "Day_45_Control", "RINT_GWAS_results"),
    file.path(primary_root, "Day_28_Control_Chlorophyll_content", "results"),
    file.path(primary_root, "Day_45_Control_Chlorophyll_content", "results")
  ),
  fe_dir = c(
    file.path(primary_root, "Day_15_Fe_deficiency_CV_score", "results"),
    file.path(primary_root, "Day_28_Fe_deficiency_CV_score", "results"),
    file.path(primary_root, "Day_45_Fe_deficiency_CV_score", "results"),
    file.path(fvr_root, "Day_15_Fe_deficiency", "RINT_GWAS_results"),
    file.path(fvr_root, "Day_28_Fe_deficiency", "RINT_GWAS_results"),
    file.path(fvr_root, "Day_45_Fe_deficiency", "RINT_GWAS_results"),
    file.path(primary_root, "Day_28_Fe_deficiency_Chlorophyll_content", "results"),
    file.path(primary_root, "Day_45_Fe_deficiency_Chlorophyll_content", "results")
  ), stringsAsFactors = FALSE
)

qq_mrmlm_from_intermediate <- function(intermediate_file, output_file) {
  x <- read.csv(intermediate_file, check.names = FALSE, stringsAsFactors = FALSE)
  p_columns <- grep("-log10\\(P\\)", names(x), value = TRUE)
  if (length(p_columns) == 0L) stop("No mrMLM genome-wide P-value columns in: ", intermediate_file)
  logp <- as.matrix(x[, p_columns, drop = FALSE])
  storage.mode(logp) <- "numeric"
  # Use the median across method-specific P values, then apply the plotting
  # convention used for the mrMLM Q-Q panel.
  p_by_method <- 10^(-logp)
  p_median <- apply(p_by_method, 1, median, na.rm = TRUE)
  zero_index <- which(p_median == 0)
  if (length(zero_index) > 0L) {
    p_min <- min(p_median[p_median != 0], na.rm = TRUE)
    p_median[zero_index] <- 10^(1.1 * log10(p_min))
  }
  observed <- sort(p_median) / 2
  observed <- observed[is.finite(observed) & observed != 0 & observed < (0.7 / 2)]
  observed_log <- -log10(observed)
  expected_log <- -log10(seq_along(observed) / (length(p_median) + 1))

  png(output_file, width = 1500, height = 1500, units = "px", pointsize = 18, res = 300, bg = "white")
  par(mar = c(4.4, 5.0, 1.0, 0.8))
  plot(expected_log, observed_log,
       xlim = c(0, max(expected_log)), ylim = c(0, max(observed_log)),
       xlab = expression("Expected -log"[10] * "(P-value)"),
       ylab = "", yaxt = "n",
       col = "blue", pch = 20, cex = 0.65, tck = -0.02, bty = "l", lwd = 2,
       cex.lab = 0.75, cex.axis = 0.65, mgp = c(2.5, 0.55, 0))
  axis(2, at = seq(0, max(observed_log)), lwd = 2, tck = -0.02,
       cex.axis = 0.65, mgp = c(2.2, 0.55, 0))
  mtext(expression("Observed -log"[10] * "(P-value)"), side = 2,
        line = 3.1, cex = 0.75)
  abline(0, 1, col = "red", lwd = 1)
  box(bty = "l", lwd = 2)
  dev.off()
}

make_environment_panels <- function(run_dir, prefix) {
  intermediate_file <- file.path(run_dir, "1_intermediate result.csv")
  final_file <- file.path(run_dir, "1_Final result.csv")
  if (!file.exists(intermediate_file) || !file.exists(final_file)) stop("Missing mrMLM output in: ", run_dir)
  environment_dir <- file.path(panel_dir, prefix)
  dir.create(environment_dir, recursive = TRUE, showWarnings = FALSE)
  mrMLM::MultiManhattan(
    ResultIntermediate = intermediate_file, ResultFinal = final_file,
    lodline = 3, dirplot = environment_dir, PlotFormat = "png",
    width = 6000, height = 1500, pointsize = 20, res = 300,
    AxisLwd = 3, LabelSize = 0.7, ScaleSize = 0.58
  )
  manhattan_file <- file.path(environment_dir, "Manhattan plot.png")
  qq_file <- file.path(environment_dir, "Q-Q plot.png")
  qq_mrmlm_from_intermediate(intermediate_file, qq_file)
  list(manhattan = manhattan_file, qq = qq_file)
}

draw_raster_panel <- function(path) grid.raster(readPNG(path), interpolate = TRUE)

compose_figure <- function(control, fe, day, output_png, output_pdf) {
  draw_page <- function() {
    grid.newpage()
    pushViewport(viewport(layout = grid.layout(
      nrow = 6, ncol = 3,
      heights = unit(c(0.12, 1.00, 0.08, 0.12, 1.00, 0.04), "null"),
      widths = unit(c(3.8, 0.34, 1.25), "null")
    )))
    grid.text(paste0(day, " DAS Control"), x = unit(0.02, "npc"), just = "left",
              gp = gpar(fontface = "bold", fontsize = 14),
              vp = viewport(layout.pos.row = 1, layout.pos.col = 1:3))
    pushViewport(viewport(layout.pos.row = 2, layout.pos.col = 1)); draw_raster_panel(control$manhattan); popViewport()
    pushViewport(viewport(layout.pos.row = 2, layout.pos.col = 3)); draw_raster_panel(control$qq); popViewport()
    grid.text(paste0(day, " DAS Fe-deficiency"), x = unit(0.02, "npc"), just = "left",
              gp = gpar(fontface = "bold", fontsize = 14),
              vp = viewport(layout.pos.row = 4, layout.pos.col = 1:3))
    pushViewport(viewport(layout.pos.row = 5, layout.pos.col = 1)); draw_raster_panel(fe$manhattan); popViewport()
    pushViewport(viewport(layout.pos.row = 5, layout.pos.col = 3)); draw_raster_panel(fe$qq); popViewport()
    popViewport()
  }
  png(output_png, width = 4200, height = 2600, units = "px", res = 300, bg = "white")
  draw_page(); dev.off()
  pdf(output_pdf, width = 14, height = 8.67, useDingbats = FALSE)
  draw_page(); dev.off()
}

output_rows <- vector("list", nrow(manifest))
for (i in seq_len(nrow(manifest))) {
  info <- manifest[i, ]
  prefix <- paste0(info$figure, "_Day", info$day)
  control <- make_environment_panels(info$control_dir, paste0(prefix, "_Control"))
  fe <- make_environment_panels(info$fe_dir, paste0(prefix, "_Fe_deficiency"))
  stem <- paste0(info$figure, "_Fig_", gsub("[^A-Za-z0-9]+", "_", info$trait),
                 "_Day", info$day, "_Manhattan_QQ")
  output_png <- file.path(output_dir, paste0(stem, ".png"))
  output_pdf <- file.path(output_dir, paste0(stem, ".pdf"))
  compose_figure(control, fe, info$day, output_png, output_pdf)
  output_rows[[i]] <- data.frame(
    Figure = info$figure, Trait = info$trait, Day = info$day,
    Layout = "Control and Fe-deficiency rows; mrMLM Manhattan left, Q-Q right",
    PNG = output_png, PDF = output_pdf, stringsAsFactors = FALSE
  )
}

write.csv(do.call(rbind, output_rows),
          file.path(output_dir, "Primary_GWAS_Manhattan_QQ_manifest.csv"), row.names = FALSE)
writeLines(c(
  "Primary GWAS Manhattan and Q-Q figures", "",
  "S7-S14 use the original mrMLM-package figure style.",
  "Each figure has a Control row and a Fe-deficiency row.",
  "Within each row, the mrMLM Manhattan plot is on the left and its corresponding Q-Q plot is on the right.",
  "The plots were regenerated directly from the saved 5,302-marker mrMLM intermediate and final result files.",
  "The dashed line in each Manhattan plot corresponds to LOD = 3."
), file.path(output_dir, "README.txt"))
message("Saved stacked mrMLM Manhattan/Q-Q figures to: ", output_dir)
