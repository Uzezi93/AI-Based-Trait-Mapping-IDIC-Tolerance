#!/usr/bin/env Rscript

# Combine the two PC-adjusted haplotype plots and two gene-model panels.
# The gene models span the full page width so their SNP annotations remain legible.
#
# Usage:
#   Rscript 07_loc_os02g55870_gene_model.R [output_directory]
#   Rscript 09_combine_figure_8.R [output_directory]

args <- commandArgs(trailingOnly = TRUE)
output_dir <- if (length(args) >= 1) args[1] else getwd()
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages(library(png))
library(grid)

analysis_root <- paste0(
  "/Users/uzeziokinedo/Documents/Paper_Submissions/Plant_genome_figures/",
  "Plant_Phenome_Revision/haplotype_analysis_pop_structure/",
  "All_Methods_25kb_PC_Adjusted_Haplotype_Analysis"
)

panel_files <- c(
  A = file.path(analysis_root, "results/Day_15_Control_CV/LOC_Os02g55870/PC_adjusted_haplotype_plot.png"),
  B = file.path(analysis_root, "results/Day_15_Control_CV/LOC_Os02g55890/PC_adjusted_haplotype_plot.png"),
  C = file.path(output_dir, "LOC_Os02g55870_gene_model_haplotypes.png"),
  D = file.path(analysis_root, "gene_model_figures/LOC_Os02g55890_OsAVP1_gene_model_haplotypes.png")
)

missing_files <- panel_files[!file.exists(panel_files)]
if (length(missing_files) > 0) {
  stop("Missing source panel(s):\n", paste(missing_files, collapse = "\n"))
}

panels <- lapply(panel_files, readPNG)

# Device proportions match the native aspect ratios of the source panels.
figure_width <- 12
boxplot_height <- 6 / (dim(panels$A)[2] / dim(panels$A)[1])
gene1_height <- figure_width / (dim(panels$C)[2] / dim(panels$C)[1])
gene2_height <- figure_width / (dim(panels$D)[2] / dim(panels$D)[1])
figure_height <- boxplot_height + gene1_height + gene2_height

panel_grob <- function(image, label) {
  grobTree(
    rasterGrob(image, x = 0.5, y = 0.5, width = 1, height = 1,
               just = "center", interpolate = TRUE),
    textGrob(label, x = unit(0.012, "npc"), y = unit(0.985, "npc"),
             just = c("left", "top"),
             gp = gpar(fontsize = 25, fontface = "bold", col = "black"))
  )
}

panel_grobs <- Map(panel_grob, panels, names(panels))

# Place the haplotype comparisons side by side and give each gene model
# a full-width row so the variant labels stay readable.
draw_combined_figure <- function() {
  grid.newpage()
  pushViewport(viewport(
    layout = grid.layout(
      nrow = 3, ncol = 2,
      widths = unit(c(6, 6), "inches"),
      heights = unit(c(boxplot_height, gene1_height, gene2_height), "inches")
    )
  ))

  pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 1))
  grid.draw(panel_grobs$A)
  popViewport()

  pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 2))
  grid.draw(panel_grobs$B)
  popViewport()

  pushViewport(viewport(layout.pos.row = 2, layout.pos.col = 1:2))
  grid.draw(panel_grobs$C)
  popViewport()

  pushViewport(viewport(layout.pos.row = 3, layout.pos.col = 1:2))
  grid.draw(panel_grobs$D)
  popViewport(2)
}

png_file <- file.path(output_dir, "Fig_8_300dpi.png")
tiff_file <- file.path(output_dir, "Fig_8_300dpi.tiff")
pdf_file <- file.path(output_dir, "Fig_8.pdf")

png(png_file, width = figure_width, height = figure_height,
    units = "in", res = 300, bg = "white")
draw_combined_figure()
dev.off()

tiff(tiff_file, width = figure_width, height = figure_height,
     units = "in", res = 300, compression = "lzw", bg = "white")
draw_combined_figure()
dev.off()

pdf(pdf_file, width = figure_width, height = figure_height,
    useDingbats = FALSE, bg = "white")
draw_combined_figure()
dev.off()

# Quartz devices on macOS may omit the requested resolution from the file
# metadata even though the pixel dimensions are correct. Record 300 dpi
# explicitly so the manuscript and journal systems recognize the resolution.
if (identical(Sys.info()[["sysname"]], "Darwin") && nzchar(Sys.which("sips"))) {
  for (image_file in c(png_file, tiff_file)) {
    system2(
      "sips",
      c("--setProperty", "dpiWidth", "300",
        "--setProperty", "dpiHeight", "300", image_file),
      stdout = FALSE, stderr = FALSE
    )
  }
}

message("Saved combined Fig. 8 at 300 dpi to: ", normalizePath(output_dir))
message("  ", basename(png_file))
message("  ", basename(tiff_file))
message("  ", basename(pdf_file))
