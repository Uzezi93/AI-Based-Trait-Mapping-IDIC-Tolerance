#!/usr/bin/env Rscript

# S2. Draw the training and scoring workflow from the study design.
# Usage: Rscript 04_plot_plantcv_workflow.R <output directory>
library(grid)
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1] else getwd()
dir.create(out, showWarnings = FALSE, recursive = TRUE)

steps <- c("Training\nimages", "Fiji pixel\nsampling", "Classifier\ntraining",
           "Field images", "Pixel classes", "Score\ncalculation", "Data outputs")
details <- c(
  "19 pilot images\ncovering the\nobserved range\nof chlorosis",
  "49 individual\npixels per class\n\nBackground\nNormal\nMIDC, SIDC\nand VSIDC",
  "RGB training\ntable\n\nPlantCV\nmulticlass\nNaive Bayes\nclassifier\n\nClass-specific\nPDFs",
  "Apply the\nclassifier to\n2,425 canopy\nimages across\nthree timepoints",
  "Classify pixels\nas Background,\nNormal, MIDC,\nSIDC or VSIDC\n\nCreate masks\nand color-coded\nimages",
  "Exclude\nbackground\npixels\n\nCalculate\nchlorotic canopy\nproportion and\nweighted\nseverity score",
  "JSON\nmeasurements\n\nCSV phenotype\ntable\n\nClass masks\nand classified\nimages"
)

draw_workflow <- function() {
  grid.newpage()
  pushViewport(viewport(xscale = c(0, 1000), yscale = c(0, 510)))
  ink <- "#16364C"
  blue <- "#2183B1"
  coral <- "#B95342"
  label <- function(text, x, y, size, color = ink, bold = FALSE) {
    grid.text(text, x, y, default.units = "native",
              gp = gpar(col = color, fontsize = size, lineheight = 1.1,
                        fontface = if (bold) "bold" else "plain"))
  }
  label("TRAINING", 216, 482, 13, blue, TRUE)
  label("APPLICATION AND OUTPUTS", 711, 482, 13, coral, TRUE)
  grid.segments(c(12, 437), 462, c(421, 988), 462, default.units = "native",
                gp = gpar(col = c(blue, coral), lwd = 3))
  for (i in seq_along(steps)) {
    x <- 75 + 141 * (i - 1)
    color <- if (i <= 3) blue else coral
    fill <- if (i <= 3) "#E8F6FC" else "#FDF0EB"
    grid.roundrect(x, 293, 126, 306, r = unit(8, "pt"), default.units = "native",
                   gp = gpar(fill = fill, col = color, lwd = 1.4))
    grid.circle(x - 42, 420, r = unit(13, "pt"), default.units = "native",
                gp = gpar(fill = color, col = NA))
    label(i, x - 42, 420, 12, "white", TRUE)
    label(steps[i], x, 372, 13, bold = TRUE)
    grid.text(details[i], x, 335, just = "top", default.units = "native",
              gp = gpar(col = ink, fontsize = 10.8, lineheight = 1.22))
    if (i < length(steps)) {
      grid.segments(x + 63, 293, x + 78, 293, default.units = "native",
                    arrow = arrow(length = unit(5, "pt"), type = "closed"),
                    gp = gpar(col = ink, fill = ink))
    }
  }
  grid.roundrect(500, 70, 976, 112, r = unit(8, "pt"), default.units = "native",
                 gp = gpar(fill = "#F1F6F9", col = "#B4C7D3"))
  label("Score definitions", 500, 105, 13, bold = TRUE)
  label("CV score = (MIDC + SIDC + VSIDC) / (Normal + MIDC + SIDC + VSIDC)",
        500, 72, 12.5, bold = TRUE)
  label("Weighted score = [MIDC + 2(SIDC) + 3(VSIDC)] / [3(Normal + MIDC + SIDC + VSIDC)]",
        500, 39, 12.5)
  popViewport()
}

pdf(file.path(out, "S2_Fig.pdf"), width = 12, height = 6.12)
draw_workflow()
dev.off()
ragg::agg_png(file.path(out, "S2_Fig.png"), width = 12, height = 6.12,
              units = "in", res = 300)
draw_workflow()
dev.off()
ragg::agg_tiff(file.path(out, "S2_Fig.tiff"), width = 12, height = 6.12,
               units = "in", res = 300, compression = "lzw")
draw_workflow()
dev.off()
