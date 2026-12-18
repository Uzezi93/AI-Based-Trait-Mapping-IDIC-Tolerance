#!/usr/bin/env Rscript

# Gene model and haplotype structure for LOC_Os02g55890 / OsAVP1 / Os02g0802500
#
# The plot combines:
#   1. the representative RAP-DB transcript model (Os02t0802500-01),
#   2. the HIGH/MODERATE-impact SNP retained for haplotype construction,
#   3. the observed haplotype allele patterns and counts in the study panel.
#
# Usage:
#   Rscript LOC_Os02g55890_OsAVP1_gene_model.R [output_directory]

args <- commandArgs(trailingOnly = TRUE)

output_dir <- if (length(args) >= 1) args[1] else getwd()
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

gene_id <- "LOC_Os02g55890"
gene_symbol <- "OsAVP1"
rap_gene_id <- "Os02g0802500"
transcript_id <- "Os02t0802500-01"
output_prefix <- paste0(gene_id, "_", gene_symbol)

gff_file <- "/Users/uzeziokinedo/Downloads/IRGSP-1.0_representative/transcripts.gff"
haplotype_file <- paste0(
  "/Users/uzeziokinedo/Documents/Paper_Submissions/Plant_genome_figures/",
  "Plant_Phenome_Revision/haplotype_analysis_pop_structure/",
  "All_Methods_25kb_MSU_named_haplotype_tables/gene_tables/",
  gene_id, "/", gene_id, "_haplotype_summary.csv"
)

if (!file.exists(gff_file)) stop("Transcript GFF was not found: ", gff_file)
if (!file.exists(haplotype_file)) stop("Haplotype summary was not found: ", haplotype_file)

# Exact retained SNP recovered from the SnpEff-annotated VCF used in the
# functional haplotype workflow. It is a MODERATE-impact missense variant.
variants <- data.frame(
  chromosome = 2L,
  position = 34212616L,
  variant_id = "77483539",
  ref = "C",
  alt = "T",
  consequence = "missense_variant",
  impact = "MODERATE",
  amino_acid_change = "p.Glu346Lys",
  exon = "3/8",
  stringsAsFactors = FALSE
)

# Read only the representative transcript and its features.
gff <- read.delim(
  gff_file, header = FALSE, sep = "\t", quote = "", comment.char = "#",
  stringsAsFactors = FALSE
)
colnames(gff) <- c("seqid", "source", "feature", "start", "end",
                   "score", "strand", "phase", "attributes")

tx <- gff[grepl(transcript_id, gff$attributes, fixed = TRUE), ]
if (nrow(tx) == 0) stop("No transcript features were found for ", transcript_id)

mrna <- tx[tx$feature == "mRNA", ]
cds <- tx[tx$feature == "CDS", ]
utr5 <- tx[tx$feature == "five_prime_UTR", ]
utr3 <- tx[tx$feature == "three_prime_UTR", ]

gene_start <- min(tx$start)
gene_end <- max(tx$end)
strand <- unique(mrna$strand)[1]

haps <- read.csv(haplotype_file, stringsAsFactors = FALSE, check.names = FALSE)
needed <- c("Hap_label", "Count", "Haplotype_sequence", "Variant_order")
if (!all(needed %in% colnames(haps))) {
  stop("Haplotype summary is missing required columns: ",
       paste(setdiff(needed, colnames(haps)), collapse = ", "))
}

haps <- haps[order(as.integer(sub("H", "", haps$Hap_label))), ]

# Keep the counted allele from the haplotype file when translating its
# dosage to a base. The gene model and haplotype strip use the same SNP.
variant_order <- strsplit(as.character(haps$Variant_order[1]), "\\|", fixed = FALSE)[[1]]
variant_ids <- sub("_.*$", "", variant_order)
counted_alleles <- sub("^.*_", "", variant_order)

if (!identical(variant_ids, variants$variant_id)) {
  stop("Variant order in the haplotype summary does not match the retained SNP table.")
}

dosage_to_base <- function(dosage, counted, ref, alt) {
  dosage <- as.numeric(dosage)
  other <- ifelse(counted == ref, alt, ref)
  ifelse(dosage == 2, counted, ifelse(dosage == 0, other, paste0(counted, "/", other)))
}

allele_matrix <- matrix(NA_character_, nrow = nrow(haps), ncol = nrow(variants))
for (i in seq_len(nrow(haps))) {
  dosage <- strsplit(as.character(haps$Haplotype_sequence[i]), "\\|")[[1]]
  allele_matrix[i, ] <- mapply(
    dosage_to_base, dosage, counted_alleles, variants$ref, variants$alt,
    USE.NAMES = FALSE
  )
}
rownames(allele_matrix) <- haps$Hap_label
colnames(allele_matrix) <- variants$variant_id

variant_export <- cbind(
  variants,
  counted_allele = counted_alleles,
  alternate_to_counted_allele = ifelse(counted_alleles == variants$ref,
                                       variants$alt, variants$ref)
)
write.csv(
  variant_export,
  file.path(output_dir, paste0(output_prefix, "_retained_haplotype_SNPs.csv")),
  row.names = FALSE
)

write.csv(
  cbind(Haplotype = haps$Hap_label, Count = haps$Count,
        as.data.frame(allele_matrix, check.names = FALSE)),
  file.path(output_dir, paste0(output_prefix, "_haplotype_allele_table.csv")),
  row.names = FALSE
)

base_colors <- c(A = "#69B3E7", C = "#F4A261", G = "#70C174", T = "#C8A2D8")
cds_color <- "#8FC5DD"
utr_color <- "#D5EAF3"
intron_color <- "#2B5C7D"
missense_color <- "#F5B51B"
outline_color <- "#1C5677"

draw_figure <- function() {
  par(mar = c(1.5, 7.6, 2.8, 2.0), xaxs = "i", yaxs = "i", family = "sans")

  pad <- (gene_end - gene_start) * 0.03
  xlim <- c(gene_start - pad, gene_end + pad)
  ylim <- c(-3.75, 3.15)
  plot(NA, xlim = xlim, ylim = ylim, axes = FALSE, xlab = "", ylab = "")

  mtext(paste0("Chr 2: ", format(gene_start, big.mark = ","), "-",
               format(gene_end, big.mark = ","), "  |  negative strand"),
        side = 3, line = 0.55, cex = 0.90, font = 2)

  gene_y <- 1.2
  segments(gene_start, gene_y, gene_end, gene_y, col = intron_color, lwd = 2.2)

  # Direction arrow for the negative-strand transcript.
  arrow_from <- gene_start + 0.05 * (gene_end - gene_start)
  arrows(arrow_from, gene_y, gene_start, gene_y, length = 0.09,
         angle = 25, lwd = 2.2, col = intron_color)

  if (nrow(utr5) > 0) {
    rect(utr5$start, gene_y - 0.20, utr5$end, gene_y + 0.20,
         col = utr_color, border = outline_color, lwd = 0.8)
  }
  if (nrow(cds) > 0) {
    for (i in seq_len(nrow(cds))) {
      rect(cds$start[i], gene_y - 0.34, cds$end[i], gene_y + 0.34,
           col = cds_color, border = outline_color, lwd = 0.8)
    }
  }
  if (nrow(utr3) > 0) {
    rect(utr3$start, gene_y - 0.20, utr3$end, gene_y + 0.20,
         col = utr_color, border = outline_color, lwd = 0.8)
  }

  # Variant lollipops and concise labels.
  stem_top <- rep(c(2.00, 2.28), length.out = nrow(variants))
  label_nudge <- 0
  for (i in seq_len(nrow(variants))) {
    x <- variants$position[i]
    label_x <- x + label_nudge[i]
    segments(x, gene_y + 0.36, x, stem_top[i] - 0.11,
             col = "#505050", lwd = 0.8)
    points(x, stem_top[i], pch = 21, cex = 1.18,
           bg = missense_color, col = outline_color, lwd = 1.2)
    if (label_x != x) {
      segments(x, stem_top[i] + 0.07, label_x, stem_top[i] + 0.15,
               col = "#707070", lwd = 0.6)
    }
    text(label_x, stem_top[i] + 0.22,
         paste0(variants$amino_acid_change[i], "\n", variants$variant_id[i]),
         srt = 90, adj = 0, cex = 0.72)
  }

  # Legend.
  legend_x <- gene_start + 0.70 * (gene_end - gene_start)
  legend_y <- -3.25
  rect(legend_x, legend_y - 0.13,
       legend_x + 0.028 * (gene_end - gene_start), legend_y + 0.13,
       col = cds_color, border = outline_color, lwd = 0.8)
  text(legend_x + 0.037 * (gene_end - gene_start), legend_y,
       "coding sequence", adj = 0, cex = 0.62)
  points(legend_x + 0.18 * (gene_end - gene_start), legend_y,
         pch = 21, bg = missense_color, col = outline_color, cex = 1.0)
  text(legend_x + 0.195 * (gene_end - gene_start), legend_y,
       "retained missense SNP", adj = 0, cex = 0.62)

  # Haplotype matrix below the gene. SNP columns are placed at their genomic positions.
  hap_y <- seq(-0.55, by = -0.82, length.out = nrow(haps))
  cell_width <- max((gene_end - gene_start) * 0.022, 70)
  cell_height <- 0.29

  for (j in seq_len(nrow(variants))) {
    segments(variants$position[j], gene_y - 0.38,
             variants$position[j], hap_y[1] + cell_height + 0.17,
             col = "#B5B5B5", lwd = 0.55, lty = 3)
  }

  for (i in seq_len(nrow(haps))) {
    label <- paste0(haps$Hap_label[i], "  (n = ", haps$Count[i], ")")
    label_col <- if (haps$Hap_label[i] == "H1") "#147A3D" else "#1A1A1A"
    text(gene_start - pad * 0.35, hap_y[i], label,
         adj = 1, cex = 0.75, font = ifelse(haps$Hap_label[i] == "H1", 2, 1),
         col = label_col, xpd = NA)

    for (j in seq_len(nrow(variants))) {
      base <- allele_matrix[i, j]
      fill <- if (base %in% names(base_colors)) base_colors[[base]] else "#DDDDDD"
      rect(variants$position[j] - cell_width / 2, hap_y[i] - cell_height,
           variants$position[j] + cell_width / 2, hap_y[i] + cell_height,
           col = fill, border = "white", lwd = 1.0)
      text(variants$position[j], hap_y[i], base, cex = 0.70, font = 2)
    }
  }

  text(gene_start - pad * 0.35, hap_y[length(hap_y)] - 0.65,
       "H1 is the favorable haplotype for CV score at 15 DAS under control conditions.",
       adj = 0, cex = 0.66, col = "#147A3D", xpd = NA)
}

png_file <- file.path(output_dir, paste0(output_prefix, "_gene_model_haplotypes.png"))
pdf_file <- file.path(output_dir, paste0(output_prefix, "_gene_model_haplotypes.pdf"))

png(png_file, width = 3900, height = 1950, res = 300, bg = "white")
draw_figure()
dev.off()

pdf(pdf_file, width = 13, height = 6.5, useDingbats = FALSE)
draw_figure()
dev.off()

message("Saved gene-model outputs to: ", normalizePath(output_dir))
message("  ", basename(png_file))
message("  ", basename(pdf_file))
