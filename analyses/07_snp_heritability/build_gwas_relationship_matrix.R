#!/usr/bin/env Rscript

# Usage: Rscript build_gwas_relationship_matrix.R <GWAS marker CSV> <output directory>
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript build_gwas_relationship_matrix.R <GWAS marker CSV> <output directory>")
}
marker_file <- args[1]
output_dir <- args[2]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

markers <- data.table::fread(marker_file, check.names = FALSE, na.strings = c("N", ""))
accession_ids <- names(markers)[-(1:3)]
marker_ids <- as.character(markers[[1]])
if (length(accession_ids) != 372L || length(marker_ids) != 5302L ||
    anyDuplicated(accession_ids) || anyDuplicated(marker_ids)) {
  stop("Expected 372 unique accessions and 5,302 unique SNPs in the GWAS input.")
}

genotypes <- as.matrix(markers[, -(1:3)])
dosage <- matrix(NA_real_, nrow = length(accession_ids), ncol = length(marker_ids),
                 dimnames = list(accession_ids, marker_ids))

# Rice accessions are highly inbred. Code the common and minor alleles as
# 0 and 2, respectively. Retain every SNP in the GWAS input.
for (snp in seq_along(marker_ids)) {
  alleles <- genotypes[snp, ]
  alleles[alleles %in% c("N", "")] <- NA_character_
  allele_counts <- sort(table(alleles), decreasing = TRUE)
  if (length(allele_counts) != 2L || any(!names(allele_counts) %in% c("A", "C", "G", "T"))) {
    stop("Expected two valid alleles for GWAS SNP ", marker_ids[snp], ".")
  }
  dosage[, snp] <- 2 * (alleles == names(allele_counts)[2])
}

call_rate <- colMeans(!is.na(dosage))
allele_frequency <- colMeans(dosage, na.rm = TRUE) / 2

# Center dosages for VanRaden's first method. A centered value of zero
# for a missing call is equivalent to imputing that SNP's mean dosage.
centered_dosage <- sweep(dosage, 2, 2 * allele_frequency, "-")
centered_dosage[is.na(centered_dosage)] <- 0
G <- tcrossprod(centered_dosage) / (2 * sum(allele_frequency * (1 - allele_frequency)))
raw_mean_diagonal <- mean(diag(G))
G <- G / raw_mean_diagonal
diag(G) <- diag(G) + 1e-8
attr(G, "marker_ids") <- marker_ids
attr(G, "marker_md5") <- unname(tools::md5sum(marker_file))

saveRDS(G, file.path(output_dir, "genomic_relationship_matrix.rds"))
data.table::fwrite(
  data.frame(
    input_markers = length(marker_ids),
    retained_markers = ncol(dosage),
    missing_calls = sum(is.na(dosage)),
    min_call_rate = min(call_rate),
    mean_call_rate = mean(call_rate),
    mean_maf = mean(allele_frequency),
    raw_GRM_mean_diagonal = raw_mean_diagonal,
    mean_diagonal_G = mean(diag(G)),
    marker_md5 = attr(G, "marker_md5")
  ),
  file.path(output_dir, "GRM_marker_QC.csv")
)
message("Built the relationship matrix with all ", ncol(dosage), " GWAS SNPs.")
