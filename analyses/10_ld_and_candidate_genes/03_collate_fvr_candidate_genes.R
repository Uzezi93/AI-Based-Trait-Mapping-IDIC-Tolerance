#!/usr/bin/env Rscript

# Candidate-gene search for the rank-transformed FVR GWAS.
# "Most certain" MTAs are those recovered by at least two mrMLM models.

analysis_root <- paste0(
  "/Users/uzeziokinedo/Documents/Paper_Submissions/Plant_genome_figures/",
  "Plant_Phenome_Revision/FVR_Rank_Normal_GWAS_Sensitivity"
)

output_dir <- file.path(analysis_root, "MultiModel_MTA_candidate_genes")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

gff_file <- paste0(
  "/Users/uzeziokinedo/OneDrive - University of Massachusetts Boston/",
  "IRRI_South_Asia/Day_28_Data_Corrected 2/IRGSP-1.0_representative 2/locus.gff"
)

mta_files <- Sys.glob(file.path(analysis_root, "Day_*", "RINT_unique_MTAs.csv"))
if (length(mta_files) != 6) {
  stop("Expected six RINT_unique_MTAs.csv files but found ", length(mta_files))
}
if (!file.exists(gff_file)) stop("Gene annotation was not found: ", gff_file)

# Read the transformed-FVR MTAs and retain loci recovered by two or more models.
all_mtas <- do.call(rbind, lapply(mta_files, function(f) {
  x <- read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
  x$source_file <- f
  x
}))

multi_model_mtas <- all_mtas[all_mtas$Number_of_methods >= 2, ]
multi_model_mtas <- multi_model_mtas[
  order(multi_model_mtas$Day, multi_model_mtas$Environment,
        multi_model_mtas$Chromosome, multi_model_mtas$Position),
]
row.names(multi_model_mtas) <- NULL
multi_model_mtas$MTA_ID <- paste0(
  "D", multi_model_mtas$Day, "_",
  gsub("-", "_", multi_model_mtas$Environment), "_chr",
  multi_model_mtas$Chromosome, "_", multi_model_mtas$Position
)

write.csv(
  multi_model_mtas,
  file.path(output_dir, "rank_transformed_FVR_multimodel_MTAs.csv"),
  row.names = FALSE
)

# Read RAP-DB/IRGSP gene records.
gff <- read.delim(
  gff_file, header = FALSE, sep = "\t", quote = "", comment.char = "#",
  stringsAsFactors = FALSE, fill = TRUE
)
names(gff) <- c(
  "seqid", "source", "type", "start", "end", "score", "strand",
  "phase", "attributes"
)
gff <- gff[gff$type == "gene", ]
gff$chromosome <- suppressWarnings(as.integer(sub("^chr0*", "", gff$seqid)))

get_attribute <- function(x, key) {
  pattern <- paste0("(?:^|;)", key, "=([^;]*)")
  hit <- regexec(pattern, x, perl = TRUE)
  pieces <- regmatches(x, hit)
  vapply(pieces, function(z) if (length(z) >= 2) z[2] else NA_character_, character(1))
}

gff$RAP_ID <- get_attribute(gff$attributes, "ID")
gff$gene_name <- get_attribute(gff$attributes, "Name")
gff$annotation <- get_attribute(gff$attributes, "Note")
gff <- gff[!is.na(gff$chromosome) & !is.na(gff$RAP_ID), ]

# Include any gene whose coordinates intersect the marker window.
# A marker within the gene has a distance of zero.
find_genes <- function(mtas, window_bp) {
  results <- vector("list", nrow(mtas))

  for (i in seq_len(nrow(mtas))) {
    m <- mtas[i, ]
    left <- max(1, m$Position - window_bp)
    right <- m$Position + window_bp
    genes <- gff[
      gff$chromosome == m$Chromosome &
        gff$end >= left & gff$start <= right,
    ]

    if (nrow(genes) == 0) next

    distance <- ifelse(
      m$Position < genes$start,
      genes$start - m$Position,
      ifelse(m$Position > genes$end, m$Position - genes$end, 0)
    )
    location <- ifelse(
      distance == 0, "MTA within gene",
      ifelse(genes$end < m$Position, "upstream of MTA", "downstream of MTA")
    )

    results[[i]] <- data.frame(
      MTA_ID = m$MTA_ID,
      day_DAS = m$Day,
      environment = m$Environment,
      chromosome = m$Chromosome,
      MTA_position = m$Position,
      RS = m$RS,
      GWAS_methods = m$Methods,
      number_of_methods = m$Number_of_methods,
      mean_effect = m$Mean_effect,
      mean_LOD = m$Mean_LOD,
      search_window_bp = window_bp,
      RAP_ID = genes$RAP_ID,
      gene_name = genes$gene_name,
      gene_start = genes$start,
      gene_end = genes$end,
      strand = genes$strand,
      distance_from_MTA_bp = distance,
      position_relative_to_MTA = location,
      annotation = genes$annotation,
      stringsAsFactors = FALSE
    )
  }

  out <- do.call(rbind, results)
  if (is.null(out)) return(data.frame())
  out <- out[order(out$day_DAS, out$environment, out$chromosome,
                   out$MTA_position, out$distance_from_MTA_bp,
                   out$gene_start), ]
  row.names(out) <- NULL
  out
}

genes_250kb <- find_genes(multi_model_mtas, 250000)
genes_25kb <- find_genes(multi_model_mtas, 25000)

write.csv(
  genes_250kb,
  file.path(output_dir, "all_genes_within_250kb_of_multimodel_MTAs.csv"),
  row.names = FALSE
)
write.csv(
  genes_25kb,
  file.path(output_dir, "genes_within_25kb_of_multimodel_MTAs_for_haplotype_analysis.csv"),
  row.names = FALSE
)

# Unique gene tables retain the number of MTAs that nominate each gene.
make_unique_gene_table <- function(x) {
  if (nrow(x) == 0) return(x)
  keys <- unique(x[, c(
    "RAP_ID", "gene_name", "chromosome", "gene_start", "gene_end",
    "strand", "annotation"
  )])
  nominated <- aggregate(MTA_ID ~ RAP_ID, x, function(z) length(unique(z)))
  names(nominated)[2] <- "number_of_nominating_MTAs"
  contexts <- aggregate(
    MTA_ID ~ RAP_ID, x,
    function(z) paste(sort(unique(z)), collapse = "; ")
  )
  names(contexts)[2] <- "nominating_MTA_IDs"
  out <- merge(keys, nominated, by = "RAP_ID", all.x = TRUE)
  out <- merge(out, contexts, by = "RAP_ID", all.x = TRUE)
  out[order(out$chromosome, out$gene_start, out$RAP_ID), ]
}

unique_250kb <- make_unique_gene_table(genes_250kb)
unique_25kb <- make_unique_gene_table(genes_25kb)

write.csv(
  unique_250kb,
  file.path(output_dir, "unique_genes_within_250kb.csv"),
  row.names = FALSE
)
write.csv(
  unique_25kb,
  file.path(output_dir, "unique_genes_within_25kb_for_haplotype_analysis.csv"),
  row.names = FALSE
)

writeLines(
  sort(unique(genes_250kb$RAP_ID)),
  file.path(output_dir, "RAP_IDs_within_250kb.txt")
)
writeLines(
  sort(unique(genes_25kb$RAP_ID)),
  file.path(output_dir, "RAP_IDs_within_25kb_for_haplotype_analysis.txt")
)

# Save GFF records for downstream SNP extraction.
write_gff <- function(ids, filename) {
  keep_rows <- gff$RAP_ID %in% ids & !duplicated(gff$RAP_ID)
  keep <- gff[keep_rows, 1:9]
  write.table(
    keep, filename, sep = "\t", quote = FALSE,
    row.names = FALSE, col.names = FALSE
  )
}
write_gff(unique(genes_250kb$RAP_ID), file.path(output_dir, "genes_within_250kb.gff"))
write_gff(unique(genes_25kb$RAP_ID), file.path(output_dir, "genes_within_25kb_for_haplotype_analysis.gff"))

summary_by_context <- aggregate(
  RAP_ID ~ day_DAS + environment + MTA_ID + chromosome + MTA_position +
    RS + number_of_methods,
  genes_250kb,
  function(z) length(unique(z))
)
names(summary_by_context)[names(summary_by_context) == "RAP_ID"] <- "genes_within_250kb"

near_counts <- aggregate(
  RAP_ID ~ MTA_ID, genes_25kb,
  function(z) length(unique(z))
)
names(near_counts)[2] <- "genes_within_25kb"
summary_by_context <- merge(summary_by_context, near_counts, by = "MTA_ID", all.x = TRUE)
summary_by_context$genes_within_25kb[is.na(summary_by_context$genes_within_25kb)] <- 0
summary_by_context <- summary_by_context[
  order(summary_by_context$day_DAS, summary_by_context$environment,
        summary_by_context$chromosome, summary_by_context$MTA_position),
]
write.csv(
  summary_by_context,
  file.path(output_dir, "candidate_gene_search_summary_by_MTA.csv"),
  row.names = FALSE
)

summary_lines <- c(
  "Rank-transformed FVR multi-model candidate-gene search",
  paste("All transformed-FVR MTAs:", nrow(all_mtas)),
  paste("MTAs detected by at least two GWAS models:", nrow(multi_model_mtas)),
  paste("Unique genes within 250 kb:", length(unique(genes_250kb$RAP_ID))),
  paste("MTA-gene links within 250 kb:", nrow(genes_250kb)),
  paste("Unique genes within 25 kb:", length(unique(genes_25kb$RAP_ID))),
  paste("MTA-gene links within 25 kb:", nrow(genes_25kb)),
  "",
  "The 250-kb table is the LD-decay-based discovery set.",
  "The 25-kb table is the focused set prepared for the new haplotype analysis.",
  "Use the rank-transformed, block-adjusted FVR phenotype for formal haplotype tests",
  "and retain the original FVR scale for descriptive plots and interpretation."
)
writeLines(summary_lines, file.path(output_dir, "README_summary.txt"))

cat(paste(summary_lines, collapse = "\n"), "\n")
