#!/usr/bin/env Rscript

# Repeat the FVR GWAS after rank-normalizing the block-adjusted means.
# Keep the accessions, markers, and PCs the same so the comparison isolates
# the change in phenotype scale.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(mrMLM)
  library(rrBLUP)
  library(sommer)
})

options(stringsAsFactors = FALSE)

if (is.na(parallel::detectCores())) {
  imports <- parent.env(asNamespace("mrMLM"))
  unlockBinding("detectCores", imports)
  assign("detectCores", function(...) 2L, envir = imports)
  lockBinding("detectCores", imports)
}

analysis_dir <- paste0(
  "/Users/uzeziokinedo/Documents/Paper_Submissions/",
  "Plant_genome_figures/Plant_Phenome_Revision/",
  "FVR_Rank_Normal_GWAS_Sensitivity"
)

manifest_file <- paste0(
  "/Users/uzeziokinedo/Documents/Paper_Submissions/",
  "Plant_genome_figures/Plant_Phenome_Revision/",
  "SNP_Based_Genomic_Heritability/analysis_input_manifest.csv"
)

dir.create(analysis_dir, recursive = TRUE, showWarnings = FALSE)

fix_id <- function(x) {
  x <- trimws(as.character(x))
  x <- gsub("^IRIS 313-", "IRIS_313.", x)
  x <- gsub("^IRIS_313-", "IRIS_313.", x)
  x
}

safe_name <- function(x) gsub("[^A-Za-z0-9]+", "_", x)

# Give tied FVR means the same average rank before mapping the ranks to
# normal quantiles. Keep missing values in their original positions.
rint <- function(x) {
  ok <- is.finite(x)
  out <- rep(NA_real_, length(x))
  n <- sum(ok)
  out[ok] <- qnorm((rank(x[ok], ties.method = "average") - 0.5) / n)
  out
}

find_original_result <- function(input_dir, pheno_file) {
  candidates <- unique(c(
    file.path(dirname(pheno_file), "1_Final result.csv"),
    file.path(input_dir, "GWAS_results", "1_Final result.csv"),
    file.path(input_dir, "Haplopheno", "GWAS_results", "1_Final result.csv"),
    file.path(input_dir, "new_results", "1_Final result.csv")
  ))
  hit <- candidates[file.exists(candidates)]
  if (length(hit) == 0) return(NA_character_)
  hit[1]
}

read_pcs <- function(file_name) {
  pcs <- fread(file_name, skip = 1, data.table = FALSE)
  names(pcs)[1] <- "id"
  pcs$id <- fix_id(pcs$id)
  for (pc in paste0("PC", 1:4)) pcs[[pc]] <- as.numeric(pcs[[pc]])
  pcs[, c("id", paste0("PC", 1:4)), drop = FALSE]
}

read_unique_mtas <- function(file_name, day, environment, source) {
  empty <- data.frame(
    Day = integer(), Environment = character(), Source = character(),
    Chromosome = integer(), Position = numeric(), RS = character(),
    Methods = character(), Number_of_methods = integer(),
    Mean_effect = numeric(), Mean_LOD = numeric()
  )
  if (!file.exists(file_name) || file.info(file_name)$size == 0) return(empty)
  x <- tryCatch(
    read.csv(file_name, check.names = FALSE, stringsAsFactors = FALSE),
    error = function(e) NULL
  )
  if (is.null(x) || nrow(x) == 0 || !"Method" %in% names(x)) return(empty)
  x <- x[!is.na(x$Method) & trimws(x$Method) != "", , drop = FALSE]
  if (nrow(x) == 0) return(empty)

  x$Chromosome2 <- as.integer(trimws(x$Chromosome))
  x$Position2 <- as.numeric(trimws(x$`Marker position (bp)`))
  x$Effect2 <- as.numeric(trimws(x$`QTN effect`))
  x$LOD2 <- as.numeric(trimws(x$`LOD score`))
  x$RS2 <- trimws(as.character(x$`RS#`))
  groups <- split(seq_len(nrow(x)), paste(x$Chromosome2, x$Position2, sep = ":"))

  out <- do.call(rbind, lapply(groups, function(ii) {
    data.frame(
      Day = as.integer(day), Environment = environment, Source = source,
      Chromosome = x$Chromosome2[ii[1]], Position = x$Position2[ii[1]],
      RS = paste(sort(unique(x$RS2[ii])), collapse = ";"),
      Methods = paste(sort(unique(x$Method[ii])), collapse = "; "),
      Number_of_methods = length(unique(x$Method[ii])),
      Mean_effect = mean(x$Effect2[ii], na.rm = TRUE),
      Mean_LOD = mean(x$LOD2[ii], na.rm = TRUE)
    )
  }))
  row.names(out) <- NULL
  out[order(out$Chromosome, out$Position), , drop = FALSE]
}

# Look for the nearest hit on the same chromosome to compare nearby loci
# in addition to exact marker matches.
nearest_distances <- function(query, reference) {
  if (nrow(query) == 0) {
    query$Nearest_position <- numeric()
    query$Distance_bp <- numeric()
    query$Exact_match <- logical()
    query$Within_250kb <- logical()
    return(query)
  }
  nearest_pos <- rep(NA_real_, nrow(query))
  distance <- rep(NA_real_, nrow(query))
  for (i in seq_len(nrow(query))) {
    candidates <- reference[reference$Chromosome == query$Chromosome[i], , drop = FALSE]
    if (nrow(candidates) > 0) {
      d <- abs(candidates$Position - query$Position[i])
      j <- which.min(d)
      nearest_pos[i] <- candidates$Position[j]
      distance[i] <- d[j]
    }
  }
  query$Nearest_position <- nearest_pos
  query$Distance_bp <- distance
  query$Exact_match <- is.finite(distance) & distance == 0
  query$Within_250kb <- is.finite(distance) & distance <= 250000
  query
}

skewness_value <- function(x) {
  x <- x[is.finite(x)]
  m <- mean(x); s <- sd(x)
  if (length(x) < 3 || s == 0) return(NA_real_)
  mean((x - m)^3) / s^3
}

excess_kurtosis <- function(x) {
  x <- x[is.finite(x)]
  m <- mean(x); s <- sd(x)
  if (length(x) < 4 || s == 0) return(NA_real_)
  mean((x - m)^4) / s^4 - 3
}

manifest <- fread(manifest_file, data.table = FALSE)
manifest <- manifest[manifest$trait == "FVR", , drop = FALSE]
manifest <- manifest[order(manifest$day, manifest$environment), , drop = FALSE]
if (nrow(manifest) != 6) stop("Expected six FVR analyses, but found ", nrow(manifest), ".")
manifest$run_name <- paste0("Day_", manifest$day, "_", safe_name(manifest$environment))
manifest$original_result <- mapply(
  find_original_result, manifest$input_dir, manifest$pheno_file,
  USE.NAMES = FALSE
)
if (any(is.na(manifest$original_result))) stop("Could not find every original FVR result.")

force_gwas <- identical(Sys.getenv("FORCE_GWAS"), "1")

write.csv(
  manifest[, c("run_name", "day", "environment", "pheno_file", "pca_file",
               "marker_file", "original_result")],
  file.path(analysis_dir, "analysis_manifest.csv"), row.names = FALSE
)

# Build the genomic relationship matrix from the same 5,302-marker panel.
# The marker files are identical across the six original FVR analyses.
message("Building the null-model relationship matrix from the 5,302-marker panel ...")
marker_for_grm <- fread(
  manifest$marker_file[1], data.table = FALSE, check.names = FALSE,
  na.strings = character()
)
marker_ids <- fix_id(names(marker_for_grm)[-(1:3)])
calls <- as.matrix(marker_for_grm[, -(1:3), drop = FALSE])
calls[is.na(calls) | trimws(calls) == "" | toupper(trimws(calls)) == "N"] <- NA

encode_marker <- function(x) {
  observed <- x[!is.na(x)]
  counts <- sort(table(observed), decreasing = TRUE)
  if (length(counts) != 2) return(rep(NA_real_, length(x)))
  ifelse(is.na(x), NA_real_, ifelse(x == names(counts)[1], -1, 1))
}

geno_numeric <- t(apply(calls, 1, encode_marker))
keep_marker <- apply(geno_numeric, 1, function(x) {
  sum(is.finite(x)) >= 0.80 * length(x) && length(unique(x[is.finite(x)])) == 2
})
geno_numeric <- geno_numeric[keep_marker, , drop = FALSE]
genotype_matrix <- t(geno_numeric)
rownames(genotype_matrix) <- marker_ids
G <- rrBLUP::A.mat(genotype_matrix, impute.method = "mean", return.imputed = FALSE)
G <- (G + t(G)) / 2
diag(G) <- diag(G) + 1e-8
saveRDS(G, file.path(analysis_dir, "FVR_5302_marker_relationship_matrix.rds"))

grm_audit <- data.frame(
  Input_markers = nrow(marker_for_grm),
  Markers_used_for_GRM = ncol(genotype_matrix),
  Accessions = nrow(genotype_matrix),
  Missing_genotypes = sum(!is.finite(genotype_matrix)),
  Missing_percent = 100 * mean(!is.finite(genotype_matrix))
)
write.csv(grm_audit, file.path(analysis_dir, "GRM_input_audit.csv"), row.names = FALSE)
rm(marker_for_grm, calls, geno_numeric, genotype_matrix)
gc()

all_residuals <- list()
all_residual_stats <- list()
all_original_mtas <- list()
all_rint_mtas <- list()
run_summaries <- list()

for (i in seq_len(nrow(manifest))) {
  info <- manifest[i, ]
  run_dir <- file.path(analysis_dir, info$run_name)
  input_dir <- file.path(run_dir, "inputs")
  result_dir <- file.path(run_dir, "RINT_GWAS_results")
  if (force_gwas && dir.exists(result_dir)) {
    unlink(result_dir, recursive = TRUE, force = TRUE)
  }
  dir.create(input_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)

  message("Preparing ", info$run_name, " ...")
  marker <- fread(
    info$marker_file, data.table = FALSE, check.names = FALSE,
    na.strings = character()
  )
  ids <- fix_id(names(marker)[-(1:3)])
  if (nrow(marker) != 5302 || length(unique(ids)) != 372) {
    stop(info$run_name, ": expected 5,302 markers and 372 unique accessions.")
  }
  names(marker)[-(1:3)] <- ids

  phenotype <- fread(info$pheno_file, data.table = FALSE)
  names(phenotype)[1:2] <- c("id", "FVR_adjusted")
  phenotype$id <- fix_id(phenotype$id)
  phenotype$FVR_adjusted <- as.numeric(phenotype$FVR_adjusted)
  pcs <- read_pcs(info$pca_file)

  if (!setequal(ids, phenotype$id) || !setequal(ids, pcs$id)) {
    stop(info$run_name, ": IDs differ among marker, phenotype, and PCA files.")
  }
  phenotype <- phenotype[match(ids, phenotype$id), , drop = FALSE]
  pcs <- pcs[match(ids, pcs$id), , drop = FALSE]
  phenotype$FVR_RINT <- rint(phenotype$FVR_adjusted)

  marker_file <- file.path(input_dir, "marker_5302.csv")
  pheno_file <- file.path(input_dir, "pheno_FVR_RINT.csv")
  pca_file <- file.path(input_dir, "pca_PC1_PC4.csv")

  fwrite(marker, marker_file, quote = FALSE, na = "N")
  fwrite(phenotype[, c("id", "FVR_RINT")], pheno_file, quote = FALSE)
  pca_out <- rbind(
    c("<PCA>", rep("", 4)),
    c("<ID>", paste0("PC", 1:4)),
    as.matrix(pcs[, c("id", paste0("PC", 1:4))])
  )
  write.table(
    pca_out, pca_file, sep = ",", row.names = FALSE, col.names = FALSE,
    quote = FALSE
  )

  # Null genomic models for residual diagnostics.
  G_sub <- G[ids, ids, drop = FALSE]
  model_data <- merge(phenotype, pcs, by = "id", sort = FALSE)
  model_data <- model_data[match(ids, model_data$id), , drop = FALSE]
  model_data$id <- factor(model_data$id, levels = ids)

  for (scale_name in c("Adjusted FVR", "Rank-normalized FVR")) {
    model_data$y <- if (scale_name == "Adjusted FVR") {
      model_data$FVR_adjusted
    } else {
      model_data$FVR_RINT
    }
    null_model <- sommer::mmer(
      fixed = y ~ PC1 + PC2 + PC3 + PC4,
      random = ~ vsr(id, Gu = G_sub),
      rcov = ~ units,
      data = model_data,
      verbose = FALSE
    )
    residual <- as.numeric(null_model$residuals)
    shapiro <- shapiro.test(residual)
    all_residuals[[length(all_residuals) + 1]] <- data.frame(
      Day = info$day, Environment = info$environment,
      Phenotype_scale = scale_name, Residual = residual
    )
    all_residual_stats[[length(all_residual_stats) + 1]] <- data.frame(
      Day = info$day, Environment = info$environment,
      Phenotype_scale = scale_name, n = length(residual),
      Mean = mean(residual), SD = sd(residual),
      Skewness = skewness_value(residual),
      Excess_kurtosis = excess_kurtosis(residual),
      Shapiro_W = unname(shapiro$statistic), Shapiro_p = shapiro$p.value
    )
  }

  final_file <- file.path(result_dir, "1_Final result.csv")
  if (!file.exists(final_file)) {
    message("Running rank-normalized mrMLM GWAS for ", info$run_name, " ...")
    old_wd <- getwd()
    setwd(run_dir)
    tryCatch(
      mrMLM(
        fileGen = file.path("inputs", "marker_5302.csv"),
        filePhe = file.path("inputs", "pheno_FVR_RINT.csv"),
        fileKin = NULL,
        filePS = file.path("inputs", "pca_PC1_PC4.csv"),
        PopStrType = "PCA",
        fileCov = NULL,
        Genformat = "Cha",
        method = c("mrMLM", "FASTmrMLM", "FASTmrEMMA", "pLARmEB",
                   "ISIS EM-BLASSO"),
        Likelihood = "REML",
        trait = 1,
        SearchRadius = 25,
        CriLOD = 3,
        SelectVariable = 50,
        Bootstrap = FALSE,
        DrawPlot = TRUE,
        dir = paste0("RINT_GWAS_results", .Platform$file.sep),
        PC = FALSE,
        RAM = 4
      ),
      finally = setwd(old_wd)
    )
  }
  if (!file.exists(final_file)) stop(info$run_name, ": transformed GWAS did not produce 1_Final result.csv.")

  # mrMLM's TIFF output is 28,000 pixels wide and can exceed 1 GB per run.
  # On macOS, keep a practical 4,000-pixel PNG copy and remove only the
  # oversized TIFF generated by this script.
  sips <- Sys.which("sips")
  if (nzchar(sips)) {
    for (plot_name in c("1_Manhattan plot", "1_qq plot")) {
      tiff_file <- file.path(result_dir, paste0(plot_name, ".tiff"))
      png_file <- file.path(result_dir, paste0(plot_name, ".png"))
      if (file.exists(tiff_file)) {
        status <- system2(
          sips,
          c("-Z", "4000", "-s", "format", "png", tiff_file, "--out", png_file),
          stdout = FALSE, stderr = FALSE
        )
        if (status == 0 && file.exists(png_file) && file.info(png_file)$size > 0) {
          unlink(tiff_file)
        }
      }
    }
  }

  original_mtas <- read_unique_mtas(
    info$original_result, info$day, info$environment, "Original adjusted FVR"
  )
  rint_mtas <- read_unique_mtas(
    final_file, info$day, info$environment, "Rank-normalized adjusted FVR"
  )
  original_to_rint <- nearest_distances(original_mtas, rint_mtas)
  rint_to_original <- nearest_distances(rint_mtas, original_mtas)

  write.csv(original_mtas, file.path(run_dir, "Original_unique_MTAs.csv"), row.names = FALSE)
  write.csv(rint_mtas, file.path(run_dir, "RINT_unique_MTAs.csv"), row.names = FALSE)
  write.csv(original_to_rint, file.path(run_dir, "Original_to_RINT_nearest.csv"), row.names = FALSE)
  write.csv(rint_to_original, file.path(run_dir, "RINT_to_Original_nearest.csv"), row.names = FALSE)

  all_original_mtas[[i]] <- original_mtas
  all_rint_mtas[[i]] <- rint_mtas

  exact_shared <- sum(original_to_rint$Exact_match, na.rm = TRUE)
  nearby_nonexact_original <- sum(
    original_to_rint$Within_250kb & !original_to_rint$Exact_match, na.rm = TRUE
  )
  nearby_nonexact_rint <- sum(
    rint_to_original$Within_250kb & !rint_to_original$Exact_match, na.rm = TRUE
  )
  original_major <- original_mtas[original_mtas$Number_of_methods >= 2, , drop = FALSE]
  rint_major <- rint_mtas[rint_mtas$Number_of_methods >= 2, , drop = FALSE]
  major_compare <- nearest_distances(original_major, rint_major)

  run_summaries[[i]] <- data.frame(
    Day = info$day, Environment = info$environment,
    Accessions = length(ids), Markers = nrow(marker), PCs = 4,
    Original_unique_MTAs = nrow(original_mtas),
    RINT_unique_MTAs = nrow(rint_mtas),
    Exact_shared_MTAs = exact_shared,
    Original_MTAs_recovered_within_250kb = sum(original_to_rint$Within_250kb, na.rm = TRUE),
    RINT_MTAs_within_250kb_of_original = sum(rint_to_original$Within_250kb, na.rm = TRUE),
    Original_nearby_nonexact = nearby_nonexact_original,
    RINT_nearby_nonexact = nearby_nonexact_rint,
    Original_multimodel_MTAs = nrow(original_major),
    RINT_multimodel_MTAs = nrow(rint_major),
    Exact_shared_multimodel_MTAs = sum(major_compare$Exact_match, na.rm = TRUE),
    Original_multimodel_recovered_within_250kb = sum(major_compare$Within_250kb, na.rm = TRUE)
  )

  writeLines(
    c(
      paste("Run:", info$run_name),
      "Phenotype: augmented-RCBD-adjusted FVR means",
      "Sensitivity phenotype: rank-based inverse-normal transformed adjusted FVR",
      "Accessions: 372", "Markers: 5302", "Population covariates: PC1-PC4",
      "Missing genotype calls were passed to mrMLM without manual imputation."
    ),
    file.path(run_dir, "README.txt")
  )
  rm(marker, G_sub)
  gc()
}

residuals_all <- do.call(rbind, all_residuals)
residual_stats <- do.call(rbind, all_residual_stats)
original_all <- do.call(rbind, all_original_mtas)
rint_all <- do.call(rbind, all_rint_mtas)
summary_all <- do.call(rbind, run_summaries)

write.csv(residuals_all, file.path(analysis_dir, "Null_model_residuals.csv"), row.names = FALSE)
write.csv(residual_stats, file.path(analysis_dir, "Null_model_residual_diagnostics.csv"), row.names = FALSE)
write.csv(original_all, file.path(analysis_dir, "All_original_FVR_MTAs.csv"), row.names = FALSE)
write.csv(rint_all, file.path(analysis_dir, "All_RINT_FVR_MTAs.csv"), row.names = FALSE)
write.csv(summary_all, file.path(analysis_dir, "Original_vs_RINT_GWAS_summary.csv"), row.names = FALSE)

# Overall comparisons are summed within environment-by-timepoint analyses.
overall <- data.frame(
  Comparison = c(
    "Original unique MTAs", "RINT unique MTAs", "Exact shared MTAs",
    "Original MTAs recovered within 250 kb", "RINT MTAs within 250 kb of original",
    "Original multi-model MTAs", "RINT multi-model MTAs",
    "Exact shared multi-model MTAs",
    "Original multi-model MTAs recovered within 250 kb"
  ),
  Count = c(
    sum(summary_all$Original_unique_MTAs), sum(summary_all$RINT_unique_MTAs),
    sum(summary_all$Exact_shared_MTAs),
    sum(summary_all$Original_MTAs_recovered_within_250kb),
    sum(summary_all$RINT_MTAs_within_250kb_of_original),
    sum(summary_all$Original_multimodel_MTAs),
    sum(summary_all$RINT_multimodel_MTAs),
    sum(summary_all$Exact_shared_multimodel_MTAs),
    sum(summary_all$Original_multimodel_recovered_within_250kb)
  )
)
write.csv(overall, file.path(analysis_dir, "Overall_MTA_comparison.csv"), row.names = FALSE)

residuals_all$Panel <- paste0(
  residuals_all$Day, " DAS, ", residuals_all$Environment
)
residuals_all$Panel <- factor(
  residuals_all$Panel,
  levels = c("15 DAS, Control", "15 DAS, Fe-deficiency",
             "28 DAS, Control", "28 DAS, Fe-deficiency",
             "45 DAS, Control", "45 DAS, Fe-deficiency")
)

qq_plot <- ggplot(residuals_all, aes(sample = Residual, color = Phenotype_scale)) +
  stat_qq(alpha = 0.55, size = 1.1) +
  stat_qq_line(linewidth = 0.6) +
  facet_wrap(~ Panel, ncol = 2, scales = "free") +
  scale_color_manual(values = c("Adjusted FVR" = "#D55E00", "Rank-normalized FVR" = "#0072B2")) +
  labs(x = "Theoretical normal quantiles", y = "Null-model residual quantiles", color = NULL) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), strip.background = element_blank(),
        strip.text = element_text(face = "bold"), legend.position = "bottom")

ggsave(file.path(analysis_dir, "Null_model_residual_QQ_plots.png"), qq_plot,
       width = 9, height = 10, dpi = 400, bg = "white")
ggsave(file.path(analysis_dir, "Null_model_residual_QQ_plots.pdf"), qq_plot,
       width = 9, height = 10, bg = "white")

hist_plot <- ggplot(residuals_all, aes(Residual, fill = Phenotype_scale)) +
  geom_histogram(aes(y = after_stat(density)), bins = 25, alpha = 0.45,
                 position = "identity") +
  geom_density(alpha = 0.25, linewidth = 0.6) +
  facet_wrap(~ Panel, ncol = 2, scales = "free") +
  scale_fill_manual(values = c("Adjusted FVR" = "#D55E00", "Rank-normalized FVR" = "#0072B2")) +
  labs(x = "Null-model residual", y = "Density", fill = NULL) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), strip.background = element_blank(),
        strip.text = element_text(face = "bold"), legend.position = "bottom")

ggsave(file.path(analysis_dir, "Null_model_residual_distributions.png"), hist_plot,
       width = 9, height = 10, dpi = 400, bg = "white")
ggsave(file.path(analysis_dir, "Null_model_residual_distributions.pdf"), hist_plot,
       width = 9, height = 10, bg = "white")

capture.output(sessionInfo(), file = file.path(analysis_dir, "sessionInfo.txt"))
writeLines(
  c(
    "FVR rank-based inverse-normal GWAS sensitivity analysis",
    "",
    "Each transformed GWAS retained the original 372 accessions, 5,302 markers,",
    "PC1-PC4 covariates, mrMLM models, REML fitting, and LOD >= 3 threshold.",
    "The only phenotype change was the rank-based inverse-normal transformation.",
    "Null-model residual diagnostics used PC1-PC4 and a genomic relationship",
    "random effect constructed from the same 5,302-marker panel."
  ),
  file.path(analysis_dir, "README.txt")
)

message("Finished. Results saved in: ", analysis_dir)
print(summary_all, row.names = FALSE)
print(overall, row.names = FALSE)
