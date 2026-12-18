#!/usr/bin/env Rscript

# Direct sensitivity analysis for the original 372-accession GWAS.
#
# This script keeps the original phenotype, marker, PCA, accession, and GWAS
# settings. The only intended change is that genotype calls recorded as "N"
# are passed unchanged to mrMLM instead of being replaced beforehand.

suppressPackageStartupMessages(library(mrMLM))
options(stringsAsFactors = FALSE)

# mrMLM asks macOS for the number of available cores. In some managed
# sessions that check returns NA, so use two cores only when that happens.
if (is.na(parallel::detectCores())) {
  imports <- parent.env(asNamespace("mrMLM"))
  unlockBinding("detectCores", imports)
  assign("detectCores", function(...) 2L, envir = imports)
  lockBinding("detectCores", imports)
}

analysis_folder <- paste0(
  "/Users/uzeziokinedo/Documents/Paper_Submissions/",
  "Plant_genome_figures/Plant_Phenome_Revision/",
  "GWAS_372_No_Manual_Imputation"
)

manifest_file <- paste0(
  "/Users/uzeziokinedo/Documents/Paper_Submissions/",
  "Plant_genome_figures/Plant_Phenome_Revision/",
  "SNP_Based_Genomic_Heritability/analysis_input_manifest.csv"
)

dir.create(analysis_folder, recursive = TRUE, showWarnings = FALSE)
manifest <- read.csv(manifest_file, check.names = FALSE)

safe_name <- function(x) gsub("[^A-Za-z0-9]+", "_", x)
manifest$run_name <- paste0(
  "Day_", manifest$day, "_", safe_name(manifest$environment), "_",
  safe_name(manifest$trait)
)

find_old_result <- function(input_dir, pheno_file) {
  candidates <- unique(c(
    file.path(dirname(pheno_file), "1_Final result.csv"),
    file.path(input_dir, "new_results", "1_Final result.csv"),
    file.path(input_dir, "GWAS_results", "1_Final result.csv"),
    file.path(input_dir, "Haplopheno", "GWAS_results", "1_Final result.csv")
  ))
  hits <- candidates[file.exists(candidates)]
  if (length(hits) == 0) return(NA_character_)
  hits[1]
}

manifest$old_final_result <- mapply(
  find_old_result, manifest$input_dir, manifest$pheno_file,
  USE.NAMES = FALSE
)

required <- unlist(manifest[, c("pheno_file", "pca_file", "marker_file")])
missing_files <- required[!file.exists(required)]
if (length(missing_files) > 0) {
  stop("Missing source files:\n", paste(missing_files, collapse = "\n"))
}
if (any(is.na(manifest$old_final_result))) {
  stop("A previous GWAS result could not be located.")
}

write.csv(
  manifest[, c("run_name", "trait", "day", "environment", "pheno_file",
               "pca_file", "marker_file", "old_final_result")],
  file.path(analysis_folder, "analysis_manifest.csv"),
  row.names = FALSE
)

count_input <- function(row, run_folder) {
  marker <- read.csv(row$marker_file, check.names = FALSE,
                     colClasses = "character", na.strings = character())
  pheno <- read.csv(row$pheno_file, check.names = FALSE,
                    stringsAsFactors = FALSE)

  fix_id <- function(x) {
    x <- trimws(as.character(x))
    x <- gsub("^IRIS 313-", "IRIS_313.", x)
    x <- gsub("^IRIS_313-", "IRIS_313.", x)
    x
  }

  if (ncol(marker) < 4) stop(row$run_name, ": invalid marker file.")
  calls <- as.matrix(marker[, -(1:3), drop = FALSE])
  missing <- is.na(calls) | trimws(calls) == "" |
    toupper(trimws(calls)) == "N"

  marker_ids <- fix_id(names(marker)[-(1:3)])
  pheno_ids <- fix_id(pheno[[1]])

  # The PCA file has two header rows: <PCA>, then <ID>, PC1, ...
  pca_table <- read.csv(row$pca_file, header = FALSE, skip = 2,
                        check.names = FALSE, stringsAsFactors = FALSE)
  pca_ids <- fix_id(pca_table[[1]])

  if (length(marker_ids) != 372 || length(unique(marker_ids)) != 372) {
    stop(row$run_name, ": marker file does not contain 372 unique accessions.")
  }
  if (length(unique(pheno_ids)) != 372) {
    stop(row$run_name, ": phenotype file does not contain 372 unique accessions.")
  }
  if (length(unique(pca_ids)) != 372) {
    stop(row$run_name, ": PCA file does not contain 372 unique accessions.")
  }
  if (!setequal(marker_ids, pheno_ids) || !setequal(marker_ids, pca_ids)) {
    stop(row$run_name, ": accession IDs differ among marker, phenotype, and PCA files.")
  }

  # Reorder all three files to the marker order, following the cleaning step
  # used for the original GWAS. This changes ID punctuation/order only.
  names(marker)[-(1:3)] <- marker_ids
  pheno[[1]] <- pheno_ids
  pca_table[[1]] <- pca_ids
  pheno <- pheno[match(marker_ids, pheno[[1]]), , drop = FALSE]
  pca_table <- pca_table[match(marker_ids, pca_table[[1]]), , drop = FALSE]

  input_dir <- file.path(run_folder, "original_inputs")
  dir.create(input_dir, recursive = TRUE, showWarnings = FALSE)
  write.table(marker, file.path(input_dir, "marker.csv"), sep = ",",
              row.names = FALSE, col.names = TRUE, quote = FALSE, na = "N")
  write.table(pheno, file.path(input_dir, "pheno.csv"), sep = ",",
              row.names = FALSE, col.names = TRUE, quote = FALSE)
  pca_out <- rbind(
    c("<PCA>", rep("", ncol(pca_table) - 1)),
    c("<ID>", paste0("PC", seq_len(ncol(pca_table) - 1))),
    as.matrix(pca_table)
  )
  write.table(pca_out, file.path(input_dir, "pca.csv"), sep = ",",
              row.names = FALSE, col.names = FALSE, quote = FALSE)

  out <- data.frame(
    Run = row$run_name,
    Trait = row$trait,
    Day = row$day,
    Environment = row$environment,
    Accessions = length(marker_ids),
    Markers = nrow(marker),
    PCA_covariates_in_original_file = ncol(pca_table) - 1,
    Total_genotype_calls = length(calls),
    N_or_missing_calls_passed_to_mrMLM = sum(missing),
    Missing_percent = 100 * sum(missing) / length(calls),
    Manually_imputed_calls = 0,
    stringsAsFactors = FALSE
  )
  write.csv(out, file.path(run_folder, "input_audit.csv"), row.names = FALSE)
  out
}

empty_mta_table <- function() {
  data.frame(
    Trait = character(), Day = integer(), Environment = character(),
    RS = character(), Chromosome = integer(), Marker_position = numeric(),
    Methods = character(), Number_of_methods = integer(),
    Mean_effect = numeric(), Mean_LOD = numeric()
  )
}

# Group the final hits by chromosome and position, then count how many
# GWAS methods reported each locus.
summarize_mtas <- function(final_file, row, output_file) {
  raw <- readLines(final_file, warn = FALSE)
  meaningful <- gsub("[\" ,[:space:]]", "", raw)
  if (length(raw) == 0 || all(meaningful == "")) {
    out <- empty_mta_table()
    write.csv(out, output_file, row.names = FALSE)
    return(out)
  }

  x <- read.csv(final_file, check.names = FALSE, stringsAsFactors = FALSE)
  x <- x[!is.na(x$Method) & trimws(x$Method) != "", ]
  if (nrow(x) == 0) {
    out <- empty_mta_table()
    write.csv(out, output_file, row.names = FALSE)
    return(out)
  }

  x$Chromosome <- as.integer(trimws(x$Chromosome))
  x$Position <- as.numeric(trimws(x$`Marker position (bp)`))
  x$Effect <- as.numeric(trimws(x$`QTN effect`))
  x$LOD <- as.numeric(trimws(x$`LOD score`))
  x$RS <- trimws(as.character(x$`RS#`))
  groups <- split(seq_len(nrow(x)), paste(x$Chromosome, x$Position, sep = ":"))

  out <- do.call(rbind, lapply(groups, function(ii) {
    data.frame(
      Trait = row$trait,
      Day = row$day,
      Environment = row$environment,
      RS = paste(sort(unique(x$RS[ii])), collapse = ";"),
      Chromosome = x$Chromosome[ii[1]],
      Marker_position = x$Position[ii[1]],
      Methods = paste(sort(unique(x$Method[ii])), collapse = "; "),
      Number_of_methods = length(unique(x$Method[ii])),
      Mean_effect = mean(x$Effect[ii], na.rm = TRUE),
      Mean_LOD = mean(x$LOD[ii], na.rm = TRUE)
    )
  }))
  row.names(out) <- NULL
  out <- out[order(out$Chromosome, out$Marker_position), ]
  write.csv(out, output_file, row.names = FALSE)
  out
}

run_one <- function(row) {
  run_folder <- file.path(analysis_folder, row$run_name)
  result_folder <- file.path(run_folder, "results")
  complete_file <- file.path(run_folder, "RUN_COMPLETE.txt")
  mta_file <- file.path(result_folder, "Identified_MTAs.csv")

  if (file.exists(complete_file) && file.exists(mta_file)) {
    cat("Skipping completed run:", row$run_name, "\n")
    return(read.csv(file.path(run_folder, "run_summary.csv")))
  }

  if (dir.exists(run_folder)) unlink(run_folder, recursive = TRUE, force = TRUE)
  dir.create(result_folder, recursive = TRUE, showWarnings = FALSE)
  cat("\nRunning", row$run_name, "\n")
  audit <- count_input(row, run_folder)

  old_wd <- getwd()
  setwd(run_folder)
  on.exit(setwd(old_wd), add = TRUE)

  error_message <- NULL
  tryCatch(
    mrMLM(
      fileGen = "original_inputs/marker.csv",
      filePhe = "original_inputs/pheno.csv",
      fileKin = NULL,
      filePS = "original_inputs/pca.csv",
      PopStrType = "PCA",
      fileCov = NULL,
      Genformat = "Cha",
      method = c("mrMLM", "FASTmrMLM", "FASTmrEMMA", "pLARmEB",
                 "ISIS EM-BLASSO"),
      Likelihood = "REML",
      trait = 1,
      SearchRadius = 25,
      # Use the same final LOD cutoff for all five methods.
      CriLOD = 3,
      SelectVariable = 50,
      Bootstrap = FALSE,
      DrawPlot = FALSE,
      dir = "results/",
      PC = FALSE,
      RAM = 4
    ),
    error = function(e) error_message <<- conditionMessage(e)
  )
  setwd(old_wd)

  final_file <- file.path(result_folder, "1_Final result.csv")
  if (!is.null(error_message) || !file.exists(final_file)) {
    if (is.null(error_message)) error_message <- "1_Final result.csv was not produced."
    writeLines(error_message, file.path(run_folder, "GWAS_ERROR.txt"))
    status <- cbind(audit, Status = "Failed", Unique_MTAs = NA,
                    Message = error_message)
  } else {
    mtas <- summarize_mtas(final_file, row, mta_file)
    status <- cbind(audit, Status = "Completed", Unique_MTAs = nrow(mtas),
                    Message = "")
    writeLines(as.character(Sys.time()), complete_file)
  }
  write.csv(status, file.path(run_folder, "run_summary.csv"), row.names = FALSE)
  status
}

requested <- Sys.getenv("GWAS_RUN_INDEX", unset = "")
if (requested == "") {
  indices <- seq_len(nrow(manifest))
} else {
  indices <- as.integer(strsplit(requested, ",", fixed = TRUE)[[1]])
  if (any(is.na(indices)) || any(indices < 1 | indices > nrow(manifest))) {
    stop("GWAS_RUN_INDEX contains an invalid row number.")
  }
}

invisible(lapply(indices, function(i) run_one(manifest[i, , drop = FALSE])))

summary_files <- file.path(analysis_folder, manifest$run_name, "run_summary.csv")
summary_files <- summary_files[file.exists(summary_files)]
if (length(summary_files) > 0) {
  combined <- do.call(rbind, lapply(summary_files, read.csv, check.names = FALSE))
  write.csv(combined, file.path(analysis_folder, "GWAS_372_Run_Summary.csv"),
            row.names = FALSE)
}

cat("\nFinished requested runs. Results are in:\n", analysis_folder, "\n")
