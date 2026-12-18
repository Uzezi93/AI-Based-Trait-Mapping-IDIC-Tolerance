# ============================================================
# mrMLM GWAS for weighted CV adjusted means
# Days 15, 28, and 45 under control and Fe-deficiency conditions
# ============================================================

library(mrMLM)
library(tidyverse)
library(readr)

# mrMLM uses parallel::detectCores() internally. On some managed systems this
# can return NA, which stops the analysis. Use two cores only in that case.
if (is.na(parallel::detectCores())) {
  mrmlm_imports <- parent.env(asNamespace("mrMLM"))
  unlockBinding("detectCores", mrmlm_imports)
  assign("detectCores", function(...) 2L, envir = mrmlm_imports)
  lockBinding("detectCores", mrmlm_imports)
}


# ------------------------------------------------------------
# File locations
# ------------------------------------------------------------

revision_folder <- paste0(
  "/Users/uzeziokinedo/Documents/Paper_Submissions/",
  "Plant_genome_figures/Plant_Phenome_Revision"
)

weighted_means_folder <- file.path(
  revision_folder,
  "Weighted CV Score Adjusted Means and LSD"
)

output_folder <- file.path(revision_folder, "GWAS_Weighted_CV_Score")
dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)

# This file supplies the established ENTRY_NO-to-IRIS accession mapping.
# Its old CV values are not used in the weighted-score GWAS.
id_lookup_file <- paste0(
  "/Users/uzeziokinedo/Documents/3K_Minicore_seed_scan/",
  "augmentedRCBD_results/split_by_group/",
  "CV_Score_Control_Day15_adjusted_values.csv"
)


# ------------------------------------------------------------
# Six GWAS runs and their corresponding OneDrive input files
# ------------------------------------------------------------

gwas_runs <- tibble::tribble(
  ~run_name,          ~day, ~condition,  ~environment,     ~phenotype_file,                                           ~marker_file,                                                                                                                                                                                ~pca_file,
  "Day_15_Control",     15, "Control",   "Control",        file.path(weighted_means_folder, "Day_15_Control_Weighted_CV_Adjusted_Means.csv"),   "/Users/uzeziokinedo/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_15_Data/Day_15_Data/Control/Day_15_Control_CV_Adjusted/marker.csv",                                  "/Users/uzeziokinedo/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_15_Data/Day_15_Data/Control/Day_15_Control_CV_Adjusted/pca.csv",
  "Day_15_Treatment",   15, "Treatment", "Fe-deficiency", file.path(weighted_means_folder, "Day_15_Treatment_Weighted_CV_Adjusted_Means.csv"), "/Users/uzeziokinedo/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_15_Data/Day_15_Data/Treatment/Day_15_Treatment_CV_Adjusted/marker.csv",                              "/Users/uzeziokinedo/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_15_Data/Day_15_Data/Treatment/Day_15_Treatment_CV_Adjusted/pca.csv",
  "Day_28_Control",     28, "Control",   "Control",        file.path(weighted_means_folder, "Day_28_Control_Weighted_CV_Adjusted_Means.csv"),   "/Users/uzeziokinedo/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_28_Data_Corrected 2/Control/Day_28_Control_CV_Adjusted/Haplopheno/marker.csv",                   "/Users/uzeziokinedo/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_28_Data_Corrected 2/Control/Day_28_Control_CV_Adjusted/Haplopheno/pca.csv",
  "Day_28_Treatment",   28, "Treatment", "Fe-deficiency", file.path(weighted_means_folder, "Day_28_Treatment_Weighted_CV_Adjusted_Means.csv"), "/Users/uzeziokinedo/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_28_Data_Corrected 2/Treatment/Day_28_Treatment_CV_Adjusted/Haplopheno/marker.csv",               "/Users/uzeziokinedo/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_28_Data_Corrected 2/Treatment/Day_28_Treatment_CV_Adjusted/Haplopheno/pca.csv",
  "Day_45_Control",     45, "Control",   "Control",        file.path(weighted_means_folder, "Day_45_Control_Weighted_CV_Adjusted_Means.csv"),   "/Users/uzeziokinedo/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_45_Data/Day_45_Data/Control/Day_45_Control_CV_Adjusted/marker.csv",                                  "/Users/uzeziokinedo/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_45_Data/Day_45_Data/Control/Day_45_Control_CV_Adjusted/pca.csv",
  "Day_45_Treatment",   45, "Treatment", "Fe-deficiency", file.path(weighted_means_folder, "Day_45_Treatment_Weighted_CV_Adjusted_Means.csv"), "/Users/uzeziokinedo/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_45_Data/Day_45_Data/Treatment/Day_45_Treatment_CV_Adjusted/marker.csv",                              "/Users/uzeziokinedo/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_45_Data/Day_45_Data/Treatment/Day_45_Treatment_CV_Adjusted/pca.csv"
)


# ------------------------------------------------------------
# Confirm that every input file exists before starting
# ------------------------------------------------------------

input_files <- c(
  id_lookup_file,
  gwas_runs$phenotype_file,
  gwas_runs$marker_file,
  gwas_runs$pca_file
)

missing_files <- input_files[!file.exists(input_files)]

if (length(missing_files) > 0) {
  stop(
    "These required input files were not found:\n",
    paste(missing_files, collapse = "\n")
  )
}


# ------------------------------------------------------------
# Standardize the rice accession IDs
# Final format: IRIS_313.11115
# ------------------------------------------------------------

fix_id <- function(x) {
  x <- trimws(as.character(x))
  x <- gsub("^IRIS 313-", "IRIS_313.", x)
  x <- gsub("^IRIS_313-", "IRIS_313.", x)
  x <- gsub("^IRIS_313\\.", "IRIS_313.", x)
  x
}


# ------------------------------------------------------------
# Read the established entry-number-to-accession lookup
# ------------------------------------------------------------

id_lookup <- read.csv(
  id_lookup_file,
  check.names = FALSE,
  colClasses = "character"
) %>%
  transmute(
    Entry_no = trimws(Entry_no),
    Accession_ID = fix_id(`ASSAY.ID`)
  ) %>%
  filter(
    !is.na(Entry_no), Entry_no != "",
    !is.na(Accession_ID), Accession_ID != ""
  ) %>%
  distinct(Entry_no, .keep_all = TRUE)

if (anyDuplicated(id_lookup$Entry_no)) {
  stop("The lookup contains duplicated entry numbers.")
}

if (anyDuplicated(id_lookup$Accession_ID)) {
  stop("The lookup contains duplicated accession IDs.")
}

cat("Accession lookup contains", nrow(id_lookup), "genotyped entries.\n")


# ------------------------------------------------------------
# Run one GWAS
# ------------------------------------------------------------

# Match weighted scores to the genotype and PCA inputs for the same day
# and environment before running the five GWAS methods.
run_one_gwas <- function(run_name, day, condition, environment,
                         phenotype_file, marker_file, pca_file) {

  cat("\n============================================================\n")
  cat("Starting:", run_name, "\n")
  cat("============================================================\n")

  run_folder <- file.path(output_folder, run_name)
  clean_input_folder <- file.path(run_folder, "clean_input")
  results_folder <- file.path(run_folder, "results")

  # Remove files from an earlier incomplete run before recreating this folder.
  if (dir.exists(run_folder)) {
    unlink(run_folder, recursive = TRUE, force = TRUE)
  }

  dir.create(clean_input_folder, recursive = TRUE, showWarnings = FALSE)
  dir.create(results_folder, recursive = TRUE, showWarnings = FALSE)


  # Read weighted adjusted means and attach the IRIS accession ID.
  weighted_means <- read.csv(
    phenotype_file,
    check.names = FALSE,
    colClasses = "character"
  ) %>%
    transmute(
      Entry_no = trimws(Treatment),
      Weighted_CV_Score_Adjusted = as.numeric(`Adjusted Means`)
    )

  unmapped_entries <- weighted_means %>%
    anti_join(id_lookup, by = "Entry_no")

  write_csv(
    unmapped_entries,
    file.path(run_folder, "excluded_unmapped_entries.csv")
  )

  pheno <- weighted_means %>%
    inner_join(id_lookup, by = "Entry_no") %>%
    filter(!is.na(Weighted_CV_Score_Adjusted)) %>%
    transmute(
      `X.Phenotype.` = Accession_ID,
      Weighted_CV_Score_Adjusted = Weighted_CV_Score_Adjusted
    ) %>%
    distinct(`X.Phenotype.`, .keep_all = TRUE)


  # Read the corresponding marker file from its OneDrive directory.
  marker <- read.csv(
    marker_file,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  if (ncol(marker) < 4) {
    stop(run_name, ": marker file has fewer than four columns.")
  }

  marker_info_columns <- names(marker)[1:3]
  names(marker)[-(1:3)] <- fix_id(names(marker)[-(1:3)])
  marker_ids <- names(marker)[-(1:3)]

  if (anyDuplicated(marker_ids)) {
    stop(run_name, ": duplicated accession IDs were found in the marker file.")
  }


  # The PCA files already use the mrMLM format:
  # row 1 = <PCA>; row 2 = <ID>, PC1, PC2, ...
  pca <- read.csv(
    pca_file,
    header = FALSE,
    skip = 2,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  names(pca) <- c("ID", paste0("PC", seq_len(ncol(pca) - 1)))

  pca <- pca %>%
    mutate(
      ID = fix_id(ID),
      across(starts_with("PC"), as.numeric)
    ) %>%
    distinct(ID, .keep_all = TRUE)


  # Keep only accessions present in the phenotype, marker, and PCA files.
  phenotype_ids <- pheno$`X.Phenotype.`
  pca_ids <- pca$ID

  common_ids <- Reduce(
    intersect,
    list(phenotype_ids, marker_ids, pca_ids)
  )

  # Preserve the marker-file accession order in all three inputs.
  common_ids <- marker_ids[marker_ids %in% common_ids]

  if (length(common_ids) == 0) {
    stop(run_name, ": no shared accession IDs were found.")
  }

  pheno_clean <- pheno %>%
    filter(`X.Phenotype.` %in% common_ids) %>%
    arrange(match(`X.Phenotype.`, common_ids))

  pca_clean <- pca %>%
    filter(ID %in% common_ids) %>%
    arrange(match(ID, common_ids))

  marker_clean <- marker %>%
    select(all_of(marker_info_columns), all_of(common_ids))

  stopifnot(identical(pheno_clean$`X.Phenotype.`, common_ids))
  stopifnot(identical(pca_clean$ID, common_ids))
  stopifnot(identical(names(marker_clean)[-(1:3)], common_ids))

  cat("Weighted means in source file:", nrow(weighted_means), "\n")
  cat("Ungenotyped checks excluded:", nrow(unmapped_entries), "\n")
  cat("Phenotypes linked to accession IDs:", nrow(pheno), "\n")
  cat("Final common accessions:", length(common_ids), "\n")
  cat("Markers:", nrow(marker_clean), "\n")


  # Count missing calls but leave them unchanged. With Genformat = "Cha",
  # mrMLM 5.0.1 handles calls other than A, T, C, or G internally as the
  # midpoint genotype. No markers are removed or manually imputed here.
  genotype_columns <- 4:ncol(marker_clean)
  genotype_matrix <- as.matrix(marker_clean[, genotype_columns, drop = FALSE])

  missing_calls <- is.na(genotype_matrix) |
    trimws(genotype_matrix) == "" |
    toupper(trimws(genotype_matrix)) == "N"

  missing_genotype_calls <- sum(missing_calls)
  total_genotype_calls <- length(genotype_matrix)
  missing_genotype_percent <- 100 * missing_genotype_calls / total_genotype_calls

  cat("Markers retained:", nrow(marker_clean), "\n")
  cat("Missing genotype calls passed to mrMLM:", missing_genotype_calls, "\n")
  cat("Missing genotype percentage:",
      round(missing_genotype_percent, 2), "%\n")


  # Save the aligned mrMLM input files.
  phenotype_output <- file.path(clean_input_folder, "pheno_clean.csv")
  marker_output <- file.path(clean_input_folder, "marker_clean.csv")
  pca_output <- file.path(clean_input_folder, "pca_clean.csv")

  write.csv(
    pheno_clean,
    phenotype_output,
    row.names = FALSE,
    quote = FALSE
  )

  write.csv(
    marker_clean,
    marker_output,
    row.names = FALSE,
    quote = FALSE
  )

  pca_mrmlm <- rbind(
    c("<PCA>", rep("", ncol(pca_clean) - 1)),
    c("<ID>", names(pca_clean)[-1]),
    as.matrix(pca_clean)
  )

  write.table(
    pca_mrmlm,
    pca_output,
    sep = ",",
    row.names = FALSE,
    col.names = FALSE,
    quote = FALSE
  )


  # Save an input summary before running the analysis.
  input_summary <- tibble(
    Run = run_name,
    Day = day,
    Condition = condition,
    Environment = environment,
    Weighted_mean_rows = nrow(weighted_means),
    Ungenotyped_checks_excluded = nrow(unmapped_entries),
    Final_accessions = length(common_ids),
    Marker_count = nrow(marker_clean),
    Missing_genotype_calls = missing_genotype_calls,
    Missing_genotype_percent = round(missing_genotype_percent, 2),
    Missing_genotypes_imputed = 0L
  )

  write_csv(input_summary, file.path(run_folder, "input_summary.csv"))


  # Run mrMLM from this analysis folder so every generated file stays
  # inside its own Day x Condition directory.
  starting_directory <- getwd()
  setwd(run_folder)

  gwas_error <- NULL

  tryCatch(
    {
      mrMLM(
        fileGen        = "clean_input/marker_clean.csv",
        filePhe        = "clean_input/pheno_clean.csv",
        fileKin        = NULL,
        filePS         = "clean_input/pca_clean.csv",
        PopStrType     = "PCA",
        fileCov        = NULL,
        Genformat      = "Cha",
        method         = c(
          "mrMLM",
          "FASTmrMLM",
          "FASTmrEMMA",
          "pLARmEB",
          "ISIS EM-BLASSO"
        ),
        Likelihood     = "REML",
        trait          = 1,
        SearchRadius   = 25,
        CriLOD         = 3,
        SelectVariable = 50,
        Bootstrap      = FALSE,
        DrawPlot       = TRUE,
        Plotformat     = "png",
        dir            = "results/",
        PC             = FALSE,
        RAM            = 4
      )
    },
    error = function(e) {
      gwas_error <<- conditionMessage(e)
    }
  )

  setwd(starting_directory)

  if (!is.null(gwas_error)) {
    writeLines(gwas_error, file.path(run_folder, "GWAS_ERROR.txt"))

    return(
      input_summary %>%
        mutate(Status = "Failed", MTAs = NA_integer_, Message = gwas_error)
    )
  }


  # Summarize the final results from all five mrMLM methods.
  final_file <- file.path(results_folder, "1_Final result.csv")

  if (!file.exists(final_file)) {
    message_text <- "GWAS completed, but 1_Final result.csv was not produced."
    writeLines(message_text, file.path(run_folder, "GWAS_WARNING.txt"))

    return(
      input_summary %>%
        mutate(Status = "No final result", MTAs = 0L, Message = message_text)
    )
  }

  final_results <- read_csv(final_file, show_col_types = FALSE)

  required_result_columns <- c(
    "Trait name", "Method", "RS#", "Chromosome",
    "Marker position (bp)", "QTN effect", "LOD score"
  )

  if (!all(required_result_columns %in% names(final_results))) {
    message_text <- paste(
      "mrMLM did not produce a valid final-results table.",
      "Review the console output and intermediate files."
    )
    writeLines(message_text, file.path(run_folder, "GWAS_WARNING.txt"))

    return(
      input_summary %>%
        mutate(Status = "Invalid final result", MTAs = 0L, Message = message_text)
    )
  }

  identified_mtas <- final_results %>%
    fill(`Trait name`, .direction = "down") %>%
    select(
      `Trait name`,
      Method,
      `RS#`,
      Chromosome,
      `Marker position (bp)`,
      `QTN effect`,
      `LOD score`
    ) %>%
    filter(!is.na(Method), Method != "") %>%
    mutate(
      `QTN effect` = as.numeric(`QTN effect`),
      `LOD score` = as.numeric(`LOD score`)
    ) %>%
    group_by(
      `Trait name`,
      `RS#`,
      Chromosome,
      `Marker position (bp)`
    ) %>%
    summarise(
      Methods = paste(sort(unique(Method)), collapse = ", "),
      Number_of_methods = n_distinct(Method),
      QTN_effect = round(mean(`QTN effect`, na.rm = TRUE), 4),
      LOD_score = round(mean(`LOD score`, na.rm = TRUE), 4),
      .groups = "drop"
    ) %>%
    transmute(
      Trait = "Weighted_CV_Score",
      Timepoint = paste0("Day_", day),
      Environment = environment,
      Condition = condition,
      Methods = Methods,
      Number_of_methods = Number_of_methods,
      RS = `RS#`,
      Chromosome = as.integer(Chromosome),
      Marker_position = as.numeric(`Marker position (bp)`),
      QTN_effect = QTN_effect,
      LOD_score = LOD_score
    ) %>%
    arrange(Chromosome, Marker_position)

  write_csv(
    identified_mtas,
    file.path(results_folder, "Identified_MTAs.csv")
  )

  cat("Completed:", run_name, "\n")
  cat("Unique MTAs:", nrow(identified_mtas), "\n")

  input_summary %>%
    mutate(
      Status = "Completed",
      MTAs = nrow(identified_mtas),
      Message = ""
    )
}


# ------------------------------------------------------------
# Run all six analyses
# ------------------------------------------------------------

run_summaries <- vector("list", nrow(gwas_runs))

for (i in seq_len(nrow(gwas_runs))) {
  run_summaries[[i]] <- run_one_gwas(
    run_name = gwas_runs$run_name[i],
    day = gwas_runs$day[i],
    condition = gwas_runs$condition[i],
    environment = gwas_runs$environment[i],
    phenotype_file = gwas_runs$phenotype_file[i],
    marker_file = gwas_runs$marker_file[i],
    pca_file = gwas_runs$pca_file[i]
  )
}

run_summary_table <- bind_rows(run_summaries)

write_csv(
  run_summary_table,
  file.path(output_folder, "Weighted_CV_GWAS_Run_Summary.csv")
)


# ------------------------------------------------------------
# Combine the identified MTAs from all completed runs
# ------------------------------------------------------------

mta_files <- file.path(
  output_folder,
  gwas_runs$run_name,
  "results",
  "Identified_MTAs.csv"
)

mta_files <- mta_files[file.exists(mta_files)]

if (length(mta_files) > 0) {
  all_identified_mtas <- map_dfr(
    mta_files,
    ~ read_csv(.x, show_col_types = FALSE)
  ) %>%
    arrange(Timepoint, Environment, Chromosome, Marker_position)

  write_csv(
    all_identified_mtas,
    file.path(output_folder, "All_Weighted_CV_Identified_MTAs.csv")
  )
} else {
  warning("No Identified_MTAs.csv files were produced.")
}

cat("\nAll requested GWAS runs have finished.\n")
cat("Output folder:\n", output_folder, "\n")

#-----------------------------------------------------------------------------
# Check for overlap in gwas hits between gwas with weighted CV score and unweighted CV score


unw_cv_day15_crtl <- read.csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_15_Data/Day_15_Data/Control/Day_15_Control_CV_Adjusted/GWAS_results/Identified_MTAs.csv")

unw_cv_day15_trtd <- read.csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_15_Data/Day_15_Data/Treatment/Day_15_Treatment_CV_Adjusted/new_results/1_Final result.csv")

unw_cv_day28_ctrl <- read.csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_28_Data_Corrected 2/Control/Day_28_Control_CV_Adjusted/Haplopheno/GWAS_results/Identified_MTAs.csv")

unw_cv_day28_trtd <- read.csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_28_Data_Corrected 2/Treatment/Day_28_Treatment_CV_Adjusted/identified_MTAs.csv")

unw_cv_day45_ctrl <- read.csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_45_Data/Day_45_Data/Control/Day_45_Control_CV_Adjusted/GWAS_results/Identified_MTAs.csv")

umw_cv_day45_trtd <- read.csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_45_Data/Day_45_Data/Treatment/Day_45_Treatment_CV_Adjusted/new_results/Identified_MTAs.csv")

# Load weighted cv GWAS identified MTAs

source(file.path(output_folder, "analyze_weighted_cv_mta_overlaps.R"))
