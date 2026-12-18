#!/usr/bin/env Rscript

# Test changes in chlorosis using the same 372 accessions as the main GWAS.
# Subtract the earlier adjusted score from the later score for each accession.
# Negative values mean less chlorosis; positive values mean more chlorosis.
# Run the five mrMLM methods separately for each interval and environment.

suppressPackageStartupMessages(library(mrMLM))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(tidyr))

options(stringsAsFactors = FALSE)

analysis_mode <- tolower(Sys.getenv("TEMPORAL_CV_MODE", "unweighted"))
is_weighted <- analysis_mode %in% c("weighted", "severity_weighted")
score_label <- if (is_weighted) "weighted CV score" else "CV score"
run_prefix <- if (is_weighted) "Weighted_CV_change" else "CV_change"
figure_stem <- if (is_weighted) {
  "S31_Temporal_weighted_CV_change_analysis"
} else {
  "S30_Temporal_CV_change_analysis"
}

if (is.na(parallel::detectCores())) {
  imports <- parent.env(asNamespace("mrMLM"))
  unlockBinding("detectCores", imports)
  assign("detectCores", function(...) 2L, envir = imports)
  lockBinding("detectCores", imports)
}

revision_root <- paste0(
  "~/Documents/Paper_Submissions/",
  "Plant_genome_figures/Plant_Phenome_Revision"
)
main_gwas <- file.path(revision_root, "GWAS_372_4845_Markers_PC1-PC4")
manifest_file <- file.path(main_gwas, "analysis_manifest.csv")
output_root <- file.path(
  revision_root,
  if (is_weighted) "Temporal_Weighted_CV_Change_GWAS" else "Temporal_CV_Change_GWAS"
)
dir.create(output_root, recursive = TRUE, showWarnings = FALSE)

marker_file <- paste0(
  "~/OneDrive - University of Massachusetts Boston/",
  "IRRI_South_Asia/Day_15_Data/Day_15_Data/Control/",
  "Day_15_Control_CV_Adjusted/marker.csv"
)
pca10_file <- paste0(
  "~/OneDrive - University of Massachusetts Boston/",
  "IRRI_South_Asia/Day_15_Data/Day_15_Data/Control/",
  "Day_15_Control_CV_Adjusted/pca.csv"
)
pca4_file <- file.path(output_root, "PCA_372_PC1-PC4.csv")

required <- c(marker_file, pca10_file)
if (!is_weighted) required <- c(manifest_file, required)
if (any(!file.exists(required))) {
  stop("Missing required files:\n", paste(required[!file.exists(required)], collapse = "\n"))
}

fix_id <- function(x) {
  x <- trimws(as.character(x))
  x <- gsub("^IRIS_313\\.", "IRIS_313-", x)
  x <- gsub("^IRIS 313-", "IRIS_313-", x)
  x
}

# -----------------------------------------------------------------------------
# Read the original 5,302-marker panel and create a PC1-PC4-only covariate file.
# -----------------------------------------------------------------------------
marker_header <- names(read.csv(marker_file, nrows = 1, check.names = FALSE))
marker_ids <- fix_id(marker_header[-(1:3)])
if (length(marker_ids) != 372 || anyDuplicated(marker_ids)) {
  stop("The original marker file does not contain 372 unique accessions.")
}

pca_raw <- read.csv(pca10_file, header = FALSE, skip = 2,
                    check.names = FALSE, stringsAsFactors = FALSE)
names(pca_raw) <- c("ID", paste0("PC", seq_len(ncol(pca_raw) - 1)))
pca_raw$ID <- fix_id(pca_raw$ID)
pca4 <- pca_raw[match(marker_ids, pca_raw$ID), c("ID", "PC1", "PC2", "PC3", "PC4")]
if (any(is.na(pca4$ID))) stop("PCA file lacks one or more marker-panel accessions.")
pca_mrmlm <- rbind(
  c("<PCA>", "", "", "", ""),
  c("<ID>", "PC1", "PC2", "PC3", "PC4"),
  as.matrix(pca4)
)
write.table(pca_mrmlm, pca4_file, sep = ",", row.names = FALSE,
            col.names = FALSE, quote = FALSE)

# -----------------------------------------------------------------------------
# Assemble adjusted CV values and calculate within-accession temporal changes.
# -----------------------------------------------------------------------------
if (is_weighted) {
  weighted_root <- file.path(revision_root, "GWAS_Weighted_CV_Score")
  cv_manifest <- data.frame(
    day = rep(c(15L, 28L, 45L), each = 2),
    environment = rep(c("Control", "Fe-deficiency"), 3),
    pheno_file = file.path(
      weighted_root,
      c("Day_15_Control", "Day_15_Treatment", "Day_28_Control",
        "Day_28_Treatment", "Day_45_Control", "Day_45_Treatment"),
      "clean_input", "pheno_clean.csv"
    )
  )
} else {
  manifest <- read.csv(manifest_file, check.names = FALSE)
  cv_manifest <- manifest %>%
    filter(trait == "CV score") %>%
    select(day, environment, pheno_file)
}

if (nrow(cv_manifest) != 6 || any(!file.exists(cv_manifest$pheno_file))) {
  stop("Expected six accessible adjusted-CV phenotype files.")
}

read_cv <- function(day, environment, pheno_file) {
  x <- read.csv(pheno_file, check.names = FALSE)
  if (ncol(x) < 2) stop("Malformed phenotype file: ", pheno_file)
  out <- data.frame(
    ID = fix_id(x[[1]]),
    CV = suppressWarnings(as.numeric(x[[2]])),
    Day = as.integer(day),
    Environment = environment
  )
  out <- out[!is.na(out$ID) & out$ID != "" & !is.na(out$CV), ]
  out <- out[!duplicated(out$ID), ]
  if (nrow(out) != 372 || !setequal(out$ID, marker_ids)) {
    stop("Phenotype file does not match the common 372 cohort: ", pheno_file)
  }
  out
}

cv_long <- bind_rows(lapply(seq_len(nrow(cv_manifest)), function(i) {
  read_cv(cv_manifest$day[i], cv_manifest$environment[i], cv_manifest$pheno_file[i])
}))
write.csv(cv_long, file.path(output_root, "adjusted_CV_values_372_long.csv"),
          row.names = FALSE)

intervals <- data.frame(
  Start_day = c(15L, 28L, 15L),
  End_day = c(28L, 45L, 45L),
  Interval = c("15-28 DAS", "28-45 DAS", "15-45 DAS")
)

changes <- bind_rows(lapply(unique(cv_long$Environment), function(env) {
  env_data <- cv_long %>% filter(Environment == env)
  bind_rows(lapply(seq_len(nrow(intervals)), function(i) {
    a <- env_data %>% filter(Day == intervals$Start_day[i]) %>% select(ID, Start_CV = CV)
    b <- env_data %>% filter(Day == intervals$End_day[i]) %>% select(ID, End_CV = CV)
    inner_join(a, b, by = "ID") %>%
      mutate(
        Environment = env,
        Start_day = intervals$Start_day[i],
        End_day = intervals$End_day[i],
        Interval = intervals$Interval[i],
        CV_change = End_CV - Start_CV,
        Direction = case_when(
          CV_change < 0 ~ "Recovery",
          CV_change > 0 ~ "Progression",
          TRUE ~ "No change"
        )
      )
  }))
}))

changes <- changes %>%
  mutate(
    Environment = factor(Environment, levels = c("Control", "Fe-deficiency")),
    Interval = factor(Interval, levels = intervals$Interval)
  )
write.csv(changes, file.path(output_root, "temporal_CV_change_scores_372.csv"),
          row.names = FALSE)

change_summary <- changes %>%
  group_by(Environment, Interval, Start_day, End_day) %>%
  summarise(
    N = n(),
    Mean_change = mean(CV_change),
    SD_change = sd(CV_change),
    SE_change = SD_change / sqrt(N),
    Lower95 = Mean_change - qt(0.975, N - 1) * SE_change,
    Upper95 = Mean_change + qt(0.975, N - 1) * SE_change,
    Median_change = median(CV_change),
    Recovery_N = sum(CV_change < 0),
    Progression_N = sum(CV_change > 0),
    Recovery_percent = 100 * Recovery_N / N,
    Progression_percent = 100 * Progression_N / N,
    Wilcoxon_P_vs_zero = suppressWarnings(wilcox.test(CV_change, mu = 0,
                                                       exact = FALSE)$p.value),
    .groups = "drop"
  )
# Adjust the change-distribution tests across the intervals and environments
# for the current score. This correction is separate from the GWAS cutoff.
change_summary$BH_P <- p.adjust(change_summary$Wilcoxon_P_vs_zero, method = "BH")
write.csv(change_summary, file.path(output_root, "temporal_CV_change_summary.csv"),
          row.names = FALSE)

# -----------------------------------------------------------------------------
# Six change-score GWAS runs.
# -----------------------------------------------------------------------------
run_manifest <- expand.grid(
  Environment = c("Control", "Fe-deficiency"),
  Interval = intervals$Interval,
  stringsAsFactors = FALSE
) %>%
  left_join(intervals, by = "Interval") %>%
  mutate(
    Run = paste0(
      run_prefix, "_", Start_day, "_to_", End_day, "_",
      gsub("[^A-Za-z0-9]+", "_", Environment)
    )
  )
write.csv(run_manifest, file.path(output_root, "change_GWAS_manifest.csv"),
          row.names = FALSE)

empty_mtas <- function() {
  data.frame(
    Environment = character(), Interval = character(), Start_day = integer(),
    End_day = integer(), RS = character(), Chromosome = integer(),
    Position = numeric(), Methods = character(), Number_of_methods = integer(),
    Mean_effect = numeric(), Mean_LOD = numeric()
  )
}

summarize_final <- function(final_file, meta) {
  if (!file.exists(final_file) || file.info(final_file)$size == 0) return(empty_mtas())
  x <- tryCatch(read.csv(final_file, check.names = FALSE), error = function(e) NULL)
  if (is.null(x) || nrow(x) == 0 || !"Method" %in% names(x)) return(empty_mtas())
  x <- x[!is.na(x$Method) & trimws(x$Method) != "", ]
  if (nrow(x) == 0) return(empty_mtas())
  x$Chromosome2 <- as.integer(trimws(x$Chromosome))
  x$Position2 <- as.numeric(trimws(x$`Marker position (bp)`))
  x$Effect2 <- as.numeric(trimws(x$`QTN effect`))
  x$LOD2 <- as.numeric(trimws(x$`LOD score`))
  x$RS2 <- trimws(as.character(x$`RS#`))
  groups <- split(seq_len(nrow(x)), paste(x$Chromosome2, x$Position2, sep = ":"))
  bind_rows(lapply(groups, function(ii) {
    data.frame(
      Environment = meta$Environment,
      Interval = meta$Interval,
      Start_day = meta$Start_day,
      End_day = meta$End_day,
      RS = paste(sort(unique(x$RS2[ii])), collapse = ";"),
      Chromosome = x$Chromosome2[ii[1]],
      Position = x$Position2[ii[1]],
      Methods = paste(sort(unique(x$Method[ii])), collapse = "; "),
      Number_of_methods = length(unique(x$Method[ii])),
      Mean_effect = mean(x$Effect2[ii], na.rm = TRUE),
      Mean_LOD = mean(x$LOD2[ii], na.rm = TRUE)
    )
  })) %>% arrange(Chromosome, Position)
}

run_one <- function(i) {
  meta <- run_manifest[i, ]
  run_dir <- file.path(output_root, meta$Run)
  result_dir <- file.path(run_dir, "results")
  final_file <- file.path(result_dir, "1_Final result.csv")
  mta_file <- file.path(run_dir, "Identified_MTAs.csv")
  done_file <- file.path(run_dir, "RUN_COMPLETE.txt")

  if (file.exists(done_file) && file.exists(mta_file)) {
    cat("Skipping completed run:", meta$Run, "\n")
    return(read.csv(mta_file, check.names = FALSE))
  }

  if (dir.exists(run_dir)) unlink(run_dir, recursive = TRUE, force = TRUE)
  dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
  d <- changes %>%
    filter(as.character(Environment) == meta$Environment,
           as.character(Interval) == meta$Interval) %>%
    select(ID, CV_change)
  d <- d[match(marker_ids, d$ID), ]
  if (nrow(d) != 372 || any(is.na(d$ID)) || any(is.na(d$CV_change))) {
    stop(meta$Run, ": incomplete change phenotype.")
  }
  pheno_file <- file.path(run_dir, "pheno_CV_change.csv")
  write.csv(data.frame(X.Phenotype. = d$ID, CV_change = d$CV_change,
                       check.names = FALSE), pheno_file, row.names = FALSE,
            quote = FALSE)

  old_wd <- getwd()
  setwd(run_dir)
  err <- NULL
  tryCatch(
    mrMLM(
      fileGen = marker_file,
      filePhe = basename(pheno_file),
      fileKin = NULL,
      filePS = pca4_file,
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
      DrawPlot = FALSE,
      dir = "results/",
      PC = FALSE,
      RAM = 4
    ),
    error = function(e) err <<- conditionMessage(e)
  )
  setwd(old_wd)
  if (!is.null(err) || !file.exists(final_file)) {
    if (is.null(err)) err <- "1_Final result.csv was not produced."
    writeLines(err, file.path(run_dir, "GWAS_ERROR.txt"))
    stop(meta$Run, " failed: ", err)
  }

  mtas <- summarize_final(final_file, meta)
  write.csv(mtas, mta_file, row.names = FALSE)
  write.csv(data.frame(
    Run = meta$Run, Environment = meta$Environment,
    Interval = meta$Interval, Accessions = 372, Markers = 5302,
    PCA_covariates = 4, Unique_MTAs = nrow(mtas),
    Multi_model_MTAs = sum(mtas$Number_of_methods >= 2)
  ), file.path(run_dir, "run_summary.csv"), row.names = FALSE)
  writeLines(as.character(Sys.time()), done_file)
  mtas
}

run_outputs <- lapply(seq_len(nrow(run_manifest)), run_one)
run_outputs <- lapply(run_outputs, function(x) {
  if (nrow(x) == 0) return(empty_mtas())
  x %>% mutate(
    Environment = as.character(Environment),
    Interval = as.character(Interval),
    Start_day = as.integer(Start_day),
    End_day = as.integer(End_day),
    RS = as.character(RS),
    Chromosome = as.integer(Chromosome),
    Position = as.numeric(Position),
    Methods = as.character(Methods),
    Number_of_methods = as.integer(Number_of_methods),
    Mean_effect = as.numeric(Mean_effect),
    Mean_LOD = as.numeric(Mean_LOD)
  )
})
all_mtas <- bind_rows(run_outputs)
write.csv(all_mtas, file.path(output_root, "All_temporal_change_MTAs.csv"),
          row.names = FALSE)
multi_mtas <- all_mtas %>% filter(Number_of_methods >= 2)
write.csv(multi_mtas,
          file.path(output_root, "Multi_model_temporal_change_MTAs.csv"),
          row.names = FALSE)

gwas_summary <- run_manifest %>%
  rowwise() %>%
  mutate(
    Unique_MTAs = sum(all_mtas$Environment == Environment &
                        all_mtas$Interval == Interval),
    Multi_model_MTAs = sum(all_mtas$Environment == Environment &
                             all_mtas$Interval == Interval &
                             all_mtas$Number_of_methods >= 2)
  ) %>% ungroup()
write.csv(gwas_summary, file.path(output_root, "temporal_change_GWAS_summary.csv"),
          row.names = FALSE)

# Exact overlap with the corresponding single-timepoint CV MTAs.
main_mta_file <- if (is_weighted) {
  file.path(revision_root, "GWAS_Weighted_CV_Score",
            "All_Weighted_CV_Identified_MTAs.csv")
} else {
  file.path(revision_root, "Figure_5_6_updated_data",
            "Updated_identified_MTAs.csv")
}
if (file.exists(main_mta_file)) {
  if (is_weighted) {
    original <- read.csv(main_mta_file, check.names = FALSE) %>%
      mutate(
        RS = as.character(RS),
        Original_day = as.integer(gsub("Day_", "", Timepoint)),
        Original_environment = Environment,
        Original_effect = QTN_effect
      ) %>%
      select(Original_day, Original_environment, RS, Original_effect)
  } else {
    original <- read.csv(main_mta_file, check.names = FALSE) %>%
      filter(Trait == "CV") %>%
      mutate(RS = as.character(RS)) %>%
      select(Original_day = Day, Original_environment = Env,
             RS, Original_effect = Effect)
  }
  overlap <- inner_join(all_mtas %>% mutate(RS = as.character(RS)),
                        original, by = "RS")
  write.csv(overlap,
            file.path(output_root, "Temporal_change_exact_overlap_with_single_timepoint_MTAs.csv"),
            row.names = FALSE)
}

# -----------------------------------------------------------------------------
# Supplementary summary figure.
# -----------------------------------------------------------------------------
env_cols <- c("Control" = "#2E9F3E", "Fe-deficiency" = "#D73027")

trajectory <- cv_long %>%
  group_by(Environment, Day) %>%
  summarise(
    Mean = mean(CV), SE = sd(CV) / sqrt(n()),
    Lower95 = Mean - qt(0.975, n() - 1) * SE,
    Upper95 = Mean + qt(0.975, n() - 1) * SE,
    .groups = "drop"
  )

p1 <- ggplot(trajectory, aes(Day, Mean, color = Environment, group = Environment)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2.8) +
  geom_errorbar(aes(ymin = Lower95, ymax = Upper95), width = 1.2) +
  scale_color_manual(values = env_cols) +
  scale_x_continuous(breaks = c(15, 28, 45)) +
  labs(x = "Days after sowing",
       y = paste("Adjusted", score_label), title = "A") +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold"), legend.position = "top",
        legend.title = element_blank())

p2 <- ggplot(changes, aes(Interval, CV_change, fill = Environment)) +
  geom_hline(yintercept = 0, linetype = 2, color = "grey40") +
  geom_boxplot(position = position_dodge(width = 0.8), width = 0.7,
               outlier.alpha = 0.25) +
  scale_fill_manual(values = env_cols) +
  labs(x = NULL,
       y = paste(score_label, "change (later - earlier)"), title = "B") +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold"), legend.position = "none")

p3 <- ggplot(gwas_summary, aes(Interval, Multi_model_MTAs, fill = Environment)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_text(aes(label = Multi_model_MTAs),
            position = position_dodge(width = 0.8), vjust = -0.3) +
  scale_fill_manual(values = env_cols) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = NULL, y = "Multi-model MTAs", title = "C") +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold"), legend.position = "none")

chr_lengths <- read.csv(marker_file, check.names = FALSE,
                        colClasses = c(rep("character", 3), rep("NULL", 372))) %>%
  transmute(chrom = as.integer(chrom), pos = as.numeric(pos)) %>%
  group_by(chrom) %>% summarise(max_pos = max(pos), .groups = "drop") %>%
  arrange(chrom) %>% mutate(offset = lag(cumsum(max_pos), default = 0))

plot_mtas <- multi_mtas %>%
  left_join(chr_lengths, by = c("Chromosome" = "chrom")) %>%
  mutate(
    Genome_position = Position + offset,
    Interval = factor(Interval,
                      levels = c("15-28 DAS", "28-45 DAS", "15-45 DAS"))
  )
centers <- chr_lengths %>% mutate(center = offset + max_pos / 2)

p4 <- ggplot(plot_mtas,
             aes(Genome_position, Mean_effect, color = Environment)) +
  geom_hline(yintercept = 0, color = "grey70") +
  geom_point(size = 2.8, alpha = 0.9) +
  ggrepel::geom_text_repel(aes(label = paste0("rs", RS)),
                           size = 2.7, max.overlaps = Inf,
                           box.padding = 0.35, point.padding = 0.2,
                           show.legend = FALSE) +
  scale_color_manual(values = env_cols) +
  scale_x_continuous(breaks = centers$center, labels = centers$chrom) +
  scale_y_continuous(expand = expansion(mult = c(0.2, 0.2))) +
  facet_wrap(~Interval, nrow = 1) +
  labs(x = "Chromosome",
       y = paste("Mean MTA effect on", score_label, "change"), title = "C") +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold"), legend.position = "none",
        strip.background = element_blank(),
        strip.text = element_text(face = "bold"),
        axis.text.x = element_text(size = 8))

if (!requireNamespace("patchwork", quietly = TRUE)) {
  stop("The patchwork package is required to assemble the summary figure.")
}
combined <- (p1 | p2) / p4 + patchwork::plot_layout(heights = c(1, 0.8))

ggsave(file.path(output_root, paste0(figure_stem, ".png")), combined,
       width = 12, height = 8.5, dpi = 300, bg = "white")
ggsave(file.path(output_root, paste0(figure_stem, ".pdf")), combined,
       width = 12, height = 8.5, bg = "white")

writeLines(c(
  paste("Temporal", score_label, "change-score GWAS"),
  "Cohort: 372 accessions shared across all timepoints and environments",
  "Change definition: later adjusted CV score - earlier adjusted CV score",
  "Negative change: reduced chlorosis (recovery)",
  "Positive change: increased chlorosis (progression)",
  "Markers: 5,302",
  "Population structure: PC1-PC4",
  "GWAS models: mrMLM, FASTmrMLM, FASTmrEMMA, ISIS EM-BLASSO, pLARmEB",
  "Critical LOD: 3"
), file.path(output_root, "README.txt"))

cat("Temporal", score_label, "change analysis completed. Results saved to:\n",
    output_root, "\n")
