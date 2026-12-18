#!/usr/bin/env Rscript

# ============================================================
# Weighted CV score: exact MTA overlaps and reaction norms
#
# 1. Identify exact weighted-CV MTA overlaps with the current
#    unweighted CV, rank-transformed FVR, and chlorophyll results.
# 2. Plot the overlaps in the same general style as Figure 5D.
# 3. Calculate standardized effects in both environments and
#    plot reaction norms for all weighted-CV MTAs.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(tidyr)
  library(ggplot2)
  library(ggrepel)
  library(sandwich)
  library(patchwork)
})

revision_dir <- paste0(
  "~/Documents/Paper_Submissions/",
  "Plant_genome_figures/Plant_Phenome_Revision"
)

weighted_dir <- file.path(revision_dir, "GWAS_Weighted_CV_Score")
output_dir <- file.path(revision_dir, "Weighted_CV_Overlap_and_Reaction_Norm")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

weighted_file <- file.path(weighted_dir, "All_Weighted_CV_Identified_MTAs.csv")
other_file <- file.path(
  revision_dir,
  "Figure_5_6_updated_data/Updated_identified_MTAs.csv"
)

if (!file.exists(weighted_file) || !file.exists(other_file)) {
  stop("A required combined MTA file is missing.")
}

clean_names <- function(x) {
  x <- tolower(x)
  x <- gsub("[^a-z0-9]+", "_", x)
  gsub("^_+|_+$", "", x)
}

first_matching <- function(nms, patterns) {
  for (pattern in patterns) {
    hit <- grep(pattern, nms, value = TRUE)
    if (length(hit) > 0) return(hit[1])
  }
  NA_character_
}

# ============================================================
# 1) Exact overlap with the current manuscript GWAS results
# ============================================================

weighted <- read_csv(weighted_file, show_col_types = FALSE) %>%
  transmute(
    Weighted_trait = "Weighted CV score",
    Weighted_day = as.integer(str_extract(Timepoint, "[0-9]+")),
    Weighted_environment = Environment,
    Weighted_methods = Methods,
    Weighted_number_of_models = as.integer(Number_of_methods),
    RS = as.character(RS),
    Chromosome = as.integer(Chromosome),
    Marker_position = as.numeric(Marker_position),
    Weighted_effect = as.numeric(QTN_effect),
    Weighted_LOD = as.numeric(LOD_score)
  ) %>%
  distinct(Weighted_day, Weighted_environment, Chromosome, Marker_position, .keep_all = TRUE)

other <- read_csv(other_file, show_col_types = FALSE) %>%
  transmute(
    Other_trait = recode(
      Trait,
      "CV" = "CV score",
      "FVR" = "Rank-transformed FVR",
      "CC" = "Chlorophyll content"
    ),
    Other_day = as.integer(Day),
    Other_environment = Env,
    Other_RS = as.character(RS),
    Chromosome = as.integer(Chr),
    Marker_position = as.numeric(Pos),
    Other_effect = as.numeric(Effect),
    Other_LOD = as.numeric(logP)
  )

exact_pairs <- weighted %>%
  inner_join(other, by = c("Chromosome", "Marker_position")) %>%
  arrange(Chromosome, Marker_position, Other_trait, Other_day, Other_environment)

write_csv(
  exact_pairs,
  file.path(output_dir, "Weighted_CV_exact_overlaps_with_other_methods.csv")
)

overlap_summary_by_method <- exact_pairs %>%
  group_by(Other_trait) %>%
  summarise(
    Exact_overlap_records = n(),
    Unique_weighted_CV_SNPs = n_distinct(Chromosome, Marker_position),
    .groups = "drop"
  )

overall_overlap_summary <- tibble(
  Measure = c(
    "Weighted CV MTAs",
    "Weighted CV MTAs with any exact overlap",
    "Weighted CV MTAs overlapping unweighted CV",
    "Weighted CV MTAs overlapping rank-transformed FVR",
    "Weighted CV MTAs overlapping chlorophyll content",
    "Weighted CV MTAs overlapping FVR or chlorophyll content"
  ),
  Count = c(
    nrow(weighted),
    exact_pairs %>% distinct(Chromosome, Marker_position) %>% nrow(),
    exact_pairs %>% filter(Other_trait == "CV score") %>%
      distinct(Chromosome, Marker_position) %>% nrow(),
    exact_pairs %>% filter(Other_trait == "Rank-transformed FVR") %>%
      distinct(Chromosome, Marker_position) %>% nrow(),
    exact_pairs %>% filter(Other_trait == "Chlorophyll content") %>%
      distinct(Chromosome, Marker_position) %>% nrow(),
    exact_pairs %>% filter(Other_trait != "CV score") %>%
      distinct(Chromosome, Marker_position) %>% nrow()
  )
)

write_csv(
  overall_overlap_summary,
  file.path(output_dir, "Weighted_CV_overlap_summary.csv")
)
write_csv(
  overlap_summary_by_method,
  file.path(output_dir, "Weighted_CV_overlap_summary_by_method.csv")
)

# Build a Figure-5D-style dataset. Each plotted point represents one
# SNP-timepoint-environment combination; method labels are combined.
overlap_loci <- exact_pairs %>%
  distinct(Chromosome, Marker_position, RS)

weighted_points <- weighted %>%
  semi_join(overlap_loci, by = c("Chromosome", "Marker_position", "RS")) %>%
  transmute(
    Chromosome, Marker_position, RS,
    Day = Weighted_day,
    Environment = Weighted_environment,
    Method = "Weighted CV"
  )

other_points <- exact_pairs %>%
  transmute(
    Chromosome, Marker_position, RS,
    Day = Other_day,
    Environment = Other_environment,
    Method = Other_trait
  ) %>%
  distinct()

overlap_plot_data <- bind_rows(weighted_points, other_points) %>%
  group_by(Chromosome, Marker_position, RS, Day, Environment) %>%
  summarise(
    Methods = paste(sort(unique(Method)), collapse = ", "),
    .groups = "drop"
  ) %>%
  mutate(
    Locus = paste0("rs", RS, "\nChr ", Chromosome),
    Method_label = paste0(Methods, "; ",
                          ifelse(Environment == "Control", "control", "Fe-def")),
    Environment = factor(Environment, levels = c("Control", "Fe-deficiency"))
  )

locus_order <- overlap_plot_data %>%
  distinct(Chromosome, Marker_position, Locus) %>%
  arrange(Chromosome, Marker_position) %>%
  pull(Locus)

overlap_plot_data <- overlap_plot_data %>%
  mutate(Locus = factor(Locus, levels = locus_order))

write_csv(
  overlap_plot_data,
  file.path(output_dir, "Weighted_CV_overlap_plot_data.csv")
)

overlap_plot <- ggplot(
  overlap_plot_data,
  aes(x = Locus, y = Day, group = Locus)
) +
  geom_line(color = "grey60", linetype = "dashed", linewidth = 0.7) +
  geom_point(aes(color = Environment), size = 4) +
  geom_text_repel(
    aes(label = Method_label, color = Environment),
    size = 3.2, lineheight = 0.9, box.padding = 0.6,
    point.padding = 0.3, max.overlaps = Inf, show.legend = FALSE
  ) +
  scale_color_manual(
    values = c("Control" = "green3", "Fe-deficiency" = "red3"),
    drop = FALSE
  ) +
  scale_y_continuous(breaks = c(15, 28, 45), labels = c("15 DAS", "28 DAS", "45 DAS")) +
  labs(
    title = "Exact overlap of weighted CV MTAs with other phenotyping methods",
    x = "Exact overlapping SNP",
    y = "Timepoint",
    color = "Environment"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    axis.text.x = element_text(face = "bold"),
    plot.title = element_text(face = "bold"),
    legend.position = "right"
  )

ggsave(
  file.path(output_dir, "Weighted_CV_exact_overlap_Figure5D_style.png"),
  overlap_plot, width = 10, height = 6.5, dpi = 400, bg = "white"
)
ggsave(
  file.path(output_dir, "Weighted_CV_exact_overlap_Figure5D_style.pdf"),
  overlap_plot, width = 10, height = 6.5, bg = "white"
)
ggsave(
  file.path(output_dir, "Weighted_CV_exact_overlap_Figure5D_style.tiff"),
  overlap_plot, width = 10, height = 6.5, dpi = 300,
  compression = "lzw", bg = "white"
)

# ============================================================
# 2) PC1-PC4-adjusted reaction norms for all weighted-CV MTAs
# ============================================================

# Use the same 5,302-marker genotype panel and four PCs used in the
# main analyses. Effects are estimated from the same paired accessions
# in both environments at a timepoint.
genotype_file <- file.path(
  revision_dir,
  "FVR_Rank_Normal_GWAS_Sensitivity/Day_15_Control/inputs/marker_5302.csv"
)
pca_file <- file.path(
  revision_dir,
  "FVR_Rank_Normal_GWAS_Sensitivity/Day_15_Control/inputs/pca_PC1_PC4.csv"
)

run_specs <- tidyr::expand_grid(
  Day = c(15L, 28L, 45L),
  Environment = c("Control", "Fe-deficiency")
) %>%
  mutate(
    Folder = paste0(
      "Day_", Day, "_",
      ifelse(Environment == "Control", "Control", "Treatment")
    ),
    Phenotype_file = file.path(
      weighted_dir, Folder, "clean_input", "pheno_clean.csv"
    )
  )

required_files <- c(genotype_file, pca_file, run_specs$Phenotype_file)
if (any(!file.exists(required_files))) {
  stop(
    "Missing PC-adjusted reaction-norm input files:\n",
    paste(required_files[!file.exists(required_files)], collapse = "\n")
  )
}

normalize_id <- function(x) gsub("[^A-Za-z0-9]", "", x)

wald_summary <- function(estimate, variance) {
  estimate <- unname(estimate)
  variance <- unname(variance)
  se <- sqrt(max(variance, 0))
  z <- estimate / se
  p <- 2 * pnorm(abs(z), lower.tail = FALSE)
  c(
    estimate = estimate,
    SE = se,
    lower95 = estimate - 1.96 * se,
    upper95 = estimate + 1.96 * se,
    p = p
  )
}

message("Reading genotype, PCA, and weighted-CV phenotype inputs...")
geno <- read.csv(genotype_file, check.names = FALSE)
geno[["rs#"]] <- as.character(geno[["rs#"]])
genotype_ids <- normalize_id(names(geno)[-(1:3)])

pca <- read.csv(pca_file, skip = 1, check.names = FALSE)
names(pca) <- c("IID_original", "PC1", "PC2", "PC3", "PC4")
pca$IID <- normalize_id(pca$IID_original)

phenotypes <- lapply(seq_len(nrow(run_specs)), function(i) {
  spec <- run_specs[i, ]
  x <- read.csv(spec$Phenotype_file, check.names = FALSE)
  data.frame(
    IID = normalize_id(x[[1]]),
    Value = as.numeric(x[[2]]),
    Day = spec$Day,
    Environment = spec$Environment,
    stringsAsFactors = FALSE
  )
}) %>% bind_rows()

# Each weighted-CV MTA is tested once per timepoint. The discovery
# environment is retained only to distinguish filled and open points.
weighted_tests <- weighted %>%
  transmute(
    Day = Weighted_day,
    RS,
    Chromosome,
    Marker_position,
    Discovery_environment = Weighted_environment,
    Nominating_methods = Weighted_methods
  ) %>%
  distinct(Day, RS, .keep_all = TRUE) %>%
  arrange(Day, Chromosome, Marker_position)

reaction_results <- vector("list", nrow(weighted_tests))
reaction_effects <- vector("list", nrow(weighted_tests))
model_failures <- list()

message("Fitting PC1-PC4-adjusted models for ", nrow(weighted_tests), " weighted-CV MTAs...")

for (i in seq_len(nrow(weighted_tests))) {
  test <- weighted_tests[i, ]
  marker_row <- geno[geno[["rs#"]] == test$RS, , drop = FALSE]

  if (nrow(marker_row) != 1) {
    model_failures[[length(model_failures) + 1]] <- data.frame(
      Day = test$Day, RS = test$RS,
      Reason = paste0("Expected one genotype row; found ", nrow(marker_row))
    )
    next
  }

  calls <- as.character(unlist(marker_row[1, -(1:3), drop = TRUE]))
  names(calls) <- genotype_ids
  calls[calls %in% c("", ".", "N", "NA", "0")] <- NA
  allele_table <- sort(table(calls), decreasing = TRUE)

  if (length(allele_table) != 2) {
    model_failures[[length(model_failures) + 1]] <- data.frame(
      Day = test$Day, RS = test$RS,
      Reason = paste0("Expected two alleles; found ", length(allele_table))
    )
    next
  }

  reference_allele <- names(allele_table)[1]
  effect_allele <- names(allele_table)[2]
  dosage <- as.numeric(calls == effect_allele)
  names(dosage) <- names(calls)
  dosage[is.na(calls)] <- NA_real_

  dat <- phenotypes %>%
    filter(Day == test$Day, Environment %in% c("Control", "Fe-deficiency")) %>%
    inner_join(pca[, c("IID", "PC1", "PC2", "PC3", "PC4")], by = "IID")
  dat$Genotype <- dosage[dat$IID]
  dat <- dat[complete.cases(dat[, c("Value", "Genotype", "PC1", "PC2", "PC3", "PC4")]), ]

  pair_count <- table(dat$IID)
  paired_ids <- names(pair_count)[pair_count == 2]
  dat <- dat[dat$IID %in% paired_ids, ]
  dat$Environment <- factor(dat$Environment, levels = c("Control", "Fe-deficiency"))
  dat <- dat[order(dat$IID, dat$Environment), ]
  dat$Value_z <- ave(dat$Value, dat$Environment, FUN = function(x) as.numeric(scale(x)))

  if (length(unique(dat$Genotype)) < 2 || length(unique(dat$IID)) < 20) {
    model_failures[[length(model_failures) + 1]] <- data.frame(
      Day = test$Day, RS = test$RS,
      Reason = "Insufficient paired observations or genotype variation"
    )
    next
  }

  control_dat <- dat[dat$Environment == "Control", ]
  fe_dat <- dat[dat$Environment == "Fe-deficiency", ]
  wide <- merge(
    control_dat[, c("IID", "Value_z", "Genotype", "PC1", "PC2", "PC3", "PC4")],
    fe_dat[, c("IID", "Value_z")],
    by = "IID", suffixes = c("_Control", "_Fe")
  )
  # Estimate both effects using the same coded allele and paired accessions,
  # even if the marker was found in just one environment. Use the paired
  # difference to test the interaction.
  wide$Difference_z <- wide$Value_z_Fe - wide$Value_z_Control

  fits <- tryCatch(
    list(
      control = lm(Value_z ~ Genotype + PC1 + PC2 + PC3 + PC4, data = control_dat),
      fe = lm(Value_z ~ Genotype + PC1 + PC2 + PC3 + PC4, data = fe_dat),
      interaction = lm(Difference_z ~ Genotype + PC1 + PC2 + PC3 + PC4, data = wide)
    ),
    error = function(e) e
  )

  if (inherits(fits, "error")) {
    model_failures[[length(model_failures) + 1]] <- data.frame(
      Day = test$Day, RS = test$RS, Reason = conditionMessage(fits)
    )
    next
  }

  control <- wald_summary(
    coef(fits$control)["Genotype"],
    vcovHC(fits$control, type = "HC3")["Genotype", "Genotype"]
  )
  fe <- wald_summary(
    coef(fits$fe)["Genotype"],
    vcovHC(fits$fe, type = "HC3")["Genotype", "Genotype"]
  )
  interaction <- wald_summary(
    coef(fits$interaction)["Genotype"],
    vcovHC(fits$interaction, type = "HC3")["Genotype", "Genotype"]
  )

  unique_genotypes <- dat[!duplicated(dat$IID), c("IID", "Genotype")]
  n_by_allele <- table(unique_genotypes$Genotype)
  n_ref <- if ("0" %in% names(n_by_allele)) unname(n_by_allele["0"]) else 0
  n_eff <- if ("1" %in% names(n_by_allele)) unname(n_by_allele["1"]) else 0

  reaction_results[[i]] <- data.frame(
    Day = test$Day,
    RS = test$RS,
    Chromosome = test$Chromosome,
    Marker_position = test$Marker_position,
    Discovery_environment = test$Discovery_environment,
    Nominating_methods = test$Nominating_methods,
    Reference_allele = reference_allele,
    Effect_allele = effect_allele,
    Paired_accessions = length(unique(dat$IID)),
    Reference_homozygotes = n_ref,
    Effect_homozygotes = n_eff,
    Control_effect_SD = control["estimate"],
    Control_SE = control["SE"],
    Control_lower95 = control["lower95"],
    Control_upper95 = control["upper95"],
    Control_P = control["p"],
    Fe_deficiency_effect_SD = fe["estimate"],
    Fe_deficiency_SE = fe["SE"],
    Fe_deficiency_lower95 = fe["lower95"],
    Fe_deficiency_upper95 = fe["upper95"],
    Fe_deficiency_P = fe["p"],
    Interaction_difference_SD = interaction["estimate"],
    Interaction_SE = interaction["SE"],
    Interaction_lower95 = interaction["lower95"],
    Interaction_upper95 = interaction["upper95"],
    Interaction_P = interaction["p"],
    stringsAsFactors = FALSE
  )

  reaction_effects[[i]] <- rbind(
    data.frame(
      Day = test$Day, RS = test$RS, Chromosome = test$Chromosome,
      Marker_position = test$Marker_position,
      Discovery_environment = test$Discovery_environment,
      Environment = "Control", Effect_SD = control["estimate"],
      SE = control["SE"], Lower95 = control["lower95"],
      Upper95 = control["upper95"], Effect_P = control["p"]
    ),
    data.frame(
      Day = test$Day, RS = test$RS, Chromosome = test$Chromosome,
      Marker_position = test$Marker_position,
      Discovery_environment = test$Discovery_environment,
      Environment = "Fe-deficiency", Effect_SD = fe["estimate"],
      SE = fe["SE"], Lower95 = fe["lower95"],
      Upper95 = fe["upper95"], Effect_P = fe["p"]
    )
  )
}

reaction_results <- do.call(
  rbind,
  reaction_results[!vapply(reaction_results, is.null, logical(1))]
)
reaction_data <- do.call(
  rbind,
  reaction_effects[!vapply(reaction_effects, is.null, logical(1))]
)

reaction_data <- reaction_data %>%
  mutate(
    Exact_overlap = paste(Chromosome, Marker_position) %in%
      paste(overlap_loci$Chromosome, overlap_loci$Marker_position),
    Detected_environment = Environment == Discovery_environment,
    Environment = factor(Environment, levels = c("Control", "Fe-deficiency")),
    Day = factor(Day, levels = c(15, 28, 45)),
    Marker = paste0("rs", RS)
  ) %>%
  arrange(Day, Chromosome, Marker_position, Environment)

write_csv(
  reaction_results,
  file.path(output_dir, "Weighted_CV_PC1-PC4_reaction_norm_model_results.csv")
)
write_csv(
  reaction_data,
  file.path(output_dir, "Weighted_CV_reaction_norm_data.csv")
)
if (length(model_failures) > 0) {
  write_csv(
    bind_rows(model_failures),
    file.path(output_dir, "Weighted_CV_PC1-PC4_model_failures.csv")
  )
}

reaction_plot <- ggplot(
  reaction_data,
  aes(x = Environment, y = Effect_SD, group = Marker)
) +
  geom_hline(yintercept = 0, linetype = 2, linewidth = 0.45, color = "grey55") +
  geom_line(color = "grey65", linewidth = 0.6, alpha = 0.85) +
  geom_point(
    aes(color = Environment, shape = Detected_environment),
    size = 2.9, stroke = 0.9
  ) +
  geom_text_repel(
    data = reaction_data %>% filter(Detected_environment, Exact_overlap),
    aes(label = paste0("rs", RS), color = Environment),
    size = 3, box.padding = 0.45, point.padding = 0.25,
    max.overlaps = Inf, show.legend = FALSE
  ) +
  facet_wrap(
    ~ Day, nrow = 1,
    labeller = as_labeller(c(`15` = "15 DAS", `28` = "28 DAS", `45` = "45 DAS"))
  ) +
  scale_color_manual(
    values = c("Control" = "forestgreen", "Fe-deficiency" = "darkred"),
    drop = FALSE
  ) +
  scale_shape_manual(
    values = c(`TRUE` = 16, `FALSE` = 1),
    labels = c(`TRUE` = "MTA-detection environment", `FALSE` = "Opposite environment")
  ) +
  labs(
    title = "PC1-PC4-adjusted reaction norms of weighted CV score MTAs",
    x = NULL,
    y = "Standardized marker effect",
    color = "Environment",
    shape = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold"),
    legend.position = "bottom"
  )

ggsave(
  file.path(output_dir, "Weighted_CV_reaction_norms.png"),
  reaction_plot, width = 11, height = 5.5, dpi = 400, bg = "white"
)
ggsave(
  file.path(output_dir, "Weighted_CV_reaction_norms.pdf"),
  reaction_plot, width = 11, height = 5.5, bg = "white"
)
ggsave(
  file.path(output_dir, "Weighted_CV_reaction_norms.tiff"),
  reaction_plot, width = 11, height = 5.5, dpi = 300,
  compression = "lzw", bg = "white"
)

# Assemble the complete supplementary figure with native panel labels.
s29_plot <- (overlap_plot / reaction_plot) +
  plot_layout(heights = c(1.08, 1)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 18))

ggsave(
  file.path(output_dir, "S28_Fig_Weighted_CV_MTA_overlap_and_reaction_norms.png"),
  s29_plot, width = 12, height = 11, dpi = 400, bg = "white"
)
ggsave(
  file.path(output_dir, "S28_Fig_Weighted_CV_MTA_overlap_and_reaction_norms.pdf"),
  s29_plot, width = 12, height = 11, bg = "white"
)
ggsave(
  file.path(output_dir, "S28_Fig_Weighted_CV_MTA_overlap_and_reaction_norms.tiff"),
  s29_plot, width = 12, height = 11, dpi = 300,
  compression = "lzw", bg = "white"
)

caption <- paste0(
  "S28 Fig. Exact overlap and reaction norms of weighted computer vision (CV) score ",
  "marker-trait associations (MTAs). A: Exact marker overlaps between weighted CV score ",
  "and unweighted CV score, rank-transformed field visual rating (FVR), or chlorophyll ",
  "content (CC) across timepoints and environments. Points represent exact marker matches, ",
  "and lines connect the same SNP across timepoints. B: Reaction norms of PC1-PC4-adjusted, ",
  "standardized weighted CV marker effects between control and Fe-deficient environments at ",
  "15, 28, and 45 days after sowing (DAS). Filled points indicate the environment in which ",
  "the MTA was detected, open points show its estimated effect in the opposite environment, ",
  "and labels identify weighted CV SNPs that exactly overlapped another phenotype."
)
writeLines(
  caption,
  file.path(output_dir, "S28_Fig_Weighted_CV_MTA_overlap_and_reaction_norms_caption.txt")
)

readme <- c(
  "Weighted CV overlap and PC1-PC4-adjusted reaction-norm analysis",
  "",
  paste0("Weighted CV MTAs: ", nrow(weighted)),
  paste0("PC-adjusted MTA tests completed: ", nrow(reaction_results)),
  paste0(
    "Weighted CV MTAs with any exact overlap: ",
    exact_pairs %>% distinct(Chromosome, Marker_position) %>% nrow()
  ),
  paste0(
    "Exact overlap with unweighted CV: ",
    exact_pairs %>% filter(Other_trait == "CV score") %>%
      distinct(Chromosome, Marker_position) %>% nrow()
  ),
  paste0(
    "Exact overlap with rank-transformed FVR: ",
    exact_pairs %>% filter(Other_trait == "Rank-transformed FVR") %>%
      distinct(Chromosome, Marker_position) %>% nrow()
  ),
  paste0(
    "Exact overlap with chlorophyll content: ",
    exact_pairs %>% filter(Other_trait == "Chlorophyll content") %>%
      distinct(Chromosome, Marker_position) %>% nrow()
  ),
  paste0(
    "Paired accessions per weighted-CV MTA: ",
    min(reaction_results$Paired_accessions), "-", max(reaction_results$Paired_accessions)
  ),
  "",
  "Exact overlap was defined as the same chromosome and physical marker position.",
  "Each environment-specific standardized effect was estimated as:",
  "standardized weighted CV phenotype ~ SNP + PC1 + PC2 + PC3 + PC4.",
  "Only accessions represented in both environments at a timepoint were used.",
  "HC3 robust standard errors were used for model estimates and confidence intervals.",
  "Filled points identify the original MTA-detection environment; open points show the",
  "PC-adjusted estimate for the same allele in the opposite environment.",
  "Labels identify SNPs with an exact overlap in another phenotyping method."
)
writeLines(readme, file.path(output_dir, "README.txt"))

capture.output(sessionInfo(), file = file.path(output_dir, "sessionInfo.txt"))

cat("Weighted CV overlap and PC1-PC4-adjusted reaction-norm analysis completed.\n")
print(overall_overlap_summary)
cat("\nReaction-norm models:\n")
print(reaction_results %>%
        select(Day, RS, Discovery_environment, Paired_accessions,
               Control_effect_SD, Control_P,
               Fe_deficiency_effect_SD, Fe_deficiency_P,
               Interaction_P))
cat("\nOutput folder:\n", output_dir, "\n")
