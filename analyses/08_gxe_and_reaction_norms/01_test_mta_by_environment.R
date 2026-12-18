#!/usr/bin/env Rscript

# Formal MTA-by-environment tests using PC1-PC4 only for population structure.
# Environment differences are tested from paired within-accession changes.

suppressPackageStartupMessages({
  library(sandwich)
  library(ggplot2)
  library(dplyr)
  library(patchwork)
  library(cowplot)
})

options(stringsAsFactors = FALSE)

analysis_root <- "/Users/uzeziokinedo/Documents/Paper_Submissions/Plant_genome_figures/Plant_Phenome_Revision"
output_dir <- Sys.getenv("IDIC_GXE_OUTPUT_DIR", file.path(getwd(), "MTA_GxE_PC1-PC4_Only"))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

genotype_file <- file.path(
  analysis_root,
  "FVR_Rank_Normal_GWAS_Sensitivity/Day_15_Control/inputs/marker_5302.csv"
)
pca_file <- file.path(
  analysis_root,
  "FVR_Rank_Normal_GWAS_Sensitivity/Day_15_Control/inputs/pca_PC1_PC4.csv"
)
mta_file <- file.path(
  analysis_root,
  "Figure_5_6_updated_data/Updated_identified_MTAs.csv"
)
phenotype_file <- file.path(
  analysis_root,
  "Figure_5_6_updated_data/Phenotypes_used_for_effect_standardization.csv"
)
multimodel_file <- file.path(
  analysis_root,
  "haplotype_analysis_pop_structure/LD_250kb_candidate_gene_search/all_selected_MTAs.csv"
)

normalize_id <- function(x) gsub("[^A-Za-z0-9]", "", x)

wald_summary <- function(estimate, variance) {
  estimate <- unname(estimate)
  variance <- unname(variance)
  se <- sqrt(max(variance, 0))
  z <- estimate / se
  p <- 2 * pnorm(abs(z), lower.tail = FALSE)
  c(
    estimate = estimate, SE = se, z = z, p = p,
    lower95 = estimate - 1.96 * se,
    upper95 = estimate + 1.96 * se
  )
}

message("Reading inputs...")
geno <- read.csv(genotype_file, check.names = FALSE)
mta <- read.csv(mta_file, check.names = FALSE)
pheno <- read.csv(phenotype_file, check.names = FALSE)
multi <- read.csv(multimodel_file, check.names = FALSE)
pca <- read.csv(pca_file, skip = 1, check.names = FALSE)
names(pca) <- c("IID_original", "PC1", "PC2", "PC3", "PC4")
pca$IID <- normalize_id(pca$IID_original)

sample_ids <- normalize_id(names(geno)[-(1:3)])
pheno$IID <- normalize_id(pheno$LineID)
mta$RS <- as.character(mta$RS)
geno[["rs#"]] <- as.character(geno[["rs#"]])
multi$rs <- as.character(multi$rs)

multi_lookup <- unique(multi[, c("rs", "method_count", "methods")])
names(multi_lookup)[1] <- "RS"
mta <- merge(mta, multi_lookup, by = "RS", all.x = TRUE, sort = FALSE)
mta$Multi_model_supported <- !is.na(mta$method_count) & mta$method_count >= 2

mta_tests <- aggregate(
  Env ~ Trait + Day + RS + Chr + Pos + Multi_model_supported,
  data = mta,
  FUN = function(x) paste(sort(unique(x)), collapse = "; ")
)
names(mta_tests)[names(mta_tests) == "Env"] <- "Discovery_environment"
mta_tests <- mta_tests[order(mta_tests$Trait, mta_tests$Day, mta_tests$Chr, mta_tests$Pos), ]

results <- vector("list", nrow(mta_tests))
effects <- vector("list", nrow(mta_tests))
failures <- list()

message("Testing ", nrow(mta_tests), " MTA-trait-timepoint combinations...")

for (i in seq_len(nrow(mta_tests))) {
  test <- mta_tests[i, ]
  message(sprintf("[%d/%d] %s Day %s rs%s", i, nrow(mta_tests), test$Trait, test$Day, test$RS))

  marker_row <- geno[geno[["rs#"]] == test$RS, , drop = FALSE]
  calls <- as.character(unlist(marker_row[1, -(1:3), drop = TRUE]))
  names(calls) <- sample_ids
  calls[calls %in% c("", ".", "N", "NA", "0")] <- NA
  allele_table <- sort(table(calls), decreasing = TRUE)

  if (length(allele_table) != 2) {
    failures[[length(failures) + 1]] <- data.frame(
      Trait = test$Trait, Day = test$Day, RS = test$RS,
      Reason = paste0("Expected two alleles; found ", length(allele_table))
    )
    next
  }

  reference_allele <- names(allele_table)[1]
  effect_allele <- names(allele_table)[2]
  dosage <- as.numeric(calls == effect_allele)
  names(dosage) <- names(calls)
  dosage[is.na(calls)] <- NA_real_

  dat <- pheno[
    pheno$Trait == test$Trait & pheno$Day == test$Day &
      pheno$Env %in% c("Control", "Fe-deficiency"),
    c("IID", "LineID", "Value", "Env")
  ]
  dat <- merge(dat, pca[, c("IID", "PC1", "PC2", "PC3", "PC4")], by = "IID")
  dat$Genotype <- dosage[dat$IID]
  dat <- dat[complete.cases(dat[, c("Value", "Genotype", "PC1", "PC2", "PC3", "PC4")]), ]

  # Keep the same accessions in both environments for this SNP. Center
  # and scale their phenotypes separately within each environment.
  pair_count <- table(dat$IID)
  paired_ids <- names(pair_count)[pair_count == 2]
  dat <- dat[dat$IID %in% paired_ids, ]
  dat$Env <- factor(dat$Env, levels = c("Control", "Fe-deficiency"))
  dat <- dat[order(dat$IID, dat$Env), ]
  dat$Value_z <- ave(dat$Value, dat$Env, FUN = function(x) as.numeric(scale(x)))

  if (length(unique(dat$Genotype)) < 2 || length(unique(dat$IID)) < 20) {
    failures[[length(failures) + 1]] <- data.frame(
      Trait = test$Trait, Day = test$Day, RS = test$RS,
      Reason = "Insufficient paired observations or genotype variation"
    )
    next
  }

  control_dat <- dat[dat$Env == "Control", ]
  fe_dat <- dat[dat$Env == "Fe-deficiency", ]
  wide <- merge(
    control_dat[, c("IID", "Value_z", "Genotype", "PC1", "PC2", "PC3", "PC4")],
    fe_dat[, c("IID", "Value_z")],
    by = "IID", suffixes = c("_Control", "_Fe")
  )
  # Estimate the same SNP's effect in both environments, even if GWAS found
  # it in only one. Regress the paired Fe-minus-control difference on that
  # SNP and the PCs to test whether its effect changes between environments.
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
    failures[[length(failures) + 1]] <- data.frame(
      Trait = test$Trait, Day = test$Day, RS = test$RS,
      Reason = conditionMessage(fits)
    )
    next
  }

  # HC3 robust covariance is used for each PC-adjusted regression.
  # Use HC3 standard errors so inference is less sensitive to unequal
  # residual variance across genotype groups.
  V_control <- vcovHC(fits$control, type = "HC3")
  V_fe <- vcovHC(fits$fe, type = "HC3")
  V_interaction <- vcovHC(fits$interaction, type = "HC3")
  control <- wald_summary(coef(fits$control)["Genotype"], V_control["Genotype", "Genotype"])
  fe <- wald_summary(coef(fits$fe)["Genotype"], V_fe["Genotype", "Genotype"])
  interaction <- wald_summary(
    coef(fits$interaction)["Genotype"],
    V_interaction["Genotype", "Genotype"]
  )

  unique_genotypes <- dat[!duplicated(dat$IID), c("IID", "Genotype")]
  n_by_allele <- table(unique_genotypes$Genotype)
  n_ref <- if ("0" %in% names(n_by_allele)) unname(n_by_allele["0"]) else 0
  n_eff <- if ("1" %in% names(n_by_allele)) unname(n_by_allele["1"]) else 0

  results[[i]] <- data.frame(
    Trait = test$Trait,
    Day = test$Day,
    RS = test$RS,
    Chr = test$Chr,
    Pos = test$Pos,
    Discovery_environment = test$Discovery_environment,
    Multi_model_supported = test$Multi_model_supported,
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

  effects[[i]] <- rbind(
    data.frame(
      Trait = test$Trait, Day = test$Day, RS = test$RS, Chr = test$Chr,
      Pos = test$Pos, Environment = "Control", Effect_SD = control["estimate"],
      SE = control["SE"], Lower95 = control["lower95"], Upper95 = control["upper95"],
      Effect_P = control["p"]
    ),
    data.frame(
      Trait = test$Trait, Day = test$Day, RS = test$RS, Chr = test$Chr,
      Pos = test$Pos, Environment = "Fe-deficiency", Effect_SD = fe["estimate"],
      SE = fe["SE"], Lower95 = fe["lower95"], Upper95 = fe["upper95"],
      Effect_P = fe["p"]
    )
  )
}

results <- do.call(rbind, results[!vapply(results, is.null, logical(1))])
effects <- do.call(rbind, effects[!vapply(effects, is.null, logical(1))])

results$Interaction_BH_global <- p.adjust(results$Interaction_P, method = "BH")
context <- interaction(results$Trait, results$Day, drop = TRUE)
results$Interaction_BH_context <- ave(
  results$Interaction_P, context,
  FUN = function(x) p.adjust(x, method = "BH")
)

control_sig <- results$Control_P < 0.05
fe_sig <- results$Fe_deficiency_P < 0.05
interaction_sig <- results$Interaction_P < 0.05
opposite <- sign(results$Control_effect_SD) != sign(results$Fe_deficiency_effect_SD)

# Use the interaction test to assess the effect difference. The two
# within-environment tests show where the effect is supported.
results$Evidence_class <- "No significant GxE interaction"
results$Evidence_class[!interaction_sig & control_sig & fe_sig & !opposite] <-
  "Apparently stable: significant same-direction effects in both environments"
results$Evidence_class[interaction_sig & xor(control_sig, fe_sig)] <-
  "Significant GxE consistent with conditional neutrality"
results$Evidence_class[interaction_sig & control_sig & fe_sig & !opposite] <-
  "Significant GxE: effect magnitude differs"
results$Evidence_class[interaction_sig & control_sig & fe_sig & opposite] <-
  "Significant environment-dependent reversal"

effects <- merge(
  effects,
  results[, c(
    "Trait", "Day", "RS", "Interaction_P", "Interaction_BH_global",
    "Interaction_BH_context", "Evidence_class", "Multi_model_supported"
  )],
  by = c("Trait", "Day", "RS"), all.x = TRUE
)

write.csv(results, file.path(output_dir, "MTA_GxE_PC1-PC4_only_results.csv"), row.names = FALSE)
write.csv(effects, file.path(output_dir, "MTA_environment_effects_PC1-PC4_only.csv"), row.names = FALSE)
if (length(failures)) {
  write.csv(do.call(rbind, failures), file.path(output_dir, "model_failures.csv"), row.names = FALSE)
}

# Figure 6 uses nominal tests. Point fill marks a within-environment
# effect and line color marks a significant interaction.
effects$Environment <- factor(effects$Environment, levels = c("Control", "Fe-deficiency"))
effects$Day <- factor(effects$Day, levels = c(15, 28, 45))
effects$Marker <- paste0("rs", effects$RS)
effects$Effect_significant <- effects$Effect_P < 0.05
effects$Interaction_significant <- effects$Interaction_P < 0.05

trait_titles <- c(
  FVR = "Field visual rating (rank-transformed)",
  CV = "Computer vision chlorosis score",
  CC = "Chlorophyll content"
)

plot_trait <- function(tr) {
  df <- effects %>% filter(Trait == tr)
  ggplot(df, aes(x = Environment, y = Effect_SD, group = Marker)) +
    geom_hline(yintercept = 0, linetype = 2, linewidth = 0.4, color = "grey55") +
    geom_line(
      data = df %>% filter(!Interaction_significant),
      color = "grey70", linewidth = 0.55, alpha = 0.75
    ) +
    geom_line(
      data = df %>% filter(Interaction_significant),
      color = "#5D4777", linewidth = 0.8
    ) +
    geom_point(
      data = df %>% filter(!Effect_significant),
      shape = 1, size = 2.6, stroke = 0.7, color = "grey45"
    ) +
    geom_point(
      data = df %>% filter(Effect_significant),
      aes(color = Environment), shape = 16, size = 2.7
    ) +
    facet_wrap(~ Day, scales = "free_y", nrow = 1, drop = TRUE) +
    scale_color_manual(
      values = c("Control" = "forestgreen", "Fe-deficiency" = "darkred"),
      drop = FALSE
    ) +
    labs(
      title = unname(trait_titles[tr]),
      x = NULL, y = NULL,
      color = "Environment (effect P < 0.05)"
    ) +
    theme_bw(base_size = 12) +
    theme(
      panel.grid.minor = element_blank(),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold"),
      plot.title = element_text(face = "bold"),
      legend.position = "bottom"
    )
}

p_fvr <- plot_trait("FVR")
p_cv <- plot_trait("CV")
p_cc <- plot_trait("CC")

reaction_stack <- wrap_plots(p_fvr, p_cv, p_cc, ncol = 1, guides = "collect") &
  theme(legend.position = "bottom")

ylab <- ggdraw() +
  draw_label("Standardized marker effect", angle = 90, fontface = "bold", size = 13)

fig6_style <- plot_grid(ylab, reaction_stack, ncol = 2, rel_widths = c(0.055, 1))

out_base <- file.path(output_dir, "MTA_GxE_PC1-PC4_only_Figure6_layout")
ggsave(paste0(out_base, ".png"), fig6_style, width = 11, height = 10, dpi = 400, bg = "white")
ggsave(paste0(out_base, ".tiff"), fig6_style, width = 11, height = 10, dpi = 300,
       compression = "lzw", bg = "white")
ggsave(paste0(out_base, ".pdf"), fig6_style, width = 11, height = 10, device = "pdf", bg = "white")

summary_lines <- c(
  "MTA-BY-ENVIRONMENT ANALYSIS USING PC1-PC4 ONLY",
  paste0("Date run: ", Sys.Date()),
  paste0("MTAs tested: ", nrow(results)),
  paste0("Nominally significant interactions (P < 0.05): ", sum(interaction_sig)),
  paste0("Significant interactions supported by >=2 GWAS models: ",
         sum(interaction_sig & results$Multi_model_supported)),
  paste0("Interactions consistent with conditional neutrality: ",
         sum(interaction_sig & xor(control_sig, fe_sig))),
  paste0("Strict environment-dependent reversals: ",
         sum(interaction_sig & control_sig & fe_sig & opposite)),
  paste0("Apparently stable loci: ",
         sum(!interaction_sig & control_sig & fe_sig & !opposite)),
  paste0("Paired accessions per marker: ", min(results$Paired_accessions), "-", max(results$Paired_accessions)),
  "",
  "Allelic effects are estimated separately in the two environments, with PC1-PC4 as covariates.",
  "The interaction is tested with the paired within-accession change (Fe deficiency minus control).",
  "HC3 robust standard errors are used for the PC-adjusted regressions.",
  "No genomic relationship random effect was included.",
  "Nominal P < 0.05 is used for primary interpretation; BH-adjusted values are retained as sensitivity analyses.",
  "The plot includes all tested SNPs. Colored points have environment-specific P < 0.05;",
  paste("green indicates control, red indicates Fe deficiency, and open gray points",
        "are nonsignificant. Purple lines indicate interaction P < 0.05.")
)
writeLines(summary_lines, file.path(output_dir, "README_PC1-PC4_only_analysis.txt"))

cat(paste(summary_lines, collapse = "\n"), "\n")
