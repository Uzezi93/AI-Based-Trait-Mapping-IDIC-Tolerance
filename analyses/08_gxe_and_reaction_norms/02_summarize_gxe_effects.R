#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)
analysis_dir <- if (length(args) >= 1) args[[1]] else getwd()
input_file <- file.path(analysis_dir, "MTA_GxE_PC_kinship_results.csv")

if (!file.exists(input_file)) stop("Missing input file: ", input_file)

results <- read.csv(input_file, check.names = FALSE, stringsAsFactors = FALSE)
results$Day <- factor(results$Day, levels = c(15, 28, 45))
results$Trait <- factor(results$Trait, levels = c("FVR", "CV", "CC"))

# Keep one row per SNP and environment for the magnitude of each effect.
effects <- results %>%
  select(Trait, Day, RS,
         Control_effect_SD, Control_P,
         Fe_deficiency_effect_SD, Fe_deficiency_P) %>%
  pivot_longer(
    cols = c(Control_effect_SD, Fe_deficiency_effect_SD),
    names_to = "Environment",
    values_to = "Effect_SD"
  ) %>%
  mutate(
    Effect_P = ifelse(Environment == "Control_effect_SD", Control_P, Fe_deficiency_P),
    Environment = recode(Environment,
                         Control_effect_SD = "Control",
                         Fe_deficiency_effect_SD = "Fe-deficiency"),
    Environment = factor(Environment, levels = c("Control", "Fe-deficiency")),
    Absolute_effect = abs(Effect_SD),
    Effect_significant = Effect_P < 0.05
  )

# Keep one row per SNP test for the magnitude of the difference between
# environments. Take absolute values so positive and negative shifts do
# not cancel when comparing magnitudes.
interactions <- results %>%
  transmute(
    Trait,
    Day,
    RS,
    Interaction_difference_SD,
    Interaction_P,
    Absolute_interaction_difference = abs(Interaction_difference_SD),
    Interaction_significant = Interaction_P < 0.05
  )

write.csv(effects,
          file.path(analysis_dir, "S22_environment_effect_plot_data_nominalP.csv"),
          row.names = FALSE)
write.csv(interactions,
          file.path(analysis_dir, "S22_interaction_plot_data_nominalP.csv"),
          row.names = FALSE)

effect_summary <- effects %>%
  group_by(Trait, Day, Environment) %>%
  summarise(
    MTAs = n(),
    median_absolute_effect = median(Absolute_effect, na.rm = TRUE),
    significant_environment_effects = sum(Effect_significant, na.rm = TRUE),
    .groups = "drop"
  )

interaction_summary <- interactions %>%
  group_by(Trait, Day) %>%
  summarise(
    MTAs = n(),
    median_absolute_interaction_difference = median(Absolute_interaction_difference, na.rm = TRUE),
    nominally_significant_interactions = sum(Interaction_significant, na.rm = TRUE),
    .groups = "drop"
  )

write.csv(effect_summary,
          file.path(analysis_dir, "S22_environment_effect_summary_nominalP.csv"),
          row.names = FALSE)
write.csv(interaction_summary,
          file.path(analysis_dir, "S22_interaction_summary_nominalP.csv"),
          row.names = FALSE)

env_cols <- c("Control" = "#238B45", "Fe-deficiency" = "#B2182B")
trait_cols <- c("FVR" = "#1B9E77", "CV" = "#D95F02", "CC" = "#7570B3")

make_effect_panel <- function(trait_name) {
  dat <- effects %>% filter(Trait == trait_name)
  ggplot(dat, aes(x = Day, y = Absolute_effect,
                  color = Environment, group = interaction(Day, Environment))) +
    geom_boxplot(position = position_dodge(width = 0.72), width = 0.58,
                 outlier.shape = NA, fill = "white", linewidth = 0.8) +
    geom_point(
      position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.72),
      size = 2.2,
      alpha = 0.75
    ) +
    scale_color_manual(values = env_cols, drop = FALSE) +
    labs(title = trait_name, x = NULL, y = NULL) +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      panel.grid.minor = element_blank(),
      legend.position = "bottom",
      legend.title = element_text(face = "bold")
    )
}

p_fvr <- make_effect_panel("FVR") +
  labs(y = "Absolute standardized allelic effect", color = "Environment")
p_cv <- make_effect_panel("CV") +
  labs(color = "Environment")
p_cc <- make_effect_panel("CC") +
  labs(color = "Environment")

p_top <- (p_fvr | p_cv | p_cc) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

p_bottom <- ggplot(
  interactions,
  aes(x = Day, y = Absolute_interaction_difference,
      color = Trait, group = interaction(Day, Trait))
) +
  geom_boxplot(position = position_dodge(width = 0.75), width = 0.6,
               outlier.shape = NA, fill = "white", linewidth = 0.8) +
  geom_point(
    aes(alpha = Interaction_significant),
    position = position_jitterdodge(jitter.width = 0.11, dodge.width = 0.75),
    size = 2.2
  ) +
  scale_color_manual(values = trait_cols, drop = FALSE) +
  scale_alpha_manual(
    values = c(`TRUE` = 0.95, `FALSE` = 0.25),
    guide = "none"
  ) +
  labs(
    x = "DAS",
    y = "Absolute PC and kinship-adjusted G×E effect difference",
    color = "Trait"
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    legend.title = element_text(face = "bold")
  )

fig <- p_top / p_bottom +
  plot_layout(heights = c(1, 1.05)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 16))

out_base <- file.path(analysis_dir, "S22_PC_adjusted_GxE_nominalP")
ggsave(paste0(out_base, ".png"), fig, width = 12, height = 9, dpi = 300, bg = "white")
ggsave(paste0(out_base, ".pdf"), fig, width = 12, height = 9, device = "pdf")

cat("Created:\n", paste0(out_base, ".png"), "\n", paste0(out_base, ".pdf"), "\n")
cat("Nominally significant interactions:", sum(interactions$Interaction_significant), "of", nrow(interactions), "\n")
