suppressPackageStartupMessages({
  library(tidyverse)
  library(pROC)
  library(patchwork)
  library(scales)
})

base <- path.expand(
  "~/Documents/Paper_Submissions/Plant_genome_figures/Plant_Phenome_Revision/Phenotypic_Analyses_Common_Cohort"
)
ml_dir <- file.path(base, "ML_classification")
threshold_dir <- path.expand(
  "~/Documents/Paper_Submissions/Plant_genome_figures/Plant_Phenome_Revision/Phenotypic_Analyses_Timepoint_Matched_Cohorts/McNemar_Weighted_Unweighted_CV"
)

theme_panel <- theme_bw(base_size = 12) +
  theme(
    plot.subtitle = element_text(size = 11),
    axis.title = element_text(face = "bold"),
    legend.title = element_text(face = "bold"),
    strip.text = element_text(face = "bold", size = 11),
    panel.grid.minor = element_blank()
  )

# A: accession-level relationship between FVR and CV score
accession_means <- read_csv(
  file.path(ml_dir, "FVR_CV_score_accession_means.csv"),
  show_col_types = FALSE
)

cor_test <- cor.test(
  accession_means$Mean_CV_Score,
  accession_means$Mean_FVR,
  method = "spearman",
  exact = FALSE
)

# Plot the individual CV scores by field rating. The Spearman annotation
# uses accession means, with one pair of values per accession.
boxplot_data <- read_csv(
  file.path(ml_dir, "FVR_classification_data.csv"),
  show_col_types = FALSE
) %>%
  mutate(FVR_factor = factor(FVR, levels = 1:5))

panel_a <- ggplot(boxplot_data, aes(FVR_factor, CV_Score, fill = FVR_factor)) +
  geom_boxplot(
    width = 0.70,
    linewidth = 0.65,
    colour = "grey15",
    outlier.shape = 16,
    outlier.size = 1.25,
    outlier.alpha = 0.75
  ) +
  scale_fill_viridis_d(option = "D", direction = 1, guide = "none") +
  scale_y_continuous(limits = c(0, 1.02), breaks = seq(0, 1, 0.25)) +
  labs(
    subtitle = paste0(
      "Spearman rho = ", round(unname(cor_test$estimate), 3),
      ", P < 2 x 10^-16"
    ),
    x = "FVR",
    y = "CV score"
  ) +
  theme_panel

# B: CV-score density across collapsed FVR groups
classification_data <- boxplot_data %>%
  mutate(
    FVR_class = factor(
      FVR_class,
      levels = c("Class_1_2", "Class_3", "Class_4_5"),
      labels = c("Low (1-2)", "Intermediate (3)", "High (4-5)")
    )
  )

class_colours <- c(
  "Low (1-2)" = "#F8766D",
  "Intermediate (3)" = "#00BA38",
  "High (4-5)" = "#619CFF"
)

panel_b <- ggplot(classification_data, aes(CV_Score, fill = FVR_class)) +
  geom_density(alpha = 0.50, colour = "grey15", linewidth = 0.55) +
  scale_fill_manual(values = class_colours) +
  labs(x = "CV score", y = "Density", fill = "FVR class") +
  theme_panel

# C: one-versus-rest ROC curves from held-out XGBoost predictions
xgb_predictions <- read_csv(
  file.path(ml_dir, "nested_CV_classification_predictions.csv"),
  show_col_types = FALSE
) %>%
  filter(Model == "XGBoost", Variant == "Full") %>%
  drop_na(Class_1_2, Class_3, Class_4_5)

roc_low <- roc(
  as.numeric(xgb_predictions$obs == "Class_1_2"),
  xgb_predictions$Class_1_2,
  levels = c(0, 1), direction = "<", quiet = TRUE
)
roc_middle <- roc(
  as.numeric(xgb_predictions$obs == "Class_3"),
  xgb_predictions$Class_3,
  levels = c(0, 1), direction = "<", quiet = TRUE
)
roc_high <- roc(
  as.numeric(xgb_predictions$obs == "Class_4_5"),
  xgb_predictions$Class_4_5,
  levels = c(0, 1), direction = "<", quiet = TRUE
)

roc_labels <- c(
  paste0("Low (AUC = ", sprintf("%.3f", auc(roc_low)), ")"),
  paste0("Intermediate (AUC = ", sprintf("%.3f", auc(roc_middle)), ")"),
  paste0("High (AUC = ", sprintf("%.3f", auc(roc_high)), ")")
)

panel_c <- ggroc(
  setNames(list(roc_low, roc_middle, roc_high), roc_labels),
  legacy.axes = FALSE,
  linewidth = 0.85
) +
  geom_abline(intercept = 1, slope = 1, linetype = "dashed", colour = "grey55") +
  scale_colour_manual(values = c("#F8766D", "#00BA38", "#619CFF")) +
  labs(x = "Specificity", y = "Sensitivity", colour = "FVR class") +
  theme_panel

# D: paired threshold comparison between environments
paired_cv <- read_csv(
  file.path(threshold_dir, "paired_weighted_unweighted_CV_scores.csv"),
  show_col_types = FALSE
) %>%
  filter(Score == "Unweighted CV") %>%
  mutate(
    Day_label = factor(
      paste0(Day, " DAS"),
      levels = c("15 DAS", "28 DAS", "45 DAS")
    )
  )

threshold_results <- read_csv(
  file.path(threshold_dir, "timepoint_matched_exact_McNemar_results.csv"),
  show_col_types = FALSE
) %>%
  filter(Score == "Unweighted CV") %>%
  mutate(
    Day_label = factor(
      paste0(Day, " DAS"),
      levels = c("15 DAS", "28 DAS", "45 DAS")
    ),
    Short_P_label = if_else(
      McNemar_exact_P < 0.001,
      "McNemar P < 0.001",
      paste0("McNemar P = ", formatC(McNemar_exact_P, format = "f", digits = 3))
    )
  )

plot_cv <- paired_cv %>%
  select(ENTRY_NO, Day_label, Control, `Fe-deficiency`) %>%
  pivot_longer(
    c(Control, `Fe-deficiency`),
    names_to = "Treatment",
    values_to = "CV_score"
  ) %>%
  mutate(Treatment = factor(Treatment, levels = c("Control", "Fe-deficiency")))

threshold_labels <- threshold_results %>%
  transmute(
    Day_label,
    Control = paste0(
      percent(Proportion_control_at_or_above, accuracy = 0.1),
      "\n(n = ", N_control_at_or_above, ")"
    ),
    `Fe-deficiency` = paste0(
      percent(Proportion_Fe_deficiency_at_or_above, accuracy = 0.1),
      "\n(n = ", N_Fe_deficiency_at_or_above, ")"
    )
  ) %>%
  pivot_longer(c(Control, `Fe-deficiency`), names_to = "Treatment", values_to = "label") %>%
  mutate(Treatment = factor(Treatment, levels = c("Control", "Fe-deficiency")))

treatment_colours <- c("Control" = "#009E73", "Fe-deficiency" = "#CC3311")

panel_d <- ggplot(
  plot_cv,
  aes(Day_label, CV_score, fill = Treatment, group = interaction(Day_label, Treatment))
) +
  geom_hline(yintercept = 0.50, linetype = "dashed", colour = "grey25", linewidth = 0.7) +
  geom_boxplot(
    width = 0.64,
    position = position_dodge(width = 0.74),
    outlier.shape = NA,
    alpha = 0.76,
    colour = "grey15"
  ) +
  geom_point(
    position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.74),
    alpha = 0.20,
    size = 0.40,
    colour = "grey25"
  ) +
  geom_text(
    data = threshold_labels,
    aes(Day_label, 1.035, label = label, group = Treatment),
    inherit.aes = FALSE,
    position = position_dodge(width = 0.74),
    size = 2.6,
    fontface = "bold",
    lineheight = 0.9
  ) +
  geom_text(
    data = threshold_results,
    aes(Day_label, 1.17, label = Short_P_label),
    inherit.aes = FALSE,
    size = 2.7,
    fontface = "bold"
  ) +
  scale_fill_manual(values = treatment_colours, name = "Treatment") +
  scale_y_continuous(limits = c(0, 1.24), breaks = seq(0, 1, 0.25)) +
  labs(x = NULL, y = "CV score") +
  theme_panel +
  theme(
    legend.position = "bottom",
    legend.key.height = grid::unit(0.35, "cm"),
    legend.margin = margin(t = -4),
    axis.text.x = element_text(size = 9)
  )

# Earlier layout for comparison. The submission figure comes from
# analyses/03_machine_learning/01_run_nested_cv.R.
combined <- (panel_a | panel_b) / (panel_c | panel_d) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 18))

ggsave(
  file.path(base, "Comparison_timepoint_matched_McNemar.png"),
  combined,
  width = 13,
  height = 10,
  dpi = 300,
  bg = "white"
)
ggsave(
  file.path(base, "Comparison_timepoint_matched_McNemar.tiff"),
  combined,
  width = 13,
  height = 10,
  dpi = 300,
  compression = "lzw",
  bg = "white"
)

message("Saved comparison layout to: ", base)
