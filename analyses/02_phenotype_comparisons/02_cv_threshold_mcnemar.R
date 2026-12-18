# Prepare trait distributions using accessions with complete data
# for the traits measured in both environments on each day.

library(tidyverse)
library(patchwork)
library(knitr)
library(cowplot)

base_dir <- "/Users/uzeziokinedo/Documents/Paper_Submissions/Plant_genome_figures/Plant_Phenome_Revision/Figure_4_Trait_Distributions"
output_dir <- file.path(base_dir, "Timepoint_Specific_Matched_Cohorts")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

trait_colors <- c("Control" = "#009E73", "Fe-deficiency" = "#CC3311")

names_3k <- read.csv("~/Downloads/OsAVP1.csv") %>%
  mutate(JAPONICA.NIPPONBARE.POSITIONS =
           sub("(([^:]*:){2}[^:]*).*", "\\1", JAPONICA.NIPPONBARE.POSITIONS)) %>%
  dplyr::rename(DESIGNATION = JAPONICA.NIPPONBARE.POSITIONS) %>%
  dplyr::select(DESIGNATION, SUBPOPULATION)

idc_scores <- read.csv("~/Documents/3K_Minicore_seed_scan/3K-Minicore list.csv") %>%
  mutate(
    Bed = rep(1:3, each = 192),
    Bed = as.character(Bed),
    CTRL_IDIC_1 = as.integer(CTRL_IDIC_1),
    TRTD_AVG_SPAD_2 = readr::parse_double(TRTD_AVG_SPAD_2, na = c("", "#DIV/0!")),
    ENTRY_NO = as.character(ENTRY_NO)
  ) %>%
  filter(!ENTRY_NO %in% as.character(505:510)) %>%
  left_join(names_3k, by = "DESIGNATION")

all_phenotype_columns <- c(
  "CTRL_IDIC_1", "CTRL_IDIC_2", "CTRL_IDIC_3",
  "TRTD_IDIC_1", "TRTD_IDIC_2", "TRTD_IDIC_3",
  "CTRL_CV_SCORE_1", "CTRL_CV_SCORE_2", "CTRL_CV_SCORE_3",
  "TRTD_CV_SCORE_1", "TRTD_CV_SCORE_2", "TRTD_CV_SCORE_3",
  "CTRL_AVG_SPAD_1", "CTRL_AVG_SPAD_2",
  "TRTD_AVG_SPAD_1", "TRTD_AVG_SPAD_2"
)

idc_scores <- idc_scores %>%
  mutate(across(all_of(all_phenotype_columns),
                ~ readr::parse_double(as.character(.x), na = c("", "#DIV/0!"))))

required_by_day <- list(
  "15" = c("CTRL_IDIC_1", "TRTD_IDIC_1",
           "CTRL_CV_SCORE_1", "TRTD_CV_SCORE_1"),
  "28" = c("CTRL_IDIC_2", "TRTD_IDIC_2",
           "CTRL_CV_SCORE_2", "TRTD_CV_SCORE_2",
           "CTRL_AVG_SPAD_1", "TRTD_AVG_SPAD_1"),
  "45" = c("CTRL_IDIC_3", "TRTD_IDIC_3",
           "CTRL_CV_SCORE_3", "TRTD_CV_SCORE_3",
           "CTRL_AVG_SPAD_2", "TRTD_AVG_SPAD_2")
)

matched_accessions <- purrr::imap_dfr(required_by_day, function(cols, day) {
  idc_scores %>%
    filter(if_all(all_of(cols), ~ !is.na(.x))) %>%
    distinct(ENTRY_NO, DESIGNATION) %>%
    mutate(Day = day, .before = 1)
}) %>%
  arrange(as.numeric(Day), as.numeric(ENTRY_NO))

cohort_counts <- matched_accessions %>%
  count(Day, name = "Timepoint_specific_matched_n") %>%
  mutate(
    Fixed_common_n = 377L,
    Additional_accessions = Timepoint_specific_matched_n - Fixed_common_n,
    Required_methods = case_when(
      Day == "15" ~ "CV and FVR in both environments",
      TRUE ~ "CV, FVR, and CC in both environments"
    )
  )

write_csv(matched_accessions,
          file.path(output_dir, "timepoint_specific_matched_accessions.csv"))
write_csv(cohort_counts,
          file.path(output_dir, "timepoint_specific_cohort_counts.csv"))

trait_data <- idc_scores %>%
  pivot_longer(
    cols = all_of(all_phenotype_columns),
    names_to = c("treatment", "trait", "measure_num"),
    names_pattern = "^(CTRL|TRTD)_(.*?)(?:_(\\d+))?$",
    values_to = "trait_value"
  )

chl_recode <- trait_data %>%
  filter(trait == "AVG_SPAD") %>%
  rename(Day = measure_num) %>%
  mutate(Day = recode(Day, "1" = "28", "2" = "45"))

trait_data2 <- trait_data %>%
  filter(trait %in% c("CV_SCORE", "IDIC")) %>%
  rename(Day = measure_num) %>%
  mutate(Day = recode(Day, "1" = "15", "2" = "28", "3" = "45"))

trait_data_recode <- bind_rows(chl_recode, trait_data2) %>%
  inner_join(matched_accessions, by = c("Day", "ENTRY_NO", "DESIGNATION")) %>%
  filter(!is.na(trait_value)) %>%
  mutate(
    trait = recode(
      trait,
      "AVG_SPAD" = "Chlorophyll Content",
      "CV_SCORE" = "Chlorosis Severity Score",
      "IDIC" = "FVR"
    ),
    trait_value = case_when(
      trait == "FVR" & trait_value == 1 ~ 1,
      trait == "FVR" & trait_value == 3 ~ 2,
      trait == "FVR" & trait_value == 5 ~ 3,
      trait == "FVR" & trait_value == 7 ~ 4,
      trait == "FVR" & trait_value == 9 ~ 5,
      TRUE ~ trait_value
    ),
    treatment = recode(treatment, "CTRL" = "Control", "TRTD" = "Fe-deficiency"),
    Day = factor(Day, levels = c("15", "28", "45"))
  )

# Match control and Fe-deficient observations by accession. The continuous
# trait comparisons use the paired values on each row.
paired_wide <- trait_data_recode %>%
  transmute(ENTRY_NO, DESIGNATION, Day, Trait = trait,
            treatment, Value = as.numeric(trait_value)) %>%
  pivot_wider(names_from = treatment, values_from = Value) %>%
  filter(!is.na(Control), !is.na(`Fe-deficiency`))

dat_paired <- paired_wide %>%
  pivot_longer(c(Control, `Fe-deficiency`),
               names_to = "treatment", values_to = "Value") %>%
  mutate(treatment = factor(treatment,
                            levels = c("Fe-deficiency", "Control")))

get_pvals <- function(data, trait_name) {
  data %>%
    filter(Trait == trait_name) %>%
    group_by(Day) %>%
    summarise(
      n_pairs = n(),
      Mean_Control = mean(Control),
      Mean_Fe_deficiency = mean(`Fe-deficiency`),
      Mean_paired_difference_Fe_minus_Control =
        mean(`Fe-deficiency` - Control),
      Median_paired_difference_Fe_minus_Control =
        median(`Fe-deficiency` - Control),
      p_value = tryCatch(
        wilcox.test(Control, `Fe-deficiency`, paired = TRUE,
                    alternative = "two.sided", exact = FALSE)$p.value,
        error = function(e) NA_real_
      ),
      .groups = "drop"
    ) %>%
    mutate(
      p_label = case_when(
        is.na(p_value) ~ "P = NA",
        p_value < 0.001 ~ "P < 0.001",
        TRUE ~ paste0("P = ", signif(p_value, 3))
      )
    )
}

cv_pvals <- get_pvals(paired_wide, "Chlorosis Severity Score")
spad_pvals <- get_pvals(paired_wide, "Chlorophyll Content")
fvr_pvals <- get_pvals(paired_wide, "FVR")

# Exact paired McNemar results at the prespecified CV threshold of 0.50.
# These replace continuous-score Wilcoxon labels in the CV panels only.
cv_mcnemar <- readr::read_csv(
  "/Users/uzeziokinedo/Documents/Paper_Submissions/Plant_genome_figures/Plant_Phenome_Revision/Phenotypic_Analyses_Timepoint_Matched_Cohorts/McNemar_Weighted_Unweighted_CV/timepoint_matched_exact_McNemar_results.csv",
  show_col_types = FALSE
) %>%
  filter(Score == "Unweighted CV") %>%
  mutate(
    Day = factor(Day, levels = c("15", "28", "45")),
    p_label = case_when(
      McNemar_exact_P < 0.001 ~ "McNemar P < 0.001",
      TRUE ~ paste0("McNemar P = ", signif(McNemar_exact_P, 3))
    )
  )

make_hist <- function(trait_name, x_label, binwidth, pvals) {
  dat_paired %>%
    filter(Trait == trait_name) %>%
    ggplot(aes(x = Value, fill = treatment, color = treatment)) +
    geom_histogram(alpha = 0.48, position = "identity",
                   binwidth = binwidth, linewidth = 0.25, na.rm = TRUE) +
    facet_grid(. ~ Day, scales = "free_x") +
    geom_text(
      data = pvals,
      aes(x = -Inf, y = Inf, label = p_label),
      inherit.aes = FALSE, hjust = -0.1, vjust = 1.5, size = 3.5
    ) +
    scale_fill_manual(values = trait_colors, name = "Treatment") +
    scale_color_manual(values = trait_colors, name = "Treatment",
                       guide = "none") +
    guides(fill = guide_legend(
      override.aes = list(alpha = 0.8, color = NA))) +
    labs(x = x_label, y = "Count") +
    theme_minimal(base_size = 13) +
    theme(
      strip.text = element_text(face = "bold"),
      axis.title = element_text(face = "bold"),
      legend.title = element_text(face = "bold")
    )
}

p_cv <- make_hist("Chlorosis Severity Score",
                  "Computer Vision Score (CV)", 0.02, cv_mcnemar) +
  geom_vline(
    xintercept = 0.50,
    linetype = "dashed",
    colour = "grey25",
    linewidth = 0.65
  )
p_spad <- make_hist("Chlorophyll Content",
                    "Chlorophyll Content (CC)", 1, spad_pvals)

p_fvr <- dat_paired %>%
  filter(Trait == "FVR") %>%
  mutate(Value = factor(Value, levels = 1:5)) %>%
  ggplot(aes(x = Value, fill = treatment, color = treatment)) +
  geom_bar(position = "dodge", alpha = 0.72, linewidth = 0.3) +
  facet_grid(. ~ Day) +
  geom_text(
    data = fvr_pvals,
    aes(x = 1, y = Inf, label = p_label),
    inherit.aes = FALSE, hjust = -0.1, vjust = 1.5, size = 3.5
  ) +
  scale_x_discrete(na.translate = FALSE) +
  scale_fill_manual(values = trait_colors, name = "Treatment") +
  scale_color_manual(values = trait_colors, name = "Treatment",
                     guide = "none") +
  guides(fill = guide_legend(
    override.aes = list(alpha = 0.8, color = NA))) +
  labs(x = "Field Visual Rating (FVR)", y = "Count") +
  theme_minimal(base_size = 13) +
  theme(
    strip.text = element_text(face = "bold"),
    axis.title = element_text(face = "bold"),
    legend.title = element_text(face = "bold")
  )

common_legend <- cowplot::get_legend(
  p_fvr + theme(
    legend.position = "bottom",
    legend.text = element_text(color = "black"),
    legend.title = element_text(color = "black", face = "bold")
  )
)

combined_core <- (
  (p_fvr + theme(legend.position = "none")) /
  (p_cv + theme(legend.position = "none")) /
  (p_spad + theme(legend.position = "none"))
) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 17))

combined_plot <- cowplot::plot_grid(
  combined_core, common_legend, ncol = 1, rel_heights = c(1, 0.085)
)

for (ext in c("png", "pdf", "tiff")) {
  args <- list(
    filename = file.path(
      output_dir,
      paste0("Fig_4_timepoint_specific_matched_McNemar_CV.", ext)
    ),
    plot = combined_plot,
    width = 11.5,
    height = 9,
    dpi = 300,
    bg = "white"
  )
  if (ext == "tiff") args$compression <- "lzw"
  do.call(ggsave, args)
}

stats_table <- bind_rows(
  cv_pvals %>% mutate(Trait = "Chlorosis Severity Score (CV)"),
  spad_pvals %>% mutate(Trait = "Chlorophyll Content (CC)"),
  fvr_pvals %>% mutate(Trait = "Field Visual Rating (FVR)")
) %>%
  mutate(
    Direction = case_when(
      Mean_paired_difference_Fe_minus_Control > 0 ~ "Fe-def > Control",
      Mean_paired_difference_Fe_minus_Control < 0 ~ "Fe-def < Control",
      TRUE ~ "Equal"
    ),
    Significance = case_when(
      is.na(p_value) ~ "NA",
      p_value < 0.001 ~ "***",
      p_value < 0.01 ~ "**",
      p_value < 0.05 ~ "*",
      TRUE ~ "ns"
    )
  ) %>%
  select(Trait, Day, n_pairs, Mean_Control, Mean_Fe_deficiency,
         Mean_paired_difference_Fe_minus_Control,
         Median_paired_difference_Fe_minus_Control,
         Direction, p_value, p_label, Significance) %>%
  arrange(Trait, Day)

write_csv(stats_table,
          file.path(output_dir,
                    "timepoint_specific_paired_Wilcoxon_results.csv"))

displayed_tests <- bind_rows(
  cv_mcnemar %>%
    transmute(
      Trait = "Chlorosis Severity Score (CV)",
      Day = as.character(Day),
      N = N_paired_accessions,
      Test = "Exact two-sided McNemar test at CV >= 0.50",
      P_value = McNemar_exact_P,
      P_value_BH = McNemar_exact_P_BH_within_score
    ),
  spad_pvals %>%
    transmute(
      Trait = "Chlorophyll Content (CC)",
      Day = as.character(Day),
      N = n_pairs,
      Test = "Two-sided paired Wilcoxon signed-rank test",
      P_value = p_value,
      P_value_BH = NA_real_
    ),
  fvr_pvals %>%
    transmute(
      Trait = "Field Visual Rating (FVR)",
      Day = as.character(Day),
      N = n_pairs,
      Test = "Two-sided paired Wilcoxon signed-rank test",
      P_value = p_value,
      P_value_BH = NA_real_
    )
)
write_csv(
  displayed_tests,
  file.path(output_dir, "Fig_4_timepoint_matched_displayed_tests.csv")
)

fixed_377 <- read_csv(
  file.path(base_dir, "Fig_4_common_cohort_paired_Wilcoxon_results.csv"),
  show_col_types = FALSE
) %>%
  transmute(
    Trait, Day = as.character(Day),
    Fixed_n = n_pairs,
    Fixed_Mean_Control = Mean_Control,
    Fixed_Mean_Fe_deficiency = Mean_Fe_deficiency,
    Fixed_Direction = Direction,
    Fixed_p_value = p_value,
    Fixed_Significance = Significance
  )

comparison <- stats_table %>%
  mutate(Day = as.character(Day)) %>%
  left_join(fixed_377, by = c("Trait", "Day")) %>%
  mutate(
    Additional_n = n_pairs - Fixed_n,
    Timepoint_Mean_difference =
      Mean_paired_difference_Fe_minus_Control,
    Fixed_Mean_difference =
      Fixed_Mean_Fe_deficiency - Fixed_Mean_Control,
    Direction_changed = Direction != Fixed_Direction,
    Significance_changed = Significance != Fixed_Significance,
    Same_inference = !Direction_changed & !Significance_changed
  ) %>%
  select(
    Trait, Day, Fixed_n, n_pairs, Additional_n,
    Fixed_Mean_Control, Mean_Control,
    Fixed_Mean_Fe_deficiency, Mean_Fe_deficiency,
    Fixed_Mean_difference, Timepoint_Mean_difference,
    Fixed_Direction, Direction, Direction_changed,
    Fixed_p_value, p_value,
    Fixed_Significance, Significance,
    Significance_changed, Same_inference
  )

write_csv(comparison,
          file.path(output_dir,
                    "comparison_with_fixed_377_cohort.csv"))

summary_lines <- c(
  "TIMEPOINT-SPECIFIC MATCHED-COHORT SENSITIVITY ANALYSIS",
  "",
  "Cohort definition:",
  "Day 15: complete paired CV and FVR measurements in control and Fe-deficiency.",
  "Days 28 and 45: complete paired CV, FVR, and CC measurements in control and Fe-deficiency.",
  "",
  paste0(
    "Matched accessions: ",
    paste0(cohort_counts$Day, " DAS = ",
           cohort_counts$Timepoint_specific_matched_n,
           " (", ifelse(cohort_counts$Additional_accessions >= 0, "+", ""),
           cohort_counts$Additional_accessions,
           " relative to fixed n=377)", collapse = "; ")
  ),
  "",
  paste0("Comparisons with changed effect direction: ",
         sum(comparison$Direction_changed, na.rm = TRUE), " of ",
         nrow(comparison)),
  paste0("Comparisons with changed significance category: ",
         sum(comparison$Significance_changed, na.rm = TRUE), " of ",
         nrow(comparison)),
  paste0("Comparisons with the same direction and significance category: ",
         sum(comparison$Same_inference, na.rm = TRUE), " of ",
         nrow(comparison))
)

write_lines(summary_lines,
            file.path(output_dir, "sensitivity_analysis_summary.txt"))

print(cohort_counts)
print(stats_table)
print(comparison)
cat(paste(summary_lines, collapse = "\n"), "\n")
