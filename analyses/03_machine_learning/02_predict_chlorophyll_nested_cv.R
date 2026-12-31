set.seed(123)

# Predict chlorophyll content from unweighted and severity-weighted CV scores.
# Five outer folds estimate performance and five inner folds select XGBoost
# settings. Folds are grouped by accession so repeated observations from the
# same accession never occur in both training and validation data.

suppressPackageStartupMessages({
  library(tidyverse)
  library(xgboost)
  library(cowplot)
})

phenotype_file <- Sys.getenv(
  "IDIC_PHENOTYPE_FILE",
  paste0(
    "~/Documents/Paper_Submissions/Plant_genome_figures/",
    "Plant_Phenome_Revision/Weighted CV Score Adjusted Means and LSD/",
    "idc_scores_with_weighted_cv_scores.csv"
  )
)
subpopulation_file <- Sys.getenv(
  "IDIC_SUBPOPULATION_FILE",
  "~/Downloads/snp3kvars-LOC_OS03G23900-8607081988673284335.csv"
)
output_dir <- Sys.getenv(
  "IDIC_ML_OUTPUT_DIR",
  paste0(
    "~/Documents/Paper_Submissions/Plant_genome_figures/",
    "Plant_Phenome_Revision/ML classification/Final_377_Nested_CV/",
    "Chlorophyll_Prediction"
  )
)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

checks <- c("Anjali", "BPT5204", "IR64", "MTU1010", "Swarna", "Vandana")
fvr_columns <- c(paste0("CTRL_IDIC_", 1:3), paste0("TRTD_IDIC_", 1:3))
cv_columns <- c(
  paste0("CTRL_CV_SCORE_", 1:3), paste0("TRTD_CV_SCORE_", 1:3)
)
weighted_columns <- c(
  paste0("CTRL_WEIGHTED_CV_SCORE_", 1:3),
  paste0("TRTD_WEIGHTED_CV_SCORE_", 1:3)
)
spad_columns <- c(
  paste0("CTRL_AVG_SPAD_", 1:2), paste0("TRTD_AVG_SPAD_", 1:2)
)
complete_case_columns <- c(fvr_columns, cv_columns, spad_columns)

subpopulation <- read.csv(subpopulation_file) %>%
  mutate(
    JAPONICA.NIPPONBARE.POSITIONS = sub(
      "(([^:]*:){2}[^:]*).*", "\\1", JAPONICA.NIPPONBARE.POSITIONS
    )
  ) %>%
  rename(DESIGNATION = JAPONICA.NIPPONBARE.POSITIONS) %>%
  select(DESIGNATION, SUBPOPULATION) %>%
  distinct()

phenotype <- read.csv(phenotype_file) %>%
  filter(!DESIGNATION %in% checks) %>%
  mutate(
    across(
      all_of(c(complete_case_columns, weighted_columns)),
      ~ suppressWarnings(as.numeric(as.character(.x)))
    ),
    ENTRY_NO = as.character(ENTRY_NO),
    Bed = factor(ceiling(as.numeric(PLOT.NO.) / 192))
  ) %>%
  filter(if_all(all_of(complete_case_columns), ~ !is.na(.x))) %>%
  left_join(subpopulation, by = "DESIGNATION") %>%
  mutate(SUBPOPULATION = replace_na(SUBPOPULATION, "Unknown"))

stopifnot(
  nrow(phenotype) == 377,
  n_distinct(phenotype$DESIGNATION) == 377,
  all(complete.cases(phenotype[weighted_columns]))
)

make_chlorophyll_data <- function(data) {
  map_dfr(c("CTRL", "TRTD"), function(prefix) {
    map_dfr(1:2, function(time_number) {
      cv_time_number <- time_number + 1
      tibble(
        ENTRY_NO = data$ENTRY_NO,
        DESIGNATION = data$DESIGNATION,
        Bed = data$Bed,
        SUBPOPULATION = data$SUBPOPULATION,
        Treatment = if_else(prefix == "CTRL", "Control", "Fe-deficiency"),
        Day = c("28", "45")[time_number],
        Chlorophyll_Content = data[[paste0(prefix, "_AVG_SPAD_", time_number)]],
        Unweighted_CV = data[[paste0(prefix, "_CV_SCORE_", cv_time_number)]],
        Weighted_CV = data[[paste0(
          prefix, "_WEIGHTED_CV_SCORE_", cv_time_number
        )]]
      )
    })
  }) %>%
    mutate(
      Treatment = factor(Treatment, levels = c("Control", "Fe-deficiency")),
      Day = factor(Day, levels = c("28", "45")),
      Bed = factor(Bed),
      SUBPOPULATION = factor(SUBPOPULATION)
    )
}

model_data <- make_chlorophyll_data(phenotype)
stopifnot(nrow(model_data) == 377 * 4, complete.cases(model_data))
write_csv(model_data, file.path(output_dir, "chlorophyll_prediction_data.csv"))

make_group_folds <- function(accession, k, seed) {
  set.seed(seed)
  ids <- sample(unique(as.character(accession)))
  allocation <- rep(seq_len(k), length.out = length(ids))
  test <- lapply(seq_len(k), function(i) which(accession %in% ids[allocation == i]))
  training <- lapply(test, function(i) setdiff(seq_along(accession), i))
  names(test) <- names(training) <- paste0("Fold", seq_len(k))
  list(training = training, test = test)
}

# Compare held-out prediction errors with the variation around the mean.
# This measure can be negative when predictions perform poorly.
predictive_r_squared <- function(observed, predicted) {
  1 - sum((observed - predicted)^2) /
    sum((observed - mean(observed))^2)
}

xgb_grid <- expand.grid(
  nrounds = c(50, 100),
  max_depth = c(3, 6),
  eta = c(0.1, 0.3),
  gamma = 0,
  colsample_bytree = 0.8,
  min_child_weight = 1,
  subsample = 0.8
)

xgb_parameters <- function(settings) {
  list(
    objective = "reg:squarederror",
    eval_metric = "rmse",
    max_depth = settings$max_depth,
    eta = settings$eta,
    gamma = settings$gamma,
    colsample_bytree = settings$colsample_bytree,
    min_child_weight = settings$min_child_weight,
    subsample = settings$subsample,
    nthread = 1
  )
}

outer_folds <- make_group_folds(model_data$ENTRY_NO, 5, 456)

run_nested_prediction <- function(score_column, score_label) {
  predictors <- model_data %>%
    transmute(
      CV_Score = .data[[score_column]], Treatment, Day, SUBPOPULATION, Bed
    )
  design_matrix <- model.matrix(~ . - 1, data = predictors)
  observed <- model_data$Chlorophyll_Content
  prediction_list <- list()
  tuning_list <- list()

  for (outer_number in seq_len(5)) {
    message(score_label, ": outer fold ", outer_number, " of 5")
    outer_train <- outer_folds$training[[outer_number]]
    outer_test <- outer_folds$test[[outer_number]]
    inner_folds <- make_group_folds(
      model_data$ENTRY_NO[outer_train], 5, 500 + outer_number
    )

    # Choose XGBoost settings by inner-fold RMSE. Report performance using
    # predictions from the held-out outer accessions.
    grid_results <- vector("list", nrow(xgb_grid))
    for (grid_number in seq_len(nrow(xgb_grid))) {
      settings <- xgb_grid[grid_number, ]
      inner_rmse <- numeric(5)

      for (inner_number in seq_len(5)) {
        inner_train <- outer_train[inner_folds$training[[inner_number]]]
        inner_test <- outer_train[inner_folds$test[[inner_number]]]
        set.seed(6000 + outer_number * 100 + grid_number * 10 + inner_number)
        model <- xgb.train(
          params = xgb_parameters(settings),
          data = xgb.DMatrix(
            design_matrix[inner_train, , drop = FALSE],
            label = observed[inner_train]
          ),
          nrounds = settings$nrounds,
          verbose = 0
        )
        predicted <- predict(
          model,
          xgb.DMatrix(design_matrix[inner_test, , drop = FALSE])
        )
        inner_rmse[inner_number] <- sqrt(
          mean((observed[inner_test] - predicted)^2)
        )
      }

      grid_results[[grid_number]] <- bind_cols(
        tibble(Grid = grid_number),
        settings,
        tibble(
          Mean_Inner_RMSE = mean(inner_rmse),
          SD_Inner_RMSE = sd(inner_rmse)
        )
      )
    }

    grid_results <- bind_rows(grid_results) %>%
      arrange(Mean_Inner_RMSE, max_depth, nrounds) %>%
      mutate(
        Score = score_label,
        OuterFold = paste0("Fold", outer_number),
        .before = 1
      )
    tuning_list[[outer_number]] <- grid_results
    best_settings <- xgb_grid[grid_results$Grid[1], ]

    set.seed(7000 + outer_number)
    final_model <- xgb.train(
      params = xgb_parameters(best_settings),
      data = xgb.DMatrix(
        design_matrix[outer_train, , drop = FALSE],
        label = observed[outer_train]
      ),
      nrounds = best_settings$nrounds,
      verbose = 0
    )
    predicted <- predict(
      final_model,
      xgb.DMatrix(design_matrix[outer_test, , drop = FALSE])
    )
    prediction_list[[outer_number]] <- tibble(
      rowIndex = outer_test,
      OuterFold = paste0("Fold", outer_number),
      Score = score_label,
      Observed = observed[outer_test],
      Predicted = as.numeric(predicted)
    )
  }

  list(
    predictions = bind_rows(prediction_list),
    tuning = bind_rows(tuning_list)
  )
}

unweighted_result <- run_nested_prediction("Unweighted_CV", "Unweighted CV")
weighted_result <- run_nested_prediction("Weighted_CV", "Weighted CV")

predictions <- bind_rows(
  unweighted_result$predictions,
  weighted_result$predictions
) %>%
  arrange(Score, rowIndex)
tuning <- bind_rows(unweighted_result$tuning, weighted_result$tuning)

outer_metrics <- predictions %>%
  group_by(Score, OuterFold) %>%
  summarise(
    Predictive_Rsquared = predictive_r_squared(Observed, Predicted),
    RMSE = sqrt(mean((Observed - Predicted)^2)),
    MAE = mean(abs(Observed - Predicted)),
    .groups = "drop"
  )

model_summary <- outer_metrics %>%
  group_by(Score) %>%
  summarise(
    Accessions = 377,
    Observations = nrow(model_data),
    Outer_folds = 5,
    Inner_folds = 5,
    Mean_Predictive_Rsquared = mean(Predictive_Rsquared),
    SD_Predictive_Rsquared = sd(Predictive_Rsquared),
    Mean_RMSE = mean(RMSE),
    SD_RMSE = sd(RMSE),
    Mean_MAE = mean(MAE),
    SD_MAE = sd(MAE),
    .groups = "drop"
  )

accession_means <- model_data %>%
  group_by(ENTRY_NO) %>%
  summarise(
    Mean_Chlorophyll = mean(Chlorophyll_Content),
    Mean_Unweighted_CV = mean(Unweighted_CV),
    Mean_Weighted_CV = mean(Weighted_CV),
    .groups = "drop"
  )

correlation_summary <- map_dfr(
  c(Unweighted_CV = "Mean_Unweighted_CV", Weighted_CV = "Mean_Weighted_CV"),
  function(score_column) {
    test <- cor.test(
      accession_means[[score_column]],
      accession_means$Mean_Chlorophyll,
      method = "pearson"
    )
    tibble(
      Score = if_else(
        score_column == "Mean_Unweighted_CV", "Unweighted CV", "Weighted CV"
      ),
      Accessions = nrow(accession_means),
      Pearson_r = unname(test$estimate),
      P_value = test$p.value
    )
  }
)

correlation_by_context <- model_data %>%
  pivot_longer(
    c(Unweighted_CV, Weighted_CV),
    names_to = "Score",
    values_to = "CV_Score"
  ) %>%
  group_by(Score, Day, Treatment) %>%
  summarise(
    Accessions = n_distinct(ENTRY_NO),
    Pearson_r = cor(CV_Score, Chlorophyll_Content),
    P_value = cor.test(CV_Score, Chlorophyll_Content)$p.value,
    .groups = "drop"
  ) %>%
  mutate(
    Score = recode(
      Score, Unweighted_CV = "Unweighted CV", Weighted_CV = "Weighted CV"
    )
  )

s3_annotations <- correlation_by_context %>%
  filter(Score == "Unweighted CV") %>%
  mutate(
    label = paste0(
      "Pearson r = ", sprintf("%.3f", Pearson_r),
      "\nP ", if_else(P_value < 0.001, "< 0.001", paste0("= ", sprintf("%.3f", P_value)))
    )
  )

s3_figure <- ggplot(
  model_data,
  aes(x = Chlorophyll_Content, y = Unweighted_CV)
) +
  geom_point(color = "#00A087", alpha = 0.50, size = 1.6) +
  geom_smooth(
    method = "lm", color = "black", fill = "grey80",
    linewidth = 0.8, se = TRUE
  ) +
  facet_grid(Day ~ Treatment) +
  geom_text(
    data = s3_annotations,
    aes(x = -Inf, y = Inf, label = label),
    inherit.aes = FALSE,
    hjust = -0.05,
    vjust = 1.15,
    size = 3.8
  ) +
  labs(
    x = "Chlorophyll content per accession",
    y = "CV score per accession"
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "grey90", color = "grey40"),
    strip.text = element_text(size = 11)
  )

s4_annotations <- correlation_by_context %>%
  filter(Score == "Weighted CV") %>%
  mutate(
    label = paste0(
      "Pearson r = ", sprintf("%.3f", Pearson_r),
      "\nP ", if_else(P_value < 0.001, "< 0.001", paste0("= ", sprintf("%.3f", P_value)))
    )
  )

s4_figure <- ggplot(
  model_data,
  aes(x = Chlorophyll_Content, y = Weighted_CV)
) +
  geom_point(color = "#E64B35", alpha = 0.50, size = 1.6) +
  geom_smooth(
    method = "lm", color = "black", fill = "grey80",
    linewidth = 0.8, se = TRUE
  ) +
  facet_grid(Day ~ Treatment) +
  geom_text(
    data = s4_annotations,
    aes(x = -Inf, y = Inf, label = label),
    inherit.aes = FALSE,
    hjust = -0.05,
    vjust = 1.15,
    size = 3.8
  ) +
  labs(
    x = "Chlorophyll content per accession",
    y = "Weighted CV score per accession"
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "grey90", color = "grey40"),
    strip.text = element_text(size = 11)
  )

write_csv(predictions, file.path(output_dir, "chlorophyll_nested_predictions.csv"))
write_csv(tuning, file.path(output_dir, "chlorophyll_nested_tuning.csv"))
write_csv(outer_metrics, file.path(output_dir, "chlorophyll_outer_fold_metrics.csv"))
write_csv(model_summary, file.path(output_dir, "chlorophyll_model_summary.csv"))
write_csv(accession_means, file.path(output_dir, "chlorophyll_CV_accession_means.csv"))
write_csv(correlation_summary, file.path(output_dir, "chlorophyll_CV_correlation_summary.csv"))
write_csv(
  correlation_by_context,
  file.path(output_dir, "chlorophyll_CV_correlation_by_context.csv")
)

ggsave(
  file.path(output_dir, "S7_Fig_CV_chlorophyll_correlations.png"),
  s3_figure, width = 8.1, height = 6, dpi = 300, bg = "white"
)
ggsave(
  file.path(output_dir, "S7_Fig_CV_chlorophyll_correlations.tiff"),
  s3_figure, width = 8.1, height = 6, dpi = 300,
  compression = "lzw", bg = "white"
)
ggsave(
  file.path(output_dir, "S8_Fig_weighted_CV_chlorophyll_correlations.png"),
  s4_figure, width = 8.1, height = 6, dpi = 300, bg = "white"
)
ggsave(
  file.path(output_dir, "S8_Fig_weighted_CV_chlorophyll_correlations.tiff"),
  s4_figure, width = 8.1, height = 6, dpi = 300,
  compression = "lzw", bg = "white"
)

score_colors <- c("Unweighted CV" = "#00A087", "Weighted CV" = "#E64B35")

correlation_plot <- function(score, score_column, y_label) {
  correlation <- correlation_summary %>% filter(Score == score)
  ggplot(
    accession_means,
    aes(x = Mean_Chlorophyll, y = .data[[score_column]])
  ) +
    geom_point(color = score_colors[[score]], alpha = 0.55, size = 1.5) +
    geom_smooth(method = "lm", color = "black", fill = "grey80", linewidth = 0.7) +
    annotate(
      "text", x = -Inf, y = Inf,
      label = paste0(
        "Pearson r = ", sprintf("%.3f", correlation$Pearson_r),
        ", P ", if_else(correlation$P_value < 0.001, "< 0.001", paste0("= ", sprintf("%.3f", correlation$P_value)))
      ),
      hjust = -0.05, vjust = 1.4, size = 3.8
    ) +
    labs(x = "Mean chlorophyll content per accession", y = y_label) +
    theme_bw(base_size = 11) +
    theme(panel.grid.minor = element_blank())
}

prediction_plot <- function(score) {
  summary_row <- model_summary %>% filter(Score == score)
  ggplot(
    predictions %>% filter(Score == score),
    aes(x = Observed, y = Predicted)
  ) +
    geom_point(color = score_colors[[score]], alpha = 0.45, size = 1.3) +
    geom_abline(linetype = "dashed", color = "black", linewidth = 0.7) +
    annotate(
      "text", x = -Inf, y = Inf,
      label = paste0(
        "Predictive R2 = ", sprintf("%.3f", summary_row$Mean_Predictive_Rsquared),
        " +/- ", sprintf("%.3f", summary_row$SD_Predictive_Rsquared),
        "\nRMSE = ", sprintf("%.2f", summary_row$Mean_RMSE),
        " +/- ", sprintf("%.2f", summary_row$SD_RMSE)
      ),
      hjust = -0.05, vjust = 1.25, size = 3.8
    ) +
    labs(
      x = "Observed chlorophyll content",
      y = "Nested-CV predicted chlorophyll content"
    ) +
    theme_bw(base_size = 11) +
    theme(panel.grid.minor = element_blank())
}

unweighted_correlation <- correlation_plot(
  "Unweighted CV", "Mean_Unweighted_CV", "Mean CV score per accession"
)
unweighted_prediction <- prediction_plot("Unweighted CV")
weighted_correlation <- correlation_plot(
  "Weighted CV", "Mean_Weighted_CV",
  "Mean weighted CV score per accession"
)
weighted_prediction <- prediction_plot("Weighted CV")

figure <- plot_grid(
  unweighted_correlation,
  unweighted_prediction,
  weighted_correlation,
  weighted_prediction,
  labels = c("A", "B", "C", "D"),
  label_size = 16,
  ncol = 2,
  align = "hv"
)

unweighted_figure <- plot_grid(
  unweighted_correlation,
  unweighted_prediction,
  labels = c("A", "B"),
  label_size = 16,
  ncol = 2,
  align = "hv"
)

weighted_figure <- plot_grid(
  weighted_correlation,
  weighted_prediction,
  labels = c("A", "B"),
  label_size = 16,
  ncol = 2,
  align = "hv"
)

ggsave(
  file.path(output_dir, "Combined_chlorophyll_prediction.png"),
  figure, width = 11, height = 9, dpi = 300, bg = "white"
)
ggsave(
  file.path(output_dir, "Fig_3_chlorophyll_prediction.png"),
  unweighted_figure, width = 10, height = 5, dpi = 300, bg = "white"
)
ggsave(
  file.path(output_dir, "Fig_3_chlorophyll_prediction.tiff"),
  unweighted_figure, width = 10, height = 5, dpi = 300,
  compression = "lzw", bg = "white"
)
ggsave(
  file.path(output_dir, "S3_Fig_weighted_chlorophyll_prediction.png"),
  weighted_figure, width = 10, height = 5, dpi = 300, bg = "white"
)
ggsave(
  file.path(output_dir, "S3_Fig_weighted_chlorophyll_prediction.tiff"),
  weighted_figure, width = 10, height = 5, dpi = 300,
  compression = "lzw", bg = "white"
)
ggsave(
  file.path(output_dir, "Combined_chlorophyll_prediction.tiff"),
  figure, width = 11, height = 9, dpi = 300, compression = "lzw", bg = "white"
)

print(model_summary)
print(correlation_summary)
