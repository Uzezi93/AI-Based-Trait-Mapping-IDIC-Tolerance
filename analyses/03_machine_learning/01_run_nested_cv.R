set.seed(123)

suppressPackageStartupMessages({
  library(tidyverse)
  library(caret)
  library(randomForest)
  library(kernlab)
  library(xgboost)
  library(pROC)
  library(cowplot)
  library(viridis)
})

if (requireNamespace("foreach", quietly = TRUE)) {
  foreach::registerDoSEQ()
}

output_dir <- Sys.getenv("IDIC_ML_OUTPUT_DIR", unset = paste0(
  "~/Documents/Paper_Submissions/Plant_genome_figures/",
  "Plant_Phenome_Revision/ML classification/Final_377_Nested_CV"
))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

phenotype_file <- Sys.getenv("IDIC_PHENOTYPE_FILE", unset = paste0(
  "~/Documents/Paper_Submissions/Plant_genome_figures/",
  "Plant_Phenome_Revision/Weighted CV Score Adjusted Means and LSD/",
  "idc_scores_with_weighted_cv_scores.csv"
))
subpopulation_file <- Sys.getenv(
  "IDIC_SUBPOPULATION_FILE",
  "~/Downloads/snp3kvars-LOC_OS03G23900-8607081988673284335.csv"
)

checks <- c("Anjali", "BPT5204", "IR64", "MTU1010", "Swarna", "Vandana")
fvr_columns <- c(paste0("CTRL_IDIC_", 1:3), paste0("TRTD_IDIC_", 1:3))
cv_columns <- c(
  paste0("CTRL_CV_SCORE_", 1:3),
  paste0("TRTD_CV_SCORE_", 1:3)
)
weighted_columns <- c(
  paste0("CTRL_WEIGHTED_CV_SCORE_", 1:3),
  paste0("TRTD_WEIGHTED_CV_SCORE_", 1:3)
)
spad_columns <- c(
  paste0("CTRL_AVG_SPAD_", 1:2),
  paste0("TRTD_AVG_SPAD_", 1:2)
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

make_long_data <- function(data) {
  map_dfr(c("CTRL", "TRTD"), function(prefix) {
    map_dfr(1:3, function(time_number) {
      tibble(
        ENTRY_NO = data$ENTRY_NO,
        DESIGNATION = data$DESIGNATION,
        Bed = data$Bed,
        SUBPOPULATION = data$SUBPOPULATION,
        Treatment = if_else(prefix == "CTRL", "Control", "Fe-deficiency"),
        Day = c("15", "28", "45")[time_number],
        FVR_original = data[[paste0(prefix, "_IDIC_", time_number)]],
        Unweighted_CV = data[[paste0(prefix, "_CV_SCORE_", time_number)]],
        Weighted_CV = data[[paste0(
          prefix, "_WEIGHTED_CV_SCORE_", time_number
        )]]
      )
    })
  }) %>%
    mutate(
      FVR = recode(FVR_original, `1` = 1, `3` = 2, `5` = 3, `7` = 4, `9` = 5),
      FVR_class = case_when(
        FVR <= 2 ~ "Class_1_2",
        FVR == 3 ~ "Class_3",
        FVR >= 4 ~ "Class_4_5"
      ),
      FVR_class = factor(
        FVR_class, levels = c("Class_1_2", "Class_3", "Class_4_5")
      ),
      Treatment = factor(
        Treatment, levels = c("Control", "Fe-deficiency")
      ),
      Day = factor(Day, levels = c("15", "28", "45")),
      SUBPOPULATION = factor(SUBPOPULATION),
      Bed = factor(Bed)
    )
}

model_data <- make_long_data(phenotype)
stopifnot(nrow(model_data) == 377 * 6)
write_csv(model_data, file.path(output_dir, "ML_377_complete_case_data.csv"))

write_csv(
  tibble(
    Accessions = n_distinct(model_data$ENTRY_NO),
    Observations = nrow(model_data),
    Outer_folds = 5,
    Inner_folds = 5
  ),
  file.path(output_dir, "ML_population_summary.csv")
)

# Assign each accession once so its observations from different days and
# environments stay together.
make_group_folds <- function(accession, k, seed) {
  set.seed(seed)
  ids <- sample(unique(as.character(accession)))
  allocation <- rep(seq_len(k), length.out = length(ids))
  test <- lapply(seq_len(k), function(i) which(accession %in% ids[allocation == i]))
  training <- lapply(test, function(i) setdiff(seq_along(accession), i))
  names(test) <- names(training) <- paste0("Fold", seq_len(k))
  list(training = training, test = test)
}

safe_mean <- function(x) {
  if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
}

macro_summary <- function(data, lev = NULL, model = NULL) {
  cm <- confusionMatrix(
    factor(data$pred, levels = lev), factor(data$obs, levels = lev)
  )
  by_class <- as.data.frame(cm$byClass)
  c(
    Accuracy = unname(cm$overall["Accuracy"]),
    Kappa = unname(cm$overall["Kappa"]),
    Macro_F1 = safe_mean(by_class$F1)
  )
}

calculate_metrics <- function(observed, predicted, levels) {
  cm <- confusionMatrix(
    factor(predicted, levels = levels),
    factor(observed, levels = levels)
  )
  by_class <- as.data.frame(cm$byClass)
  tibble(
    Accuracy = unname(cm$overall["Accuracy"]),
    Kappa = unname(cm$overall["Kappa"]),
    Macro_F1 = safe_mean(by_class$F1),
    Macro_Precision = safe_mean(by_class$Precision),
    Macro_Recall = safe_mean(by_class$Recall),
    Macro_Balanced_Accuracy = safe_mean(by_class[, "Balanced Accuracy"])
  )
}

as_probability_matrix <- function(probability) {
  if (is.null(dim(probability))) {
    probability <- matrix(
      probability, ncol = length(class_levels), byrow = TRUE
    )
  } else {
    probability <- as.matrix(probability)
  }
  colnames(probability) <- class_levels
  probability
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

class_levels <- levels(model_data$FVR_class)
class_number <- as.integer(model_data$FVR_class) - 1
outer_folds <- make_group_folds(model_data$ENTRY_NO, 5, 123)
previous_prediction_file <- file.path(output_dir, "nested_CV_predictions.csv")
previous_tuning_file <- file.path(output_dir, "nested_CV_tuning.csv")
# Reuse predictions only when explicitly rebuilding plots from the same folds.
reuse_non_xgb <- identical(Sys.getenv("IDIC_REUSE_ML_RESULTS"), "1") &&
  file.exists(previous_prediction_file) &&
  file.exists(previous_tuning_file)
if (reuse_non_xgb) {
  previous_predictions <- read_csv(previous_prediction_file, show_col_types = FALSE)
  previous_tuning <- read_csv(previous_tuning_file, show_col_types = FALSE)
}

run_nested_analysis <- function(score_column, score_label) {
  predictors <- model_data %>%
    transmute(
      CV_Score = .data[[score_column]], Treatment, Day, SUBPOPULATION, Bed
    )
  design_matrix <- model.matrix(~ . - 1, data = predictors)
  predictions <- list()
  tuning <- list()
  prediction_index <- 1
  tuning_index <- 1

  for (outer_number in seq_along(outer_folds$training)) {
    outer_train <- outer_folds$training[[outer_number]]
    outer_test <- outer_folds$test[[outer_number]]
    # Tune settings only on the outer training set. The outer test accessions
    # are held back until prediction.
    inner_folds <- make_group_folds(
      model_data$ENTRY_NO[outer_train], 5, 100 + outer_number
    )
    inner_control <- trainControl(
      method = "cv",
      number = 5,
      index = inner_folds$training,
      indexOut = inner_folds$test,
      summaryFunction = macro_summary,
      savePredictions = "final",
      allowParallel = FALSE
    )

    train_x <- as.data.frame(design_matrix[outer_train, , drop = FALSE])
    test_x <- as.data.frame(design_matrix[outer_test, , drop = FALSE])
    train_y <- model_data$FVR_class[outer_train]
    test_y <- model_data$FVR_class[outer_test]

    if (reuse_non_xgb) {
      predictions[[prediction_index]] <- previous_predictions %>%
        filter(
          Score == score_label,
          Model == "Random Forest",
          Outer_fold == paste0("Fold", outer_number)
        ) %>%
        mutate(
          Observed = factor(Observed, levels = class_levels),
          Predicted = factor(Predicted, levels = class_levels)
        )
      rf_tuning <- previous_tuning %>%
        filter(
          Score == score_label,
          Model == "Random Forest",
          Outer_fold == paste0("Fold", outer_number)
        )
    } else {
      set.seed(1000 + outer_number)
      rf_fit <- train(
        x = train_x,
        y = train_y,
        method = "rf",
        trControl = inner_control,
        metric = "Macro_F1",
        ntree = 500,
        tuneLength = 5,
        importance = TRUE
      )
      predictions[[prediction_index]] <- tibble(
        Row = outer_test,
        Outer_fold = paste0("Fold", outer_number),
        Score = score_label,
        Model = "Random Forest",
        Observed = test_y,
        Predicted = predict(rf_fit, test_x)
      )
      rf_tuning <- tibble(
        Outer_fold = paste0("Fold", outer_number),
        Score = score_label,
        Model = "Random Forest",
        Settings = paste(
          names(rf_fit$bestTune), unlist(rf_fit$bestTune),
          sep = "=", collapse = "; "
        )
      )
    }
    prediction_index <- prediction_index + 1
    tuning[[tuning_index]] <- rf_tuning
    tuning_index <- tuning_index + 1

    if (reuse_non_xgb) {
      predictions[[prediction_index]] <- previous_predictions %>%
        filter(
          Score == score_label,
          Model == "SVM (Radial)",
          Outer_fold == paste0("Fold", outer_number)
        ) %>%
        mutate(
          Observed = factor(Observed, levels = class_levels),
          Predicted = factor(Predicted, levels = class_levels)
        )
      svm_tuning <- previous_tuning %>%
        filter(
          Score == score_label,
          Model == "SVM (Radial)",
          Outer_fold == paste0("Fold", outer_number)
        )
    } else {
      set.seed(2000 + outer_number)
      svm_fit <- train(
        x = train_x,
        y = train_y,
        method = "svmRadial",
        trControl = inner_control,
        metric = "Macro_F1",
        preProcess = c("zv", "center", "scale"),
        tuneLength = 10
      )
      predictions[[prediction_index]] <- tibble(
        Row = outer_test,
        Outer_fold = paste0("Fold", outer_number),
        Score = score_label,
        Model = "SVM (Radial)",
        Observed = test_y,
        Predicted = predict(svm_fit, test_x)
      )
      svm_tuning <- tibble(
        Outer_fold = paste0("Fold", outer_number),
        Score = score_label,
        Model = "SVM (Radial)",
        Settings = paste(
          names(svm_fit$bestTune), unlist(svm_fit$bestTune),
          sep = "=", collapse = "; "
        )
      )
    }
    prediction_index <- prediction_index + 1
    tuning[[tuning_index]] <- svm_tuning
    tuning_index <- tuning_index + 1

    inner_scores <- map_dfr(seq_len(nrow(xgb_grid)), function(grid_number) {
      settings <- xgb_grid[grid_number, ]
      fold_scores <- map_dbl(seq_along(inner_folds$training), function(inner_number) {
        inner_train <- inner_folds$training[[inner_number]]
        inner_test <- inner_folds$test[[inner_number]]
        params <- list(
          objective = "multi:softprob",
          eval_metric = "mlogloss",
          num_class = length(class_levels),
          max_depth = settings$max_depth,
          eta = settings$eta,
          gamma = settings$gamma,
          colsample_bytree = settings$colsample_bytree,
          min_child_weight = settings$min_child_weight,
          subsample = settings$subsample,
          nthread = 1
        )
        set.seed(3000 + outer_number * 100 + grid_number * 10 + inner_number)
        fit <- xgb.train(
          params = params,
          data = xgb.DMatrix(
            design_matrix[outer_train[inner_train], , drop = FALSE],
            label = class_number[outer_train[inner_train]]
          ),
          nrounds = settings$nrounds,
          verbose = 0
        )
        probability <- predict(
          fit,
          xgb.DMatrix(design_matrix[outer_train[inner_test], , drop = FALSE])
        )
        probability <- as_probability_matrix(probability)
        predicted <- factor(
          class_levels[max.col(probability, ties.method = "first")],
          levels = class_levels
        )
        calculate_metrics(
          model_data$FVR_class[outer_train[inner_test]],
          predicted,
          class_levels
        )$Macro_F1
      })
      bind_cols(
        tibble(Grid = grid_number),
        settings,
        tibble(
          Mean_inner_macro_F1 = mean(fold_scores),
          SD_inner_macro_F1 = sd(fold_scores)
        )
      )
    }) %>%
      arrange(desc(Mean_inner_macro_F1))

    tuning[[tuning_index]] <- inner_scores %>%
      mutate(
        Outer_fold = paste0("Fold", outer_number),
        Score = score_label,
        Model = "XGBoost",
        .before = 1
      )
    tuning_index <- tuning_index + 1

    best <- inner_scores[1, ]
    params <- list(
      objective = "multi:softprob",
      eval_metric = "mlogloss",
      num_class = length(class_levels),
      max_depth = best$max_depth,
      eta = best$eta,
      gamma = best$gamma,
      colsample_bytree = best$colsample_bytree,
      min_child_weight = best$min_child_weight,
      subsample = best$subsample,
      nthread = 1
    )
    set.seed(4000 + outer_number)
    fit <- xgb.train(
      params = params,
      data = xgb.DMatrix(
        design_matrix[outer_train, , drop = FALSE],
        label = class_number[outer_train]
      ),
      nrounds = best$nrounds,
      verbose = 0
    )
    probability <- predict(fit, xgb.DMatrix(design_matrix[outer_test, ]))
    probability <- as_probability_matrix(probability)
    predicted <- factor(
      class_levels[max.col(probability, ties.method = "first")],
      levels = class_levels
    )
    predictions[[prediction_index]] <- bind_cols(
      tibble(
        Row = outer_test,
        Outer_fold = paste0("Fold", outer_number),
        Score = score_label,
        Model = "XGBoost",
        Observed = test_y,
        Predicted = predicted
      ),
      as_tibble(probability)
    )
    prediction_index <- prediction_index + 1
  }

  list(
    predictions = bind_rows(predictions),
    tuning = bind_rows(tuning)
  )
}

unweighted <- run_nested_analysis("Unweighted_CV", "Unweighted CV")
weighted <- run_nested_analysis("Weighted_CV", "Weighted CV")

all_predictions <- bind_rows(unweighted$predictions, weighted$predictions)
all_tuning <- bind_rows(unweighted$tuning, weighted$tuning)
write_csv(all_predictions, file.path(output_dir, "nested_CV_predictions.csv"))
write_csv(all_tuning, file.path(output_dir, "nested_CV_tuning.csv"))

fold_metrics <- all_predictions %>%
  group_by(Score, Model, Outer_fold) %>%
  group_modify(~ calculate_metrics(.x$Observed, .x$Predicted, class_levels)) %>%
  ungroup()

model_summary <- fold_metrics %>%
  group_by(Score, Model) %>%
  summarise(
    Mean_accuracy = mean(Accuracy),
    SD_accuracy = sd(Accuracy),
    Mean_kappa = mean(Kappa),
    SD_kappa = sd(Kappa),
    Mean_macro_F1 = mean(Macro_F1),
    SD_macro_F1 = sd(Macro_F1),
    Mean_macro_precision = mean(Macro_Precision),
    SD_macro_precision = sd(Macro_Precision),
    Mean_macro_recall = mean(Macro_Recall),
    SD_macro_recall = sd(Macro_Recall),
    Mean_balanced_accuracy = mean(Macro_Balanced_Accuracy),
    SD_balanced_accuracy = sd(Macro_Balanced_Accuracy),
    .groups = "drop"
  )

write_csv(fold_metrics, file.path(output_dir, "nested_CV_outer_fold_metrics.csv"))
write_csv(model_summary, file.path(output_dir, "nested_CV_model_summary.csv"))

summarise_xgboost <- function(score_label) {
  prediction <- all_predictions %>%
    filter(Score == score_label, Model == "XGBoost") %>%
    arrange(Row)
  cm <- confusionMatrix(
    factor(prediction$Predicted, levels = class_levels),
    factor(prediction$Observed, levels = class_levels)
  )
  class_metrics <- as.data.frame(cm$byClass) %>%
    rownames_to_column("Class") %>%
    mutate(Score = score_label, .before = 1)
  overall <- tibble(
    Score = score_label,
    Metric = names(cm$overall),
    Value = as.numeric(cm$overall)
  )
  confusion <- as.data.frame(cm$table) %>% mutate(Score = score_label, .before = 1)

  roc_objects <- list(
    Low = roc(
      as.numeric(prediction$Observed == "Class_1_2"),
      prediction$Class_1_2,
      levels = c(0, 1), direction = "<", quiet = TRUE
    ),
    Intermediate = roc(
      as.numeric(prediction$Observed == "Class_3"),
      prediction$Class_3,
      levels = c(0, 1), direction = "<", quiet = TRUE
    ),
    High = roc(
      as.numeric(prediction$Observed == "Class_4_5"),
      prediction$Class_4_5,
      levels = c(0, 1), direction = "<", quiet = TRUE
    )
  )
  auc_table <- imap_dfr(roc_objects, function(object, class_name) {
    interval <- ci(object)
    tibble(
      Score = score_label,
      Class = class_name,
      AUC = as.numeric(auc(object)),
      CI_lower = as.numeric(interval[1]),
      CI_upper = as.numeric(interval[3])
    )
  })
  list(
    prediction = prediction,
    class_metrics = class_metrics,
    overall = overall,
    confusion = confusion,
    roc = roc_objects,
    auc = auc_table
  )
}

unweighted_xgb <- summarise_xgboost("Unweighted CV")
weighted_xgb <- summarise_xgboost("Weighted CV")

write_csv(
  bind_rows(unweighted_xgb$class_metrics, weighted_xgb$class_metrics),
  file.path(output_dir, "XGBoost_class_metrics.csv")
)
write_csv(
  bind_rows(unweighted_xgb$overall, weighted_xgb$overall),
  file.path(output_dir, "XGBoost_overall_metrics.csv")
)
write_csv(
  bind_rows(unweighted_xgb$confusion, weighted_xgb$confusion),
  file.path(output_dir, "XGBoost_confusion_matrices.csv")
)
write_csv(
  bind_rows(unweighted_xgb$auc, weighted_xgb$auc),
  file.path(output_dir, "XGBoost_AUC.csv")
)

make_abc <- function(score_column, score_label, xgb_result) {
  accession_means <- model_data %>%
    group_by(ENTRY_NO) %>%
    summarise(
      Mean_FVR = mean(FVR),
      Mean_CV = mean(.data[[score_column]]),
      .groups = "drop"
    )
  correlation <- cor.test(
    accession_means$Mean_CV,
    accession_means$Mean_FVR,
    method = "spearman",
    exact = FALSE
  )
  write_csv(
    tibble(
      Score = score_label,
      N_accessions = nrow(accession_means),
      Spearman_rho = as.numeric(correlation$estimate),
      P_value = correlation$p.value
    ),
    file.path(
      output_dir,
      paste0(gsub(" ", "_", score_label), "_FVR_correlation.csv")
    )
  )

  panel_a <- ggplot(
    model_data,
    aes(x = factor(FVR), y = .data[[score_column]], fill = factor(FVR))
  ) +
    geom_boxplot(width = 0.78, outlier.alpha = 0.55, color = "black") +
    scale_fill_viridis_d(option = "D", end = 0.98, guide = "none") +
    labs(
      subtitle = paste0(
        "Spearman \u03c1 = ", round(correlation$estimate, 3),
        ", P ", if_else(correlation$p.value < 2e-16, "< 2e-16", paste0("= ", format.pval(correlation$p.value, digits = 2)))
      ),
      x = "FVR",
      y = score_label
    ) +
    theme_bw(base_size = 12) +
    theme(panel.grid.minor = element_blank())

  panel_b <- ggplot(
    model_data,
    aes(x = .data[[score_column]], fill = FVR_class, color = FVR_class)
  ) +
    geom_density(alpha = 0.32, linewidth = 0.8) +
    scale_fill_manual(
      values = c("Class_1_2" = "#F8766D", "Class_3" = "#00BA38", "Class_4_5" = "#619CFF"),
      labels = c("Low", "Intermediate", "High")
    ) +
    scale_color_manual(
      values = c("Class_1_2" = "#F8766D", "Class_3" = "#00BA38", "Class_4_5" = "#619CFF"),
      labels = c("Low", "Intermediate", "High")
    ) +
    labs(x = score_label, y = "Density", fill = "FVR class", color = "FVR class") +
    theme_bw(base_size = 12) +
    theme(panel.grid.minor = element_blank(), legend.position = "bottom")

  panel_c <- ggroc(xgb_result$roc, legacy.axes = TRUE, linewidth = 1) +
    geom_abline(linetype = "dashed", color = "gray55") +
    scale_color_manual(values = c("Low" = "#F8766D", "Intermediate" = "#00BA38", "High" = "#619CFF")) +
    labs(x = "1 - Specificity", y = "Sensitivity", color = "FVR class") +
    theme_bw(base_size = 12) +
    theme(panel.grid.minor = element_blank(), legend.position = "bottom")

  list(a = panel_a, b = panel_b, c = panel_c)
}

unweighted_panels <- make_abc(
  "Unweighted_CV", "CV score", unweighted_xgb
)
weighted_panels <- make_abc(
  "Weighted_CV", "Weighted CV score", weighted_xgb
)

# Panel D uses the accessions with both environments represented at each day. At 15 DAS,
# FVR and CV score are required in both environments. At 28 and 45 DAS,
# chlorophyll content is also required in both environments.
raw <- read.csv(phenotype_file) %>%
  filter(!DESIGNATION %in% checks) %>%
  mutate(
    across(
      all_of(c(complete_case_columns, weighted_columns)),
      ~ suppressWarnings(as.numeric(as.character(.x)))
    )
  )

make_paired_day <- function(day_number) {
  required <- c(
    paste0("CTRL_IDIC_", day_number),
    paste0("TRTD_IDIC_", day_number),
    paste0("CTRL_CV_SCORE_", day_number),
    paste0("TRTD_CV_SCORE_", day_number)
  )
  if (day_number > 1) {
    required <- c(
      required,
      paste0("CTRL_AVG_SPAD_", day_number - 1),
      paste0("TRTD_AVG_SPAD_", day_number - 1)
    )
  }
  raw %>%
    filter(if_all(all_of(required), ~ !is.na(.x))) %>%
    transmute(
      DESIGNATION,
      Day = c("15", "28", "45")[day_number],
      Control = .data[[paste0("CTRL_CV_SCORE_", day_number)]],
      `Fe-deficiency` = .data[[paste0("TRTD_CV_SCORE_", day_number)]]
    )
}

paired <- map_dfr(1:3, make_paired_day)
stopifnot(
  sum(paired$Day == "15") == 400,
  sum(paired$Day == "28") == 389,
  sum(paired$Day == "45") == 381
)

mcnemar_results <- paired %>%
  group_by(Day) %>%
  group_modify(~ {
    control_above <- .x$Control >= 0.50
    fe_above <- .x$`Fe-deficiency` >= 0.50
    discordant_fe <- sum(!control_above & fe_above)
    discordant_control <- sum(control_above & !fe_above)
    # The exact McNemar test uses only accessions that fall on different
    # sides of the cutoff in the two environments.
    p_value <- binom.test(
      discordant_fe,
      discordant_fe + discordant_control,
      p = 0.5,
      alternative = "two.sided"
    )$p.value
    tibble(
      N = nrow(.x),
      Control_above = sum(control_above),
      Control_percent = mean(control_above) * 100,
      Fe_above = sum(fe_above),
      Fe_percent = mean(fe_above) * 100,
      Exact_McNemar_P = p_value
    )
  }) %>%
  ungroup()
write_csv(mcnemar_results, file.path(output_dir, "CV_threshold_McNemar_results.csv"))

plot_d_data <- paired %>%
  pivot_longer(c(Control, `Fe-deficiency`), names_to = "Treatment", values_to = "CV_score") %>%
  mutate(
    Day = factor(paste0(Day, " DAS"), levels = c("15 DAS", "28 DAS", "45 DAS")),
    Treatment = factor(Treatment, levels = c("Control", "Fe-deficiency"))
  )

plot_d_labels <- mcnemar_results %>%
  mutate(
    Day = factor(paste0(Day, " DAS"), levels = c("15 DAS", "28 DAS", "45 DAS")),
    P_label = if_else(
      Exact_McNemar_P < 0.001,
      "Exact McNemar P < 0.001",
      paste0("Exact McNemar P = ", formatC(Exact_McNemar_P, digits = 3, format = "f"))
    ),
    Detail = paste0(
      "Control: ", formatC(Control_percent, digits = 1, format = "f"), "% (n = ", Control_above, ")\n",
      "Fe-deficiency: ", formatC(Fe_percent, digits = 1, format = "f"), "% (n = ", Fe_above, ")"
    )
  )

# Reserve space above the 0–1 CV score range for the counts and exact P values.
panel_d <- ggplot(plot_d_data, aes(Treatment, CV_score, fill = Treatment)) +
  geom_boxplot(width = 0.62, outlier.shape = NA, alpha = 0.78) +
  geom_jitter(width = 0.12, size = 0.55, alpha = 0.18) +
  geom_hline(yintercept = 0.50, linetype = "dashed", color = "gray35") +
  facet_wrap(~ Day, nrow = 1) +
  geom_text(
    data = plot_d_labels,
    aes(x = 1.5, y = 1.24, label = P_label),
    inherit.aes = FALSE,
    size = 3.4
  ) +
  geom_text(
    data = plot_d_labels,
    aes(x = 1.5, y = 1.11, label = Detail),
    inherit.aes = FALSE,
    size = 3.0,
    lineheight = 0.95
  ) +
  scale_fill_manual(values = c("Control" = "#00A087", "Fe-deficiency" = "#E64B35")) +
  scale_y_continuous(breaks = seq(0, 1, 0.25)) +
  coord_cartesian(ylim = c(0, 1.31), clip = "off") +
  labs(x = NULL, y = "CV score") +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "none",
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 20, hjust = 1)
  )

top_row <- plot_grid(
  unweighted_panels$a,
  unweighted_panels$b,
  labels = c("A", "B"),
  label_size = 17,
  ncol = 2
)
bottom_row <- plot_grid(
  unweighted_panels$c,
  panel_d,
  labels = c("C", "D"),
  label_size = 17,
  ncol = 2,
  rel_widths = c(0.85, 1.5)
)
figure_2 <- plot_grid(top_row, bottom_row, ncol = 1, rel_heights = c(1, 1.05))

ggsave(
  file.path(output_dir, "Fig_2_final_377_nested_CV.png"),
  figure_2,
  width = 13.5,
  height = 10,
  dpi = 300
)
ggsave(
  file.path(output_dir, "Fig_2_final_377_nested_CV.tiff"),
  figure_2,
  width = 13.5,
  height = 10,
  dpi = 300,
  compression = "lzw"
)

weighted_figure <- plot_grid(
  weighted_panels$a,
  weighted_panels$b,
  weighted_panels$c,
  labels = c("A", "B", "C"),
  label_size = 17,
  ncol = 3
)
ggsave(
  file.path(output_dir, "Weighted_CV_nested_classification.png"),
  weighted_figure,
  width = 15,
  height = 4.8,
  dpi = 300
)
ggsave(
  file.path(output_dir, "Weighted_CV_nested_classification.tiff"),
  weighted_figure,
  width = 15,
  height = 4.8,
  dpi = 300,
  compression = "lzw"
)

writeLines(
  c(
    "Machine-learning analysis summary",
    "Accessions: 377",
    "Observations: 2,262 (six per accession)",
    "Validation: five outer folds and five inner folds, grouped by accession",
    "Scores analyzed: unweighted CV and weighted CV"
  ),
  file.path(output_dir, "README.txt")
)

print(model_summary)
print(bind_rows(unweighted_xgb$auc, weighted_xgb$auc))
