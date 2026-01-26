set.seed(123)

## ==========================================================
## 00) Libraries
## ==========================================================
suppressPackageStartupMessages({
  library(GA)
  library(tidyverse)
  library(caret)
  library(randomForest)
  library(e1071)        # caret svmRadial backend
  library(xgboost)      # caret xgbTree backend
  library(forcats)
  library(pROC)
  library(cowplot)
})

## ==========================================================
## 01) Load data + join SUBPOP
## ==========================================================
names_3k <- read.csv("~/Downloads/snp3kvars-LOC_OS03G23900-8607081988673284335.csv") %>%
  mutate(JAPONICA.NIPPONBARE.POSITIONS = sub("(([^:]*:){2}[^:]*).*", "\\1", JAPONICA.NIPPONBARE.POSITIONS)) %>%
  rename(DESIGNATION = JAPONICA.NIPPONBARE.POSITIONS) %>%
  select(DESIGNATION, SUBPOPULATION)

idc_scores <- read.csv("~/Documents/3K_Minicore_seed_scan/3K-Minicore list.csv")

# Bed + typing
idc_scores <- idc_scores %>%
  mutate(
    Bed = as.character(rep(1:3, each = 192)),
    CTRL_IDIC_1 = as.integer(CTRL_IDIC_1),
    TRTD_AVG_SPAD_2 = as.integer(TRTD_AVG_SPAD_2),
    ENTRY_NO = as.character(ENTRY_NO)
  ) %>%
  left_join(names_3k, by = "DESIGNATION")

## ==========================================================
## 02) Long -> recode -> Wide
## ==========================================================
trait_long <- idc_scores %>%
  pivot_longer(
    cols = c(
      CTRL_IDIC_1, CTRL_IDIC_2, CTRL_IDIC_3,
      TRTD_IDIC_1, TRTD_IDIC_2, TRTD_IDIC_3,
      CTRL_CV_SCORE_1, CTRL_CV_SCORE_2, CTRL_CV_SCORE_3,
      TRTD_CV_SCORE_1, TRTD_CV_SCORE_2, TRTD_CV_SCORE_3,
      CTRL_AVG_SPAD_1, CTRL_AVG_SPAD_2,
      TRTD_AVG_SPAD_1, TRTD_AVG_SPAD_2
    ),
    names_to = c("treatment", "trait", "measure_num"),
    names_pattern = "^(CTRL|TRTD)_(.*?)(?:_(\\d+))?$",
    values_to = "trait_value"
  )

# Day recode helpers
chl_recode <- trait_long %>%
  filter(trait == "AVG_SPAD") %>%
  mutate(measure_num = as.character(measure_num)) %>%
  rename(Day = measure_num) %>%
  mutate(Day = case_when(Day == "1" ~ "28",
                         Day == "2" ~ "45",
                         TRUE ~ Day))

cv_fvr_recode <- trait_long %>%
  filter(trait %in% c("CV_SCORE", "IDIC")) %>%
  mutate(measure_num = as.character(measure_num)) %>%
  rename(Day = measure_num) %>%
  mutate(Day = case_when(Day == "1" ~ "15",
                         Day == "2" ~ "28",
                         Day == "3" ~ "45",
                         TRUE ~ Day))

trait_recode <- bind_rows(chl_recode, cv_fvr_recode) %>%
  filter(!is.na(trait_value)) %>%
  mutate(
    trait = case_when(
      trait == "AVG_SPAD" ~ "Chlorophyll_Content",
      trait == "CV_SCORE" ~ "Chlorosis_Severity_Score",
      trait == "IDIC"     ~ "FVR",
      TRUE ~ trait
    ),
    # collapse original IDIC 1/3/5/7/9 -> 1..5
    trait_value = case_when(
      trait == "FVR" & trait_value == 1 ~ 1,
      trait == "FVR" & trait_value == 3 ~ 2,
      trait == "FVR" & trait_value == 5 ~ 3,
      trait == "FVR" & trait_value == 7 ~ 4,
      trait == "FVR" & trait_value == 9 ~ 5,
      TRUE ~ trait_value
    )
  )

# Wide tables
trait_wide <- trait_recode %>%
  pivot_wider(names_from = trait, values_from = trait_value) %>%
  select(ENTRY_NO, Bed, SUBPOPULATION, treatment, Day, FVR, Chlorosis_Severity_Score) %>%
  drop_na()

trait_wide2 <- trait_recode %>%
  pivot_wider(names_from = trait, values_from = trait_value) %>%
  select(ENTRY_NO, Bed, SUBPOPULATION, treatment, Day, FVR, Chlorosis_Severity_Score, Chlorophyll_Content) %>%
  drop_na()

## ==========================================================
## 03) GA: optimize transformation of CV score to match FVR classes
## ==========================================================
transform_and_evaluate <- function(w, score_vector, true_classes, thresholds) {
  severity <- score_vector^w
  predicted <- dplyr::case_when(
    severity <= thresholds[1] ~ "Class_1_2",
    severity <= thresholds[2] ~ "Class_3",
    TRUE ~ "Class_4_5"
  )
  mean(predicted != true_classes)
}

score_vector <- trait_wide$Chlorosis_Severity_Score
true_classes <- as.character(
  fct_collapse(
    as.factor(trait_wide$FVR),
    "Class_1_2" = c("1", "2"),
    "Class_3"   = "3",
    "Class_4_5" = c("4", "5")
  )
)
thresholds <- quantile(score_vector, probs = c(0.33, 0.66), na.rm = TRUE)

ga_opt <- ga(
  type = "real-valued",
  fitness = function(w) -transform_and_evaluate(w, score_vector, true_classes, thresholds),
  lower = 0.01,
  upper = 5,
  maxiter = 100
)

best_scalar_weight <- as.numeric(ga_opt@solution[1])
cat("Best transformation weight:", best_scalar_weight, "\n")

trait_wide <- trait_wide %>%
  mutate(Optimized_Severity = Chlorosis_Severity_Score^best_scalar_weight)

## ==========================================================
## 04) Build model dataset (classification)
## ==========================================================
model_data <- trait_wide %>%
  mutate(
    FVR = as.factor(FVR),
    FVR_collapsed = fct_collapse(
      FVR,
      "Class_1_2" = c("1", "2"),
      "Class_3"   = "3",
      "Class_4_5" = c("4", "5")
    )
  ) %>%
  select(
    Optimized_Severity,
    Chlorosis_Severity_Score,
    FVR_collapsed,
    treatment, Day, Bed, SUBPOPULATION, ENTRY_NO
  ) %>%
  drop_na()

# Ensure levels consistent
model_data$FVR_collapsed <- factor(model_data$FVR_collapsed,
                                   levels = c("Class_1_2","Class_3","Class_4_5"))

## ==========================================================
## 05) CV setup + train 3 models
## ==========================================================
cv_control <- trainControl(
  method = "cv",
  number = 10,
  classProbs = TRUE,
  savePredictions = "final"
)

form <- FVR_collapsed ~ Chlorosis_Severity_Score + treatment + Day + SUBPOPULATION + Bed

# Random Forest
cv_model_rf <- train(
  form, data = model_data,
  method = "rf",
  trControl = cv_control,
  ntree = 500,
  importance = TRUE
)

# SVM Radial
cv_model_svm <- train(
  form, data = model_data,
  method = "svmRadial",
  trControl = cv_control,
  preProcess = c("center", "scale"),
  tuneLength = 10
)

# XGBoost
grid <- expand.grid(
  nrounds = c(50, 100),
  max_depth = c(3, 6),
  eta = c(0.1, 0.3),
  gamma = 0,
  colsample_bytree = 0.8,
  min_child_weight = 1,
  subsample = 0.8
)

cv_model_xgb <- train(
  form, data = model_data,
  method = "xgbTree",
  trControl = cv_control,
  tuneGrid = grid,
  verbose = FALSE
)

## ==========================================================
## 06) Model comparison table (RF vs SVM vs XGB)
## ==========================================================
macro_f1 <- function(cm) {
  # cm$byClass includes per-class metrics when multiclass
  bc <- as.data.frame(cm$byClass)
  # caret sometimes adds extra rows/cols; keep rows = classes
  f1 <- suppressWarnings(bc$F1)
  mean(f1, na.rm = TRUE)
}

macro_prec <- function(cm) {
  bc <- as.data.frame(cm$byClass)
  prec <- suppressWarnings(bc$Precision)
  mean(prec, na.rm = TRUE)
}

macro_rec <- function(cm) {
  bc <- as.data.frame(cm$byClass)
  rec <- suppressWarnings(bc$Recall)
  mean(rec, na.rm = TRUE)
}

macro_balacc <- function(cm) {
  bc <- as.data.frame(cm$byClass)
  ba <- suppressWarnings(bc$`Balanced Accuracy`)
  mean(ba, na.rm = TRUE)
}

get_multiclass_metrics <- function(fit, model_name) {
  # caret stores out-of-fold predictions here (since savePredictions="final")
  pred <- fit$pred
  
  # keep only bestTune rows (important for xgb/svm with tuning)
  if (!is.null(fit$bestTune) && nrow(fit$bestTune) > 0) {
    bt <- fit$bestTune
    for (nm in names(bt)) {
      pred <- pred[pred[[nm]] == bt[[nm]], , drop = FALSE]
    }
  }
  
  # restore original row order (optional)
  pred <- pred[order(pred$rowIndex), ]
  
  cm <- confusionMatrix(pred$pred, pred$obs)
  
  tibble(
    Model = model_name,
    Accuracy = unname(cm$overall["Accuracy"]),
    Kappa    = unname(cm$overall["Kappa"]),
    Macro_Balanced_Accuracy = macro_balacc(cm),
    Macro_Precision = macro_prec(cm),
    Macro_Recall    = macro_rec(cm),
    Macro_F1        = macro_f1(cm)
  )
}

model_comparison <- bind_rows(
  get_multiclass_metrics(cv_model_rf,  "Random Forest"),
  get_multiclass_metrics(cv_model_svm, "SVM (Radial)"),
  get_multiclass_metrics(cv_model_xgb, "XGBoost (xgbTree)")
) %>%
  arrange(desc(Macro_F1))

print(model_comparison)
write_csv(model_comparison, "~/Downloads/ML_model_comparison_table.csv")

## ==========================================================
## 07) Choose best model (by Macro_F1) and continue downstream
##     (here: keep your XGB pipeline as you had it)
## ==========================================================
best_model_name <- model_comparison$Model[1]
cat("Best model by Macro_F1:", best_model_name, "\n")

# Confusion matrix for XGB (best-tune CV preds)
pred_xgb <- cv_model_xgb$pred
bt <- cv_model_xgb$bestTune
for (nm in names(bt)) pred_xgb <- pred_xgb[pred_xgb[[nm]] == bt[[nm]], , drop = FALSE]
conf_matrix_xgb <- confusionMatrix(pred_xgb$pred, pred_xgb$obs)
print(conf_matrix_xgb)

# Save dataset with XGB CV predicted class (ordered to match rows)
model_data$FVR_predicted <- pred_xgb$pred[order(pred_xgb$rowIndex)]
write.table(model_data,
            file = "~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/ML_full_data_pred.txt",
            sep = "\t", quote = FALSE, row.names = FALSE)

## ==========================================================
## 08) Visuals (your originals, minimally cleaned)
## ==========================================================

# Variable importance (XGB)
importance <- varImp(cv_model_xgb)
plot(importance, top = 10, main = "Variable Importance (XGB)")

# Density + thresholds
chlorosis_thresholds <- quantile(model_data$Chlorosis_Severity_Score, probs = c(0.33, 0.66), na.rm = TRUE)

a <- ggplot(model_data, aes(Chlorosis_Severity_Score, fill = FVR_collapsed)) +
  geom_density(alpha = 0.5) +
  geom_vline(xintercept = chlorosis_thresholds, linetype = "dashed") +
  labs(x = "CV Score", y = "Density") +
  theme_bw()

# ROC (one-vs-rest using Optimized_Severity)
roc_1_2 <- roc(response = as.numeric(model_data$FVR_collapsed == "Class_1_2"),
               predictor = model_data$Optimized_Severity, levels = c(0, 1))
roc_3   <- roc(response = as.numeric(model_data$FVR_collapsed == "Class_3"),
               predictor = model_data$Optimized_Severity, levels = c(0, 1))
roc_4_5 <- roc(response = as.numeric(model_data$FVR_collapsed == "Class_4_5"),
               predictor = model_data$Optimized_Severity, levels = c(0, 1))

auc_results <- tibble(
  Class = c("Class_1_2", "Class_3", "Class_4_5"),
  AUC = c(auc(roc_1_2), auc(roc_3), auc(roc_4_5)),
  CI_lower = c(ci(roc_1_2)[1], ci(roc_3)[1], ci(roc_4_5)[1]),
  CI_upper = c(ci(roc_1_2)[3], ci(roc_3)[3], ci(roc_4_5)[3])
)
print(auc_results)

b <- ggroc(list(Low = roc_1_2, Medium = roc_3, High = roc_4_5)) +
  labs(color = "Severity Class") +
  geom_line(linewidth = 1) +
  theme_minimal() +
  geom_abline(linetype = "dashed", color = "gray")

# Spearman correlation: CV score vs FVR (original 1..5)
trait_wide_for_cor <- trait_wide %>%
  mutate(
    FVR_num = as.numeric(as.character(FVR)),
    FVR_fac = factor(FVR_num, levels = c(1,2,3,4,5), ordered = TRUE)
  ) %>%
  drop_na(FVR_num, Chlorosis_Severity_Score)

cor_spear <- cor.test(
  trait_wide_for_cor$Chlorosis_Severity_Score,
  trait_wide_for_cor$FVR_num,
  method = "spearman"
)

cat("Spearman Correlation Results:\n")
cat("Rho:", round(cor_spear$estimate, 3), "\n")
cat("p-value:", format.pval(cor_spear$p.value, digits = 3), "\n")

c <- ggplot(trait_wide_for_cor, aes(x = FVR_fac, y = Chlorosis_Severity_Score, fill = FVR_fac)) +
  geom_boxplot() +
  labs(
    subtitle = paste0("Spearman ρ = ", round(cor_spear$estimate, 3),
                      ", p = ", format.pval(cor_spear$p.value, digits = 2)),
    x = "FVR",
    y = "CV Score"
  ) +
  theme_minimal() +
  theme(legend.position = "none")

fig2_grid <- cowplot::plot_grid(c, a, b, labels = c("A","B","C"),
                                label_size = 18, ncol = 3, align = "hv")

ggsave("~/Downloads/IRRI_fig2.tiff", fig2_grid, width = 15, height = 3, dpi = 300)

## ==========================================================
## 09) Regression: predict chlorophyll from CV score (XGB)
## ==========================================================
cv_model_xgb_chl <- train(
  Chlorophyll_Content ~ Chlorosis_Severity_Score + treatment + Day + SUBPOPULATION + Bed,
  data = trait_wide2,
  method = "xgbTree",
  trControl = cv_control,
  tuneGrid = grid,
  verbose = FALSE
)

# best RMSE + Rsquared
best_row <- cv_model_xgb_chl$results %>%
  semi_join(cv_model_xgb_chl$bestTune, by = names(cv_model_xgb_chl$bestTune))

rsq  <- round(best_row$Rsquared[1], 3)
rmse <- round(best_row$RMSE[1], 3)

# get CV preds in the same row order
pred_chl <- cv_model_xgb_chl$pred
bt2 <- cv_model_xgb_chl$bestTune
for (nm in names(bt2)) pred_chl <- pred_chl[pred_chl[[nm]] == bt2[[nm]], , drop = FALSE]
trait_wide2$Chlorophyll_Content_predicted <- pred_chl$pred[order(pred_chl$rowIndex)]

cor_pear <- cor.test(trait_wide2$Chlorosis_Severity_Score,
                     trait_wide2$Chlorophyll_Content,
                     method = "pearson")

a2 <- ggplot(trait_wide2, aes(x = Chlorophyll_Content, y = Chlorosis_Severity_Score)) +
  geom_jitter(color = "skyblue3", alpha = 0.6) +
  geom_smooth(color = "red", se = TRUE) +
  labs(
    subtitle = paste0("Pearson r = ", round(cor_pear$estimate, 3),
                      ", p = ", format.pval(cor_pear$p.value, digits = 2)),
    x = "CC",
    y = "CV Score"
  ) +
  theme_minimal()

b2 <- ggplot(trait_wide2, aes(x = Chlorophyll_Content, y = Chlorophyll_Content_predicted)) +
  geom_point(color = "skyblue3", alpha = 0.6) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "red") +
  labs(
    x = "Actual CC",
    y = "Predicted CC"
  ) +
  annotate(
    "text",
    x = min(trait_wide2$Chlorophyll_Content, na.rm = TRUE),
    y = max(trait_wide2$Chlorophyll_Content_predicted, na.rm = TRUE),
    label = paste0("R² = ", rsq, "\nRMSE = ", rmse),
    hjust = 0, vjust = 1, size = 4.5
  ) +
  theme_minimal()


fig3_grid <- cowplot::plot_grid(a2, b2, labels = c("A","B"), label_size = 18,
                                ncol = 2, align = "hv")

ggsave("~/Downloads/IRRI_fig3.tiff", fig3_grid, width = 10, height = 5, dpi = 300)

## ----------------------------------------------------------
## Facet by Day × Treatment: CC vs CV (from a2)
## ----------------------------------------------------------

# Ensure Day and treatment are factors (for clean faceting)
trait_wide2 <- trait_wide2 %>%
  mutate(
    Day = factor(Day, levels = sort(unique(Day))),
    treatment = factor(treatment)
  )

# Correlation per Day × treatment for facet labels
cor_by_day_trt <- trait_wide2 %>%
  group_by(Day, treatment) %>%
  summarise(
    r = cor(Chlorophyll_Content, Chlorosis_Severity_Score,
            method = "pearson", use = "complete.obs"),
    p = cor.test(Chlorophyll_Content, Chlorosis_Severity_Score,
                 method = "pearson")$p.value,
    .groups = "drop"
  ) %>%
  mutate(label = paste0("r = ", round(r, 3),
                        "\np = ", format.pval(p, digits = 2)))

a2_by_day_trt <- ggplot(trait_wide2,
                        aes(x = Chlorophyll_Content,
                            y = Chlorosis_Severity_Score)) +
  geom_jitter(color = "skyblue3", alpha = 0.6) +
  geom_smooth(color = "red", se = TRUE) +
  facet_wrap(~ Day + treatment) +
  geom_text(
    data = cor_by_day_trt,
    aes(x = -Inf, y = Inf, label = label),
    hjust = -0.05, vjust = 1.1,
    inherit.aes = FALSE,
    size = 3.3
  ) +
  labs(x = "CC", y = "CV Score") +
  theme_minimal()

ggsave(
  filename = "~/Downloads/S1_Fig.tiff",
  plot = a2_by_day_trt,
  width = 6,
  height = 5,
  units = "in",
  dpi = 300
)
