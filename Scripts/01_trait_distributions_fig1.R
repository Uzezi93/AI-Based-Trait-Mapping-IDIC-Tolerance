## ==========================================================
## 01_trait_distributions_fig1.R
## Purpose: reshape traits + plot distributions (IRRI Fig 1)
## ==========================================================

## ---- Libraries ----
library(tidyverse)
library(patchwork)

## ---- 1) Load 3K subpopulation metadata ----
names_3k <- read.csv("~/Downloads/OsAVP1.csv") %>%
  mutate(JAPONICA.NIPPONBARE.POSITIONS =
           sub("(([^:]*:){2}[^:]*).*", "\\1", JAPONICA.NIPPONBARE.POSITIONS)) %>%
  dplyr::rename(DESIGNATION = JAPONICA.NIPPONBARE.POSITIONS) %>%
  dplyr::select(DESIGNATION, SUBPOPULATION)

## ---- 2) Load IDC scores + add Bed + clean ----
idc_scores <- read.csv("~/Documents/3K_Minicore_seed_scan/3K-Minicore list.csv") %>%
  mutate(
    Bed             = rep(1:3, each = 192),
    Bed             = as.character(Bed),
    CTRL_IDIC_1      = as.integer(CTRL_IDIC_1),
    TRTD_AVG_SPAD_2  = as.integer(TRTD_AVG_SPAD_2),
    ENTRY_NO         = as.character(ENTRY_NO)
  ) %>%
  left_join(names_3k, by = "DESIGNATION")

## ---- 3) Long format: CTRL/TRTD × trait × day-index ----
trait_data <- idc_scores %>%
  pivot_longer(
    cols = c(
      CTRL_IDIC_1, CTRL_IDIC_2, CTRL_IDIC_3,
      TRTD_IDIC_1, TRTD_IDIC_2, TRTD_IDIC_3,
      CTRL_CV_SCORE_1, CTRL_CV_SCORE_2, CTRL_CV_SCORE_3,
      TRTD_CV_SCORE_1, TRTD_CV_SCORE_2, TRTD_CV_SCORE_3,
      CTRL_AVG_SPAD_1, CTRL_AVG_SPAD_2,
      TRTD_AVG_SPAD_1, TRTD_AVG_SPAD_2
    ),
    names_to       = c("treatment", "trait", "measure_num"),
    names_pattern  = "^(CTRL|TRTD)_(.*?)(?:_(\\d+))?$",
    values_to      = "trait_value"
  )

## ---- 4) Recode Day: SPAD (28,45) ----
chl_recode <- trait_data %>%
  filter(trait == "AVG_SPAD") %>%
  dplyr::rename(Day = measure_num) %>%
  mutate(
    Day = case_when(
      Day == "1" ~ "28",
      Day == "2" ~ "45",
      TRUE       ~ as.character(Day)
    )
  )

## ---- 5) Recode Day: CV + FVR (15,28,45) ----
trait_data2 <- trait_data %>%
  filter(trait %in% c("CV_SCORE", "IDIC")) %>%
  dplyr::rename(Day = measure_num) %>%
  mutate(
    Day = case_when(
      Day == "1" ~ "15",
      Day == "2" ~ "28",
      Day == "3" ~ "45",
      TRUE       ~ as.character(Day)
    )
  )

## ---- 6) Combine + recode trait names + recode FVR ----
trait_data_recode <- bind_rows(chl_recode, trait_data2) %>%
  filter(!is.na(trait_value)) %>%
  mutate(
    trait = case_when(
      trait == "AVG_SPAD" ~ "Chlorophyll Content",
      trait == "CV_SCORE" ~ "Chlorosis Severity Score",
      trait == "IDIC"     ~ "FVR",
      TRUE ~ trait
    ),
    trait_value = case_when(
      trait == "FVR" & trait_value == 1 ~ 1,
      trait == "FVR" & trait_value == 3 ~ 2,
      trait == "FVR" & trait_value == 5 ~ 3,
      trait == "FVR" & trait_value == 7 ~ 4,
      trait == "FVR" & trait_value == 9 ~ 5,
      TRUE ~ trait_value
    )
  )

## ---- 7) Make FVR ordinal ----
trait_data_recode$trait_value[trait_data_recode$trait == "FVR"] <-
  factor(
    trait_data_recode$trait_value[trait_data_recode$trait == "FVR"],
    levels  = c("1", "2", "3", "4", "5"),
    ordered = TRUE
  )

## ---- 8) Wide format per observation ----
trait_data_wide <- trait_data_recode %>%
  pivot_wider(names_from = trait, values_from = trait_value) %>%
  mutate(
    treatment = factor(treatment, levels = c("TRTD", "CTRL")),
    treatment = recode(treatment, "CTRL" = "Control", "TRTD" = "Fe-deficiency"),
    Day       = factor(Day, levels = c("15", "28", "45"))
  )

## ---- 9) Long for plotting ----
dat_long <- trait_data_wide %>%
  pivot_longer(
    c(`Chlorosis Severity Score`, `Chlorophyll Content`, FVR),
    names_to = "Trait", values_to = "Value"
  )

## ---- 10) Plots ----

p_cv <- dat_long %>%
  filter(Trait == "Chlorosis Severity Score") %>%
  ggplot(aes(x = Value, fill = treatment)) +
  geom_histogram(alpha = 0.6, position = "identity", binwidth = 0.02, na.rm = TRUE) +
  facet_grid(. ~ Day, scales = "free_x") +
  scale_fill_manual(values = c("Control"="#4DAF4A","Fe-deficiency"="#E41A1C"),
                    name = "Treatment") +
  labs(x = "CV score", y = "Count") +
  theme_minimal(base_size = 12)

p_spad <- dat_long %>%
  filter(Trait == "Chlorophyll Content") %>%
  ggplot(aes(x = Value, fill = treatment)) +
  geom_histogram(alpha = 0.6, position = "identity", binwidth = 1, na.rm = TRUE) +
  facet_grid(. ~ Day, scales = "free_x") +
  scale_fill_manual(values = c("Control"="#4DAF4A","Fe-deficiency"="#E41A1C"),
                    name = "Treatment") +
  labs(x = "CC", y = "Count") +
  theme_minimal(base_size = 12)

p_fvr <- dat_long %>%
  filter(Trait == "FVR", !is.na(Value)) %>%
  mutate(Value = factor(Value, levels = c(1,2,3,4,5))) %>%
  ggplot(aes(x = Value, fill = treatment)) +
  geom_bar(position = "dodge", alpha = 0.6) +
  facet_grid(. ~ Day) +
  scale_x_discrete(na.translate = FALSE) +
  scale_fill_manual(values = c("Control"="#4DAF4A","Fe-deficiency"="#E41A1C"),
                    name = "Treatment") +
  labs(x = "FVR", y = "Count") +
  theme_minimal(base_size = 12)

combined_plot <- p_cv / p_spad / p_fvr

ggsave(
  filename = "~/Downloads/IRRI_fig1.tiff",
  plot     = combined_plot,
  width    = 10,
  height   = 8,
  dpi      = 300
)

message("Saved: ~/Downloads/IRRI_fig1.tiff")
