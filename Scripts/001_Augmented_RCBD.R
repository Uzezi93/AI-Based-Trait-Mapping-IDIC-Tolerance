## ==========================================================
## IRRI_full_pipeline_augRCBD_adjusted_means.R
## Purpose:
##  1) Load + clean metadata + phenotypes
##  2) Build long + wide phenotype tables (with 5-level FVR)
##  3) Run augmentedRCBD for each Day × Treatment × Trait
##  4) Save all outputs + final adjusted-mean phenotype files
## ==========================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(readr)
  library(augmentedRCBD)
})

## -------------------------
## 0) Output directories
## -------------------------
out_dir_dl <- file.path(path.expand("~/Downloads"), "IRRI_augmentedRCBD_results")
dir.create(out_dir_dl, recursive = TRUE, showWarnings = FALSE)

## (Optional) also write into your working project folder
out_dir_proj <- file.path(path.expand("~/Documents/3K_Minicore_seed_scan"), "augmentedRCBD_results")
dir.create(out_dir_proj, recursive = TRUE, showWarnings = FALSE)

## Helper: write to BOTH locations
write_both_csv <- function(df, filename) {
  readr::write_csv(df, file.path(out_dir_dl, filename))
  readr::write_csv(df, file.path(out_dir_proj, filename))
}

save_both_rds <- function(obj, filename) {
  saveRDS(obj, file.path(out_dir_dl, filename))
  saveRDS(obj, file.path(out_dir_proj, filename))
}

## -------------------------
## 1) Load 3K subpopulation metadata
## -------------------------
names_3k <- read.csv("~/Downloads/OsAVP1.csv") %>%
  mutate(
    JAPONICA.NIPPONBARE.POSITIONS = sub("(([^:]*:){2}[^:]*).*", "\\1", JAPONICA.NIPPONBARE.POSITIONS)
  ) %>%
  dplyr::rename(DESIGNATION = JAPONICA.NIPPONBARE.POSITIONS) %>%
  dplyr::select(DESIGNATION, SUBPOPULATION)

## -------------------------
## 2) Load IDC scores + add Bed + join SUBPOPULATION
## -------------------------
idc_scores <- read.csv("~/Documents/3K_Minicore_seed_scan/3K-Minicore list.csv") %>%
  mutate(
    Bed      = rep(1:3, each = 192),
    Bed      = as.character(Bed),
    ENTRY_NO = as.character(ENTRY_NO)
  ) %>%
  left_join(names_3k, by = "DESIGNATION")

## -------------------------
## 3) FIX: Coerce all phenotype columns used in pivot_longer to numeric
##    Why:
##      pivot_longer() requires a single common type.
##      Your error happened because one or more TRTD/CTRL columns were read as character.
## -------------------------
trait_cols <- c(
  "CTRL_IDIC_1","CTRL_IDIC_2","CTRL_IDIC_3",
  "TRTD_IDIC_1","TRTD_IDIC_2","TRTD_IDIC_3",
  "CTRL_CV_SCORE_1","CTRL_CV_SCORE_2","CTRL_CV_SCORE_3",
  "TRTD_CV_SCORE_1","TRTD_CV_SCORE_2","TRTD_CV_SCORE_3",
  "CTRL_AVG_SPAD_1","CTRL_AVG_SPAD_2",
  "TRTD_AVG_SPAD_1","TRTD_AVG_SPAD_2"
)

## parse_number() safely converts "23.4", " 23 ", "" -> numeric / NA
## (If a column doesn’t exist, we ignore it.)
trait_cols_present <- trait_cols[trait_cols %in% names(idc_scores)]

idc_scores <- idc_scores %>%
  mutate(across(all_of(trait_cols_present), ~ readr::parse_number(as.character(.x))))

## -------------------------
## 4) Long format: CTRL/TRTD × trait × measure_num
## -------------------------
trait_data <- idc_scores %>%
  pivot_longer(
    cols          = all_of(trait_cols_present),
    names_to      = c("treat_code", "trait_code", "measure_num"),
    names_pattern = "^(CTRL|TRTD)_(.*?)(?:_(\\d+))?$",
    values_to     = "trait_value"
  )

## -------------------------
## 5) Recode Day
##    - SPAD has only 2 timepoints: measure 1->28, 2->45
##    - CV + IDIC: measure 1->15, 2->28, 3->45
## -------------------------
chl_recode <- trait_data %>%
  filter(trait_code == "AVG_SPAD") %>%
  rename(Day = measure_num) %>%
  mutate(
    Day = case_when(
      Day == "1" ~ "28",
      Day == "2" ~ "45",
      TRUE       ~ as.character(Day)
    )
  )

cv_fvr_recode <- trait_data %>%
  filter(trait_code %in% c("CV_SCORE", "IDIC")) %>%
  rename(Day = measure_num) %>%
  mutate(
    Day = case_when(
      Day == "1" ~ "15",
      Day == "2" ~ "28",
      Day == "3" ~ "45",
      TRUE       ~ as.character(Day)
    )
  )

## -------------------------
## 6) Combine + recode trait names + FVR to 5-level scale
##    IMPORTANT: We keep FVR numeric 1–5 for augmentedRCBD.
## -------------------------
trait_data_recode <- bind_rows(chl_recode, cv_fvr_recode) %>%
  filter(!is.na(trait_value)) %>%
  mutate(
    treatment = recode(treat_code, "CTRL" = "Control", "TRTD" = "Fe-deficiency"),
    trait     = case_when(
      trait_code == "AVG_SPAD"  ~ "Chlorophyll Content",
      trait_code == "CV_SCORE"  ~ "Chlorosis Severity Score",
      trait_code == "IDIC"      ~ "FVR",
      TRUE ~ trait_code
    ),
    ## 5-level FVR mapping: 1/3/5/7/9 -> 1/2/3/4/5
    trait_value_num = case_when(
      trait == "FVR" & trait_value == 1 ~ 1,
      trait == "FVR" & trait_value == 3 ~ 2,
      trait == "FVR" & trait_value == 5 ~ 3,
      trait == "FVR" & trait_value == 7 ~ 4,
      trait == "FVR" & trait_value == 9 ~ 5,
      TRUE ~ trait_value
    ),
    Day = factor(Day, levels = c("15","28","45"))
  ) %>%
  select(ENTRY_NO, DESIGNATION, PLOT.NO., Bed, SUBPOPULATION,
         CTRL_IMG1, TRTD_IMG1, treatment, Day, trait, trait_value_num)

## -------------------------
## 7) Build metadata-preserving long + wide tables (RAW values)
##    This matches your “dat_keep -> dat_wide” pattern.
## -------------------------
dat_keep <- trait_data_recode %>%
  transmute(
    Entry_no      = ENTRY_NO,
    designation   = DESIGNATION,
    ctrl_image1   = CTRL_IMG1,        # keep your requested column name
    trtd_image1   = TRTD_IMG1,        # optional but useful
    plot_no       = `PLOT.NO.`,
    bed           = Bed,
    subpopulation = SUBPOPULATION,
    treatment     = treatment,
    day           = as.character(Day),
    trait         = trait,
    value         = trait_value_num
  )

dat_wide_raw <- dat_keep %>%
  pivot_wider(names_from = trait, values_from = value) %>%
  rename(
    CV_Score = `Chlorosis Severity Score`,
    CC       = `Chlorophyll Content`,
    FVR      = FVR,
    image_id = ctrl_image1,
    DAS      = day
  )

write.table(dat_wide_raw,
            file = "~/Downloads/IRRI_meta_phenotypes_RAW.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE)

## -------------------------
## 8) Run augmentedRCBD for each Day × treatment × trait
##    Design:
##      blk = Bed (block)
##      trt = ENTRY_NO (genotype / entry)
##      y   = trait_value_num
## -------------------------
run_one_augRCBD <- function(df_sub, trait_name, day_label, trt_label) {
  ## df_sub must contain: Bed, ENTRY_NO, trait_value_num
  df_sub <- df_sub %>%
    filter(!is.na(trait_value_num)) %>%
    mutate(
      blk = as.factor(Bed),
      trt = as.factor(ENTRY_NO)
    )
  
  ## Need variation and at least 2 treatments to estimate means
  if (nrow(df_sub) < 5 || nlevels(df_sub$trt) < 2) return(NULL)
  
  out <- augmentedRCBD(
    block = df_sub$blk,
    treatment = df_sub$trt,
    y = df_sub$trait_value_num,
    method.comp = "lsd",
    alpha = 0.05,
    group = TRUE,
    console = FALSE
  )
  
  means <- out[["Means"]] %>%
    as_tibble() %>%
    rename(ENTRY_NO = Treatment) %>%
    mutate(
      Trait     = trait_name,
      Day       = day_label,
      treatment = trt_label
    ) %>%
    select(treatment, Day, Trait, ENTRY_NO, Means, `Adjusted Means`, everything())
  
  ## Save full object + means tables (both folders)
  safe_stub <- paste0("Day", day_label, "_", gsub("[^A-Za-z0-9]+","", trt_label), "_", gsub("[^A-Za-z0-9]+","", trait_name))
  save_both_rds(out,  paste0(safe_stub, "_augmentedRCBD.rds"))
  write_both_csv(means, paste0(safe_stub, "_Means.csv"))
  
  return(means)
}

traits_to_run <- c("FVR", "Chlorosis Severity Score", "Chlorophyll Content")
days_to_run   <- c("15","28","45")
trts_to_run   <- c("Control","Fe-deficiency")

all_means <- list()

for (trt_label in trts_to_run) {
  for (day_label in days_to_run) {
    for (trait_name in traits_to_run) {
      
      df_sub <- trait_data_recode %>%
        filter(treatment == trt_label,
               as.character(Day) == day_label,
               trait == trait_name)
      
      ## Skip impossible combinations (e.g., CC at Day 15 if not present)
      if (nrow(df_sub) == 0) next
      
      res <- tryCatch(
        run_one_augRCBD(df_sub, trait_name, day_label, trt_label),
        error = function(e) {
          message("Skipping (error): ", trt_label, " Day ", day_label, " ", trait_name, " -> ", e$message)
          NULL
        }
      )
      if (!is.null(res)) all_means[[length(all_means) + 1]] <- res
    }
  }
}

means_all <- bind_rows(all_means)

## Save one combined table of all adjusted means
write_both_csv(means_all, "ALL_Days_Treatments_Traits_Means_Adjusted.csv")

## -------------------------
## 9) Build FINAL phenotype tables with adjusted means
##    We join adjusted means back onto metadata and pivot wide.
## -------------------------

## Keep only what we need from the augmentedRCBD output
adj_long <- means_all %>%
  transmute(
    ENTRY_NO   = as.character(ENTRY_NO),
    treatment  = treatment,
    Day        = as.character(Day),
    trait      = Trait,
    raw_mean   = Means,
    adj_mean   = `Adjusted Means`
  )

## Join adjusted means onto metadata-long table
dat_keep_adj <- dat_keep %>%
  rename(ENTRY_NO = Entry_no) %>%
  mutate(
    ENTRY_NO  = as.character(ENTRY_NO),
    Day       = as.character(day),
    trait     = as.character(trait),
    treatment = as.character(treatment)
  ) %>%
  left_join(adj_long,
            by = c("ENTRY_NO" = "ENTRY_NO",
                   "treatment" = "treatment",
                   "Day" = "Day",
                   "trait" = "trait"))

## Make wide table with adjusted means
dat_wide_adj <- dat_keep_adj %>%
  transmute(
    Entry_no      = ENTRY_NO,
    designation   = designation,
    ctrl_image1   = ctrl_image1,
    plot_no       = plot_no,
    bed           = bed,
    subpopulation = subpopulation,
    treatment     = treatment,
    day           = Day,
    trait         = trait,
    value_adj     = adj_mean
  ) %>%
  pivot_wider(names_from = trait, values_from = value_adj) %>%
  rename(
    CV_Score_adj = `Chlorosis Severity Score`,
    CC_adj       = `Chlorophyll Content`,
    FVR_adj      = FVR,
    image_id     = ctrl_image1,
    DAS          = day
  )

write.table(dat_wide_adj,
            file = "~/Downloads/IRRI_meta_phenotypes_ADJUSTED.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE)

## -------------------------
## 10) Split into two dataframes: Control vs Fe-deficiency (ADJUSTED)
## -------------------------
dat_wide_adj_control <- dat_wide_adj %>% filter(treatment == "Control")
dat_wide_adj_trt     <- dat_wide_adj %>% filter(treatment == "Fe-deficiency")

write.table(dat_wide_adj_control,
            file = "~/Downloads/IRRI_meta_phenotypes_ADJUSTED_Control.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE)

write.table(dat_wide_adj_trt,
            file = "~/Downloads/IRRI_meta_phenotypes_ADJUSTED_Treatment.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE)

message("DONE: All outputs saved to:\n  ", out_dir_dl, "\n(and also)\n  ", out_dir_proj)


# Save all adjusted means per treatment and timepoint. 
library(tidyverse)
library(stringr)
library(readr)

all_data <- read_tsv("~/Downloads/IRRI_meta_phenotypes_ADJUSTED.tsv", show_col_types = FALSE)

all2 <- all_data %>%
  mutate(
    designation = str_squish(designation),
    treatment   = str_squish(treatment),
    DAS         = as.integer(DAS)
  ) %>%
  filter(
    !is.na(designation), designation != "",
    !is.na(treatment),   treatment != "",
    !is.na(DAS),
    !is.na(FVR_adj),
    !is.na(CV_Score_adj),
    # CC required only for DAS != 15
    (DAS == 15 | !is.na(CC_adj))
  )

names_3k <- read.csv("~/Downloads/OsAVP1.csv")


library(tidyverse)
library(stringr)
library(readr)

all_data <- read_tsv("~/Downloads/IRRI_meta_phenotypes_ADJUSTED.tsv", show_col_types = FALSE)

# ---- phenotype table (keep your Day15 CC rule) -------------------------------
all2 <- all_data %>%
  mutate(
    Entry_no     = as.character(Entry_no),
    designation  = str_squish(designation),
    treatment    = str_squish(treatment),
    DAS          = as.integer(DAS)
  ) %>%
  filter(
    !is.na(Entry_no), Entry_no != "",
    !is.na(designation), designation != "",
    !is.na(treatment),   treatment != "",
    !is.na(DAS),
    !is.na(FVR_adj),
    !is.na(CV_Score_adj),
    (DAS == 15 | !is.na(CC_adj))  # CC required only for DAS != 15
  )

# ---- genotype ID table (OsAVP1) ---------------------------------------------
names_3k <- read.csv("~/Downloads/OsAVP1.csv", stringsAsFactors = FALSE)

names_3k_key <- names_3k %>%
  filter(!is.na(JAPONICA.NIPPONBARE.POSITIONS)) %>%
  filter(!str_detect(JAPONICA.NIPPONBARE.POSITIONS, "^JAPONICA\\s+NIPPONBARE\\s+ALLELES$")) %>%
  transmute(
    designation = str_squish(str_remove(JAPONICA.NIPPONBARE.POSITIONS, "::\\[IRIS.*\\]$")),
    sample_name = str_squish(str_extract(JAPONICA.NIPPONBARE.POSITIONS, "(?<=\\[)IRIS\\s*[^\\]]+(?=\\])")), # <-- "sample name"
    ASSAY.ID    = sample_name,
    ACCESSION   = na_if(str_squish(ACCESSION), ""),
    SUBPOP_3K   = na_if(str_squish(SUBPOPULATION), "")
  ) %>%
  distinct(designation, .keep_all = TRUE)

# ---- Join ASSAY.ID/sample_name into phenotype table --------------------------
all2_with_assay <- all2 %>%
  left_join(names_3k_key %>% select(designation, sample_name, ASSAY.ID, ACCESSION, SUBPOP_3K),
            by = "designation")

# ---- Build the 6 datasets programmatically (no manual cont_15 etc.) ----------
split_list <- all2_with_assay %>%
  group_split(DAS, treatment, .keep = TRUE)

split_keys <- all2_with_assay %>%
  distinct(DAS, treatment) %>%
  arrange(DAS, treatment)

names(split_list) <- paste0("Day", split_keys$DAS, "_", split_keys$treatment)

# ---- Intersection: Entry_no present in ALL datasets --------------------------
entry_sets <- lapply(split_list, function(df) unique(df$Entry_no))
entries_keep <- Reduce(intersect, entry_sets)

length(entries_keep)

# ---- Filter each dataset to only the matched Entry_no ------------------------
split_matched <- lapply(split_list, function(df) df %>% filter(Entry_no %in% entries_keep))

# ---- Verify equal unique Entry_no per dataset --------------------------------
check_n <- tibble(
  dataset = names(split_matched),
  n_rows = sapply(split_matched, nrow),
  n_entries = sapply(split_matched, function(df) n_distinct(df$Entry_no))
) %>% arrange(dataset)

print(check_n)

# ---- Combine all matched datasets back together ------------------------------
all_matched <- bind_rows(split_matched)

# ---- Create the "sample key" you asked for -----------------------------------
# one row per Entry_no
sample_key <- all_matched %>%
  distinct(Entry_no, designation, sample_name, ASSAY.ID, SUBPOP_3K) %>%
  arrange(SUBPOP_3K, designation)

# optional QC: any Entry_no mapping to multiple designations?
bad_map <- sample_key %>%
  count(Entry_no, name = "n") %>%
  filter(n > 1)

print(bad_map)

# ---- Save outputs ------------------------------------------------------------
write_csv(sample_key, "SAMPLE_KEY_EntryNo_Designation_AssayID.csv")
write_csv(all_matched, "ALL_DATA_matched_by_EntryNo.csv")
