## ==========================================================
## 02_haplotype_panels_and_subpop_plots.R
## Purpose: build standardized haplotype tables + plot subpops
## ==========================================================

## ---- Libraries ----
library(tidyverse)
library(colorspace)
library(ggrepel)
library(stringr)

## ==========================================================
## 1) Inputs: haplotype CSVs + SUBPOP mapping
## ==========================================================

rck_gene <- read.csv("~/Downloads/RCK.csv")

# Map: ASSAY.ID -> Designation (replace space with dash) -> SUBPOP
rck_gene_clean <- rck_gene %>%
  mutate(Designation = str_replace(ASSAY.ID, " ", "-")) %>%
  select(Designation, SUBPOPULATION)

## ---- Load haplotype tables (SUBSET + FULL) ----
# RCK CV Day 28 Control
rck_hap_sub <- read.csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_28_Data_Corrected 2/Control/Day_28_Control_CV_Adjusted/Haplopheno/Low/LOC_Os02g40450/CV_Scores_Adjusted/variety_subset.csv")
rck_hap     <- read.csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_28_Data_Corrected 2/Control/Day_28_Control_CV_Adjusted/Haplopheno/Low/LOC_Os02g40450/CV_Scores_Adjusted/Variety.csv")

# RCK CV Day 28 Treatment
rck_hap_sub2 <- read.csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_28_Data_Corrected 2/Treatment/Day_28_Treatment_CV_Adjusted/Haplopheno/Low/LOC_Os02g40450/CV_Scores_Adjusted/variety_subset.csv")
rck_hap2     <- read.csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_28_Data_Corrected 2/Treatment/Day_28_Treatment_CV_Adjusted/Haplopheno/Low/LOC_Os02g40450/CV_Scores_Adjusted/Variety.csv")

# OsAVP1 CV Day 15 Control
avp1_hap_sub <- read.csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_15_Data/Day_15_Data/Control/Day_15_Control_CV_Adjusted/Haplopheno/Low/LOC_Os02g55890/CV_Scores_Adjusted/variety_subset.csv")
avp1_hap     <- read.csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_15_Data/Day_15_Data/Control/Day_15_Control_CV_Adjusted/Haplopheno/Low/LOC_Os02g55890/CV_Scores_Adjusted/Variety.csv")

# OsPRR1 FVR Day 28 Control
prr1_hap_sub <- read.csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_28_Data_Corrected 2/Control/Day_28_Control_IDIC_Adjusted/Haplopheno/Low/LOC_Os02g40510/IDIC_Adjusted/variety_subset.csv")
prr1_hap     <- read.csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_28_Data_Corrected 2/Control/Day_28_Control_IDIC_Adjusted/Haplopheno/Low/LOC_Os02g40510/IDIC_Adjusted/Variety.csv")

# RCK FVR Day 28 Treatment
rck_hap_sub3 <- read.csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_28_Data_Corrected 2/Treatment/Day_28_Treatment_IDIC_Adjusted/Haplopheno/Low/LOC_Os02g40450/IDIC_Adjusted/variety_subset.csv")
rck_hap3     <- read.csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_28_Data_Corrected 2/Treatment/Day_28_Treatment_IDIC_Adjusted/Haplopheno/Low/LOC_Os02g40450/IDIC_Adjusted/Variety.csv")

# WRKY62 FVR Day 45 Control
wrk62_hap_sub <- read.csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_45_Data/Day_45_Data/Control/Day_45_Control_IDIC_Adjusted/Haplopheno/Low/LOC_Os09g25070/IDIC_Adjusted/variety_subset.csv")
wrk62_hap     <- read.csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_45_Data/Day_45_Data/Control/Day_45_Control_IDIC_Adjusted/Haplopheno/Low/LOC_Os09g25070/IDIC_Adjusted/Variety.csv")

# IIP4 FVR Day 45 Treatment
iip4_hap_sub <- read.csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_45_Data/Day_45_Data/Treatment/Day_45_Treatment_IDIC_Adjusted/Haplopheno/Low/LOC_Os04g38520/IDIC_Adjusted/variety_subset.csv")
iip4_hap     <- read.csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_45_Data/Day_45_Data/Treatment/Day_45_Treatment_IDIC_Adjusted/Haplopheno/Low/LOC_Os04g38520/IDIC_Adjusted/Variety.csv")

# OGR1 CC Day 28 Control
ogr1_hap_sub <- read.csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_28_Data_Corrected 2/Control/Day_28_Control_Chlorophyll_Content_Adjusted/Haplopheno/Low/LOC_Os12g17080/Chlorophyll_Content_Adjusted/variety_subset.csv")
ogr1_hap     <- read.csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_28_Data_Corrected 2/Control/Day_28_Control_Chlorophyll_Content_Adjusted/Haplopheno/Low/LOC_Os12g17080/Chlorophyll_Content_Adjusted/Variety.csv")

# OsPCBP CC Day 45 Control
pcbp_hap_sub <- read.csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_45_Data/Day_45_Data/Control/Day_45_Control_Chlorophyll_Content_Adjusted/Haplopheno/Low/LOC_Os11g46230/Chlorophyll_Content_Adjusted/variety_subset.csv")
pcbp_hap     <- read.csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_45_Data/Day_45_Data/Control/Day_45_Control_Chlorophyll_Content_Adjusted/Haplopheno/Low/LOC_Os11g46230/Chlorophyll_Content_Adjusted/Variety.csv")

# HWH1 CC Day 45 Treatment
hwh1_hap_sub <- read.csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_45_Data/Day_45_Data/Treatment/Day_45_Treatment_Chlorophyll_Content_Adjusted/Haplopheno/Low/LOC_Os02g40840/Chlorophyll_Content_Adjusted/variety_subset.csv")
hwh1_hap     <- read.csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_45_Data/Day_45_Data/Treatment/Day_45_Treatment_Chlorophyll_Content_Adjusted/Haplopheno/Low/LOC_Os02g40840/Chlorophyll_Content_Adjusted/Variety.csv")

# OsCKI1 CC Day 45 Treatment
cki1_hap_sub <- read.csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_45_Data/Day_45_Data/Treatment/Day_45_Treatment_Chlorophyll_Content_Adjusted/Haplopheno/Low/LOC_Os02g40860/Chlorophyll_Content_Adjusted/variety_subset.csv")
cki1_hap     <- read.csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_45_Data/Day_45_Data/Treatment/Day_45_Treatment_Chlorophyll_Content_Adjusted/Haplopheno/Low/LOC_Os02g40860/Chlorophyll_Content_Adjusted/Variety.csv")

# MYB45 CC Day 45 Treatment
myb_hap_sub  <- read.csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_45_Data/Day_45_Data/Treatment/Day_45_Treatment_Chlorophyll_Content_Adjusted/Haplopheno/Low/LOC_Os06g45890/Chlorophyll_Content_Adjusted/variety_subset.csv")
myb_hap      <- read.csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_45_Data/Day_45_Data/Treatment/Day_45_Treatment_Chlorophyll_Content_Adjusted/Haplopheno/Low/LOC_Os06g45890/Chlorophyll_Content_Adjusted/Variety.csv")


## ==========================================================
## 2) Keep UNFILTERED copies for validation panel selection
## ==========================================================

rck_hap_sub_all  <- rck_hap_sub
rck_hap_all      <- rck_hap
rck_hap_sub2_all <- rck_hap_sub2
rck_hap2_all     <- rck_hap2
rck_hap_sub3_all <- rck_hap_sub3
rck_hap3_all     <- rck_hap3

avp1_hap_sub_all <- avp1_hap_sub
avp1_hap_all     <- avp1_hap
prr1_hap_sub_all <- prr1_hap_sub
prr1_hap_all     <- prr1_hap
wrk62_hap_sub_all <- wrk62_hap_sub
wrk62_hap_all     <- wrk62_hap
iip4_hap_sub_all <- iip4_hap_sub
iip4_hap_all     <- iip4_hap
ogr1_hap_sub_all <- ogr1_hap_sub
ogr1_hap_all     <- ogr1_hap
pcbp_hap_sub_all <- pcbp_hap_sub
pcbp_hap_all     <- pcbp_hap
hwh1_hap_sub_all <- hwh1_hap_sub
hwh1_hap_all     <- hwh1_hap
cki1_hap_sub_all <- cki1_hap_sub
cki1_hap_all     <- cki1_hap
myb_hap_sub_all  <- myb_hap_sub
myb_hap_all      <- myb_hap


## ==========================================================
## 3) Filter haplotype groups of interest (for plotting only)
## ==========================================================

rck_hap_sub  <- rck_hap_sub  %>% filter(group == "H2")
rck_hap      <- rck_hap      %>% filter(group == "H2")

rck_hap_sub2 <- rck_hap_sub2 %>% filter(group == "H2")
rck_hap2     <- rck_hap2     %>% filter(group == "H2")

rck_hap_sub3 <- rck_hap_sub3 %>% filter(group == "H2")
rck_hap3     <- rck_hap3     %>% filter(group == "H2")

avp1_hap_sub <- avp1_hap_sub %>% filter(group == "H1")
avp1_hap     <- avp1_hap     %>% filter(group == "H1")

prr1_hap_sub <- prr1_hap_sub %>% filter(group == "H5")
prr1_hap     <- prr1_hap     %>% filter(group == "H5")

wrk62_hap_sub <- wrk62_hap_sub %>% filter(group == "H3")
wrk62_hap     <- wrk62_hap     %>% filter(group == "H3")

iip4_hap_sub  <- iip4_hap_sub %>% filter(group == "H8")
iip4_hap      <- iip4_hap     %>% filter(group == "H8")

ogr1_hap_sub  <- ogr1_hap_sub %>% filter(group == "H1")
ogr1_hap      <- ogr1_hap     %>% filter(group == "H1")

pcbp_hap_sub  <- pcbp_hap_sub %>% filter(group %in% c("H1","H10","H11","H24","H6","H8"))
pcbp_hap      <- pcbp_hap     %>% filter(group %in% c("H1","H10","H11","H24","H6","H8"))

hwh1_hap_sub  <- hwh1_hap_sub %>% filter(group == "H52")
hwh1_hap      <- hwh1_hap     %>% filter(group == "H52")

cki1_hap_sub  <- cki1_hap_sub %>% filter(group == "H1")
cki1_hap      <- cki1_hap     %>% filter(group == "H1")

myb_hap_sub   <- myb_hap_sub  %>% filter(group == "H6")
myb_hap       <- myb_hap      %>% filter(group == "H6")


## ==========================================================
## 4) Helper functions to standardize hap tables
## ==========================================================

unify_subpop <- function(df) {
  df %>%
    mutate(
      SUBPOPULATION = dplyr::coalesce(
        if ("SUBPOPULATION"   %in% names(.)) SUBPOPULATION   else NA_character_,
        if ("SUBPOPULATION.y" %in% names(.)) SUBPOPULATION.y else NA_character_,
        if ("SUBPOPULATION.x" %in% names(.)) SUBPOPULATION.x else NA_character_
      )
    ) %>%
    select(-any_of(c("SUBPOPULATION.x","SUBPOPULATION.y")))
}

as_sub <- function(df) {
  if (!"group" %in% names(df)) df <- mutate(df, group = NA_character_)
  df %>% select(Designation, SUBPOPULATION, group, Gene, Trait, Env, Day)
}

as_full <- function(df) {
  if (!"group" %in% names(df)) df <- mutate(df, group = NA_character_)
  df %>% transmute(Designation = ASSAY.ID, SUBPOPULATION, group, Gene, Trait, Env, Day)
}

prep_sub <- function(df, gene, trait, env, day) {
  df %>%
    left_join(rck_gene_clean, by = "Designation") %>%
    unify_subpop() %>%
    mutate(Gene = gene, Trait = trait, Env = env, Day = day) %>%
    as_sub()
}

prep_full <- function(df, gene, trait, env, day) {
  df %>%
    left_join(rck_gene_clean, by = c("ASSAY.ID" = "Designation")) %>%
    unify_subpop() %>%
    mutate(Gene = gene, Trait = trait, Env = env, Day = day) %>%
    as_full()
}

## ==========================================================
## 5) Build standardized haplotype tables
## ==========================================================

# Subset
final_hap_sub_data <- bind_rows(
  prep_sub(rck_hap_sub,   "LOC_Os02g40450 (RCK)",      "Chlorosis Severity Score", "Control",       "Day_28"),
  prep_sub(rck_hap_sub2,  "LOC_Os02g40450 (RCK)",      "Chlorosis Severity Score", "Fe-deficiency", "Day_28"),
  prep_sub(avp1_hap_sub,  "LOC_Os02g55890 (OsAVP1)",   "Chlorosis Severity Score", "Control",       "Day_15"),
  prep_sub(prr1_hap_sub,  "LOC_Os02g40510 (OsPRR1)",   "FVR",                      "Control",       "Day_28"),
  prep_sub(rck_hap_sub3,  "LOC_Os02g40450 (RCK)",      "FVR",                      "Fe-deficiency", "Day_28"),
  prep_sub(wrk62_hap_sub, "LOC_Os09g25070 (WRKY62)",   "FVR",                      "Control",       "Day_45"),
  prep_sub(iip4_hap_sub,  "LOC_Os04g38520 (IIP4)",     "FVR",                      "Fe-deficiency", "Day_45"),
  prep_sub(ogr1_hap_sub,  "LOC_Os12g17080 (OGR1)",     "Chlorophyll Content",      "Control",       "Day_28"),
  prep_sub(pcbp_hap_sub,  "LOC_Os11g46230 (OsPCBP)",   "Chlorophyll Content",      "Control",       "Day_45"),
  prep_sub(hwh1_hap_sub,  "LOC_Os02g40840 (HWH1)",     "Chlorophyll Content",      "Fe-deficiency", "Day_45"),
  prep_sub(cki1_hap_sub,  "LOC_Os02g40860 (OsCKI1)",   "Chlorophyll Content",      "Fe-deficiency", "Day_45"),
  prep_sub(myb_hap_sub,   "LOC_Os06g45890 (MYB45)",    "Chlorophyll Content",      "Fe-deficiency", "Day_45")
)

# Full 3K
final_hap_full_data <- bind_rows(
  prep_full(rck_hap,   "LOC_Os02g40450 (RCK)",      "Chlorosis Severity Score", "Control",       "Day_28"),
  prep_full(rck_hap2,  "LOC_Os02g40450 (RCK)",      "Chlorosis Severity Score", "Fe-deficiency", "Day_28"),
  prep_full(avp1_hap,  "LOC_Os02g55890 (OsAVP1)",   "Chlorosis Severity Score", "Control",       "Day_15"),
  prep_full(prr1_hap,  "LOC_Os02g40510 (OsPRR1)",   "FVR",                      "Control",       "Day_28"),
  prep_full(rck_hap3,  "LOC_Os02g40450 (RCK)",      "FVR",                      "Fe-deficiency", "Day_28"),
  prep_full(wrk62_hap, "LOC_Os09g25070 (WRKY62)",   "FVR",                      "Control",       "Day_45"),
  prep_full(iip4_hap,  "LOC_Os04g38520 (IIP4)",     "FVR",                      "Fe-deficiency", "Day_45"),
  prep_full(ogr1_hap,  "LOC_Os12g17080 (OGR1)",     "Chlorophyll Content",      "Control",       "Day_28"),
  prep_full(pcbp_hap,  "LOC_Os11g46230 (OsPCBP)",   "Chlorophyll Content",      "Control",       "Day_45"),
  prep_full(hwh1_hap,  "LOC_Os02g40840 (HWH1)",     "Chlorophyll Content",      "Fe-deficiency", "Day_45"),
  prep_full(cki1_hap,  "LOC_Os02g40860 (OsCKI1)",   "Chlorophyll Content",      "Fe-deficiency", "Day_45"),
  prep_full(myb_hap,   "LOC_Os06g45890 (MYB45)",    "Chlorophyll Content",      "Fe-deficiency", "Day_45")
)

final_hap_all <- bind_rows(
  final_hap_sub_data  %>% mutate(Source = "Subset"),
  final_hap_full_data %>% mutate(Source = "Full")
)

## ==========================================================
## 6) Haplotype distribution plot (facet Gene × Day•Env)
## ==========================================================

all_subpops <- c("aro","trop","ind1A","indx","aus","ind1B",
                 "ind3","ind2","admix","subtrop","temp","japx")

subpop_cols <- setNames(
  qualitative_hcl(length(all_subpops), palette = "Dark 3"),
  all_subpops
)

abbr_trait <- function(x) dplyr::case_when(
  grepl("Chlorosis",   x, ignore.case = TRUE) ~ "CV",
  grepl("Chlorophyll", x, ignore.case = TRUE) ~ "CC",
  TRUE ~ x
)

make_hap_barplot <- function(hap_df) {
  df0 <- hap_df %>%
    mutate(
      SUBPOPULATION = factor(SUBPOPULATION, levels = all_subpops),
      DayLabel      = gsub("Day_", "Day ", Day),
      Panel         = factor(paste(DayLabel, "•", Env))
    )
  
  by_subpop <- df0 %>%
    distinct(Gene, group, SUBPOPULATION, Designation, Panel) %>%
    count(Gene, group, SUBPOPULATION, Panel, name = "n")
  
  totals <- df0 %>%
    distinct(Gene, group, Designation, Panel) %>%
    count(Gene, group, Panel, name = "N_total")
  
  plot_df <- by_subpop %>%
    left_join(totals, by = c("Gene","group","Panel")) %>%
    mutate(
      prop   = n / N_total,
      y_id   = interaction(Gene, group, lex.order = TRUE),
      haplab = paste0(group, " (", N_total, ")")
    )
  
  present_rows <- plot_df %>% distinct(Gene, Panel, y_id)
  
  haplab_df <- plot_df %>%
    distinct(Gene, Panel, y_id, haplab) %>%
    mutate(
      hap_x = ifelse(Gene == "LOC_Os02g55890 (OsAVP1)" & Panel == "Day 15 • Control",
                     0.02, -0.06)
    ) %>%
    inner_join(present_rows, by = c("Gene","Panel","y_id"))
  
  trait_lab_df <- hap_df %>%
    mutate(
      DayLabel = gsub("Day_", "Day ", Day),
      Panel    = paste(DayLabel, "•", Env),
      TraitS   = abbr_trait(Trait),
      y_id     = interaction(Gene, group, lex.order = TRUE)
    ) %>%
    distinct(Gene, group, Panel, TraitS, y_id) %>%
    group_by(Gene, group, Panel) %>%
    mutate(
      nlab    = n(),
      x_trait = scales::rescale(seq_len(nlab), to = c(0.30, 0.70))
    ) %>%
    ungroup() %>%
    inner_join(present_rows, by = c("Gene","Panel","y_id"))
  
  guides_df <- plot_df %>%
    distinct(Gene, Panel, y_id) %>%
    mutate(x0 = -0.118, x1 = 0)
  
  ggplot(plot_df, aes(x = prop, y = y_id, fill = SUBPOPULATION)) +
    geom_segment(
      data = guides_df,
      aes(x = x0, xend = x1, y = y_id, yend = y_id),
      inherit.aes = FALSE,
      linetype = "dotted",
      linewidth = 0.3,
      color = "grey50"
    ) +
    geom_col(width = 0.78) +
    facet_grid(Gene ~ Panel, scales = "free_y", space = "free_y", switch = "y") +
    geom_text(
      data = haplab_df,
      aes(x = hap_x, y = y_id, label = haplab),
      inherit.aes = FALSE,
      hjust = ifelse(haplab_df$hap_x < 0, 1, 0),
      size = 3.0
    ) +
    geom_label_repel(
      data = trait_lab_df,
      aes(x = x_trait, y = y_id, label = TraitS),
      inherit.aes = FALSE,
      size = 2.6,
      label.size = 0,
      fill = alpha("white", 0.6),
      direction = "y",
      box.padding = 0.12,
      point.padding = 0.1,
      min.segment.length = 0,
      segment.color = NA,
      force = 0.8,
      seed = 21
    ) +
    scale_x_continuous(labels = scales::percent, breaks = seq(0, 1, 0.25),
                       limits = c(-0.12, 1)) +
    scale_y_discrete(drop = TRUE, expand = expansion(mult = c(0.05, 0.05))) +
    scale_fill_manual(values = subpop_cols, drop = FALSE, name = "Subpopulation") +
    labs(x = NULL, y = NULL) +
    theme_minimal(base_size = 12) +
    theme(
      strip.placement   = "outside",
      strip.background  = element_blank(),
      strip.text.y.left = element_text(angle = 0, hjust = 1, size = 8.2),
      axis.text.y       = element_blank(),
      panel.grid.major.y= element_blank(),
      panel.spacing.y   = unit(0.6, "lines"),
      legend.position   = "bottom",
      plot.margin       = ggplot2::margin(t = 10, r = 30, b = 10, l = 90)
    ) +
    coord_cartesian(clip = "off")
}

# Run plots
p_subset <- make_hap_barplot(final_hap_sub_data)

ggsave(
  filename = "~/Downloads/S11_Fig.tiff",
  plot = p_subset,
  width = 15,
  height = 10,
  units = "in",
  dpi = 300
)

p_full   <- make_hap_barplot(final_hap_full_data)
ggsave(
  filename = "~/Downloads/Fig.11.tiff",
  plot = p_full,
  width = 15,
  height = 10,
  units = "in",
  dpi = 300
)


## ==========================================================
## 7) Quick side-by-side barplots for RCK H2 (subset vs full)
## ==========================================================

pal_vec <- qualitative_hcl(n = length(all_subpops), palette = "Harmonic")
names(pal_vec) <- all_subpops

p1 <- rck_hap_sub %>%
  left_join(rck_gene_clean, by = c("Designation")) %>%
  mutate(SUBPOPULATION = factor(SUBPOPULATION, levels = all_subpops)) %>%
  ggplot(aes(x = SUBPOPULATION, fill = SUBPOPULATION)) +
  geom_bar() +
  scale_fill_manual(values = pal_vec, breaks = all_subpops, limits = all_subpops, drop = FALSE) +
  theme_minimal(base_size = 14) +
  labs(x = "Subpopulation", y = "Count") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

p2 <- rck_hap %>%
  left_join(rck_gene_clean, by = c("ASSAY.ID" = "Designation")) %>%
  mutate(SUBPOPULATION = factor(SUBPOPULATION, levels = all_subpops)) %>%
  ggplot(aes(x = SUBPOPULATION, fill = SUBPOPULATION)) +
  geom_bar() +
  scale_fill_manual(values = pal_vec, breaks = all_subpops, limits = all_subpops, drop = FALSE) +
  theme_minimal(base_size = 14) +
  labs(x = "Subpopulation", y = "Count") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

p1 + p2

## ==========================================================
## 8) Accession lists + Validation panel (RCK)  [FIXED]
##    - selects from FULL (rck_hap_all)
##    - EXCLUDES any accessions that are present in subset files
##    - fixes select() error when score_col is NA
## ==========================================================

## 8.0 Make a join-safe map (do NOT rename rck_gene_clean globally)
rck_gene_map <- rck_gene_clean %>%
  dplyr::rename(ASSAY.ID = Designation)

## 8.0b Build exclusion list: any accession that appears in subset datasets
## (Use *_all copies if you created them; otherwise use the available subset objects)
subset_ids <- unique(c(
  rck_hap_sub_all$Designation,
  rck_hap_sub2_all$Designation,
  rck_hap_sub3_all$Designation
))

## 8.1 Build pool from FULL hap table, excluding subset accessions
rck_var <- rck_hap_all %>%
  left_join(rck_gene_map, by = "ASSAY.ID") %>%
  filter(!ASSAY.ID %in% subset_ids) %>%                 # <-- EXCLUDE subset accessions
  filter(group %in% c("H2", "H17", "H39")) %>%
  filter(SUBPOPULATION != "aus") %>%
  distinct(ASSAY.ID, SUBPOPULATION, group, .keep_all = TRUE)

## 8.2 Target subpops
target_subpops <- c("indx", "ind2", "aro")
rck_panel_pool <- rck_var %>% filter(SUBPOPULATION %in% target_subpops)

## 8.3 Keep only subpops where H2 co-occurs with H17 or H39
cooccur_subpops <- rck_panel_pool %>%
  group_by(SUBPOPULATION) %>%
  summarise(
    has_H2  = any(group == "H2"),
    has_bad = any(group %in% c("H17","H39")),
    .groups = "drop"
  ) %>%
  filter(has_H2 & has_bad) %>%
  pull(SUBPOPULATION)

rck_panel_pool2 <- rck_panel_pool %>%
  filter(SUBPOPULATION %in% cooccur_subpops)

## 8.4 Decide which score column to use (if present)
score_col <- dplyr::case_when(
  "CV_Scores_Adjusted" %in% names(rck_panel_pool2) ~ "CV_Scores_Adjusted",
  "IDIC_Adjusted"      %in% names(rck_panel_pool2) ~ "IDIC_Adjusted",
  "Chlorophyll_Content_Adjusted" %in% names(rck_panel_pool2) ~ "Chlorophyll_Content_Adjusted",
  TRUE ~ NA_character_
)

higher_is_better <- !is.na(score_col) && grepl("Chlorophyll", score_col, ignore.case = TRUE)

## 8.5 Select up to 3 per haplotype × subpop (constant n = 3)
if (!is.na(score_col)) {
  rck_panel_selected <- rck_panel_pool2 %>%
    group_by(SUBPOPULATION, group) %>%
    { if (higher_is_better) arrange(., desc(.data[[score_col]]), .by_group = TRUE)
      else arrange(., .data[[score_col]], .by_group = TRUE) } %>%
    slice_head(n = 3) %>%
    ungroup()
} else {
  rck_panel_selected <- rck_panel_pool2 %>%
    arrange(SUBPOPULATION, group, ASSAY.ID) %>%
    group_by(SUBPOPULATION, group) %>%
    slice_head(n = 3) %>%
    ungroup()
}

## 8.6 Reference checks (EDIT THESE)
tolerant_check    <- "PUT_TOLERANT_CHECK_ASSAY_ID_HERE"
susceptible_check <- "PUT_SUSCEPTIBLE_CHECK_ASSAY_ID_HERE"

check_rows <- rck_gene_map %>%
  filter(ASSAY.ID %in% c(tolerant_check, susceptible_check)) %>%
  mutate(
    group = case_when(
      ASSAY.ID == tolerant_check    ~ "CHECK_TOLERANT",
      ASSAY.ID == susceptible_check ~ "CHECK_SUSCEPTIBLE",
      TRUE ~ "CHECK"
    ),
    Note = "Reference check"
  )

## 8.7 Final panel + export (FIX: handle score_col safely)
validation_panel <- rck_panel_selected %>%
  mutate(Note = "Matched subpop panel") %>%
  bind_rows(check_rows)

validation_panel <- if (!is.na(score_col)) {
  validation_panel %>%
    select(ASSAY.ID, SUBPOPULATION, group, Note, all_of(score_col)) %>%
    arrange(group, SUBPOPULATION, ASSAY.ID)
} else {
  validation_panel %>%
    select(ASSAY.ID, SUBPOPULATION, group, Note) %>%
    arrange(group, SUBPOPULATION, ASSAY.ID)
}

write_csv(validation_panel, "~/Downloads/RCK_validation_panel.csv")

## 8.8 Quick sanity summaries
validation_panel %>%
  count(SUBPOPULATION, group) %>%
  arrange(SUBPOPULATION, group)

cooccur_subpops
