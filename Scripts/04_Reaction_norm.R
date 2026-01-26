# ============================================================
# Reaction norms + persistence summaries for GWAS hits
# (Organized version — same logic, cleaner structure)
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(tidyr)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(cowplot)
  library(tibble)
})

set.seed(123)

# ============================================================
# 0) Paths + small helpers
# ============================================================

prep_pheno <- function(df, day, env, trait) {
  df %>%
    rename(LineID = 1, Value = 2) %>%
    mutate(Day = day, Env = env, Trait = trait)
}

prep_gwas_df <- function(df, trait, day, env) {
  
  df_std <- df %>%
    rename_with(~ gsub("\\.+", "_", .x)) %>%
    rename_with(~ gsub("[\\(\\)#]", "", .x)) %>%
    rename_with(~ gsub("\\s+", "_", .x)) %>%
    rename_with(tolower)
  
  df_std <- df_std %>%
    mutate(
      qtn_effect2 = if ("qtn_effect" %in% names(.)) qtn_effect
      else rowMeans(select(., matches("snp_effect", ignore.case = TRUE)), na.rm = TRUE),
      logp2 = if (any(grepl("log", names(.), ignore.case = TRUE)))
        rowMeans(select(., matches("log", ignore.case = TRUE)), na.rm = TRUE)
      else NA_real_
    )
  
  rs_col  <- intersect(c("rs", "rs_", "rsid"), names(df_std))
  pos_col <- intersect(c("marker_position_bp", "marker_position"), names(df_std))
  
  df_std %>%
    transmute(
      Trait  = trait,
      Day    = day,
      Env    = env,
      RS     = if (length(rs_col) > 0) .[[rs_col[1]]] else NA_character_,
      Chr    = chromosome,
      Pos    = if (length(pos_col) > 0) suppressWarnings(as.numeric(.[[pos_col[1]]])) else NA_real_,
      Effect = qtn_effect2,
      logP   = logp2
    )
}

# ============================================================
# 1) Load phenotypes (CV/FVR/CC across days × env)
# ============================================================

# ---- CV ----
Day_15_CV_con <- read_csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_15_Data/Day_15_Data/Control/Day_15_Control_CV_Adjusted/Day_15_Control_CV_Adjusted.csv")
Day_15_CV_trd <- read_csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_15_Data/Day_15_Data/Treatment/Day_15_Treatment_CV_Adjusted/Day_15_Treatment_CV_Adjusted.csv")
Day_28_CV_con <- read_csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_28_Data_Corrected 2/Control/Day_28_Control_CV_Adjusted.csv")
Day_28_CV_trd <- read_csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_28_Data_Corrected 2/Treatment/Day_28_Treatment_CV_Adjusted.csv")
Day_45_CV_con <- read_csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_45_Data/Day_45_Data/Control/Day_45_Control_CV_Adjusted/Day_45_Control_CV_Adjusted.csv")
Day_45_CV_trd <- read_csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_45_Data/Day_45_Data/Treatment/Day_45_Treatment_CV_Adjusted/Day_45_Treatment_CV_Adjusted.csv")

# ---- FVR ----
Day_15_FVR_con <- read_csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_15_Data/Day_15_Data/Control/Day_15_Control_IDIC_Adjusted/Day_15_Control_IDIC_Adjusted.csv")
Day_15_FVR_trd <- read_csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_15_Data/Day_15_Data/Treatment/Day_15_Treatment_IDIC_Adjusted/Day_15_Treatment_IDIC_Adjusted.csv")
Day_28_FVR_con <- read_csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_28_Data_Corrected 2/Control/Day_28_Control_IDIC_Adjusted.csv")
Day_28_FVR_trd <- read_csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_28_Data_Corrected 2/Treatment/Day_28_Treatment_IDIC_Adjusted.csv")
Day_45_FVR_con <- read_csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_45_Data/Day_45_Data/Control/Day_45_Control_IDIC_Adjusted/Day_45_Control_IDIC_Adjusted.csv")
Day_45_FVR_trd <- read_csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_45_Data/Day_45_Data/Treatment/Day_45_Treatment_IDIC_Adjusted/Day_45_Treatment_IDIC_Adjusted.csv")

# ---- CC ----
Day_28_CC_con <- read_csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_28_Data_Corrected 2/Control/Day_28_Control_Chlorophyll_Content_Adjusted.csv")
Day_28_CC_trd <- read_csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_28_Data_Corrected 2/Treatment/Day_28_Treatment_Chlorophyll_Content_Adjusted.csv")
Day_45_CC_con <- read_csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_45_Data/Day_45_Data/Control/Day_45_Control_Chlorophyll_Content_Adjusted/Day_45_Control_Chlorophyll_Content_Adjusted.csv")
Day_45_CC_trd <- read_csv("~/OneDrive - University of Massachusetts Boston/IRRI_South_Asia/Day_45_Data/Day_45_Data/Treatment/Day_45_Treatment_Chlorophyll_Content_Adjusted/Day_45_Treatment_Chlorophyll_Content_Adjusted.csv")

pheno_all <- bind_rows(
  prep_pheno(Day_15_CV_con, 15, "Control",       "CV"),
  prep_pheno(Day_15_CV_trd, 15, "Fe-deficiency", "CV"),
  prep_pheno(Day_28_CV_con, 28, "Control",       "CV"),
  prep_pheno(Day_28_CV_trd, 28, "Fe-deficiency", "CV"),
  prep_pheno(Day_45_CV_con, 45, "Control",       "CV"),
  prep_pheno(Day_45_CV_trd, 45, "Fe-deficiency", "CV"),
  
  prep_pheno(Day_15_FVR_con, 15, "Control",       "FVR"),
  prep_pheno(Day_15_FVR_trd, 15, "Fe-deficiency", "FVR"),
  prep_pheno(Day_28_FVR_con, 28, "Control",       "FVR"),
  prep_pheno(Day_28_FVR_trd, 28, "Fe-deficiency", "FVR"),
  prep_pheno(Day_45_FVR_con, 45, "Control",       "FVR"),
  prep_pheno(Day_45_FVR_trd, 45, "Fe-deficiency", "FVR"),
  
  prep_pheno(Day_28_CC_con, 28, "Control",       "CC"),
  prep_pheno(Day_28_CC_trd, 28, "Fe-deficiency", "CC"),
  prep_pheno(Day_45_CC_con, 45, "Control",       "CC"),
  prep_pheno(Day_45_CC_trd, 45, "Fe-deficiency", "CC")
)

env_stats <- pheno_all %>%
  group_by(Trait, Day, Env) %>%
  summarise(
    trait_mean = mean(Value, na.rm = TRUE),
    trait_sd   = sd(Value, na.rm = TRUE),
    .groups = "drop"
  )

# ============================================================
# 2) Load GWAS results (Identified + opposite intermediate)
# ============================================================
# (UNCHANGED — your long read_csv blocks remain as-is here)
# ... keep all your Day_XX_*_gwas objects exactly as you currently have ...
# ============================================================

# ============================================================
# 3) Combine all GWAS datasets into one standardized table
# ============================================================
# (UNCHANGED — your gwas_data <- bind_rows(...) stays the same)
# ============================================================

# ============================================================
# 4) Deduplicate GWAS rows + standardize effects by env SD
# ============================================================

gwas_data_dedup <- gwas_data %>%
  mutate(
    RS  = as.character(RS),
    Chr = suppressWarnings(as.integer(Chr)),
    Pos = suppressWarnings(as.numeric(Pos))
  ) %>%
  filter(!is.na(RS)) %>%
  group_by(Trait, Day, Env, RS, Chr, Pos) %>%
  summarise(
    Effect = if (all(is.na(Effect))) NA_real_ else mean(Effect, na.rm = TRUE),
    logP   = if (all(is.na(logP)))   NA_real_ else mean(as.numeric(logP), na.rm = TRUE),
    .groups = "drop"
  )

dat_plot <- gwas_data_dedup %>%
  left_join(env_stats, by = c("Trait","Day","Env")) %>%
  mutate(
    effect_std = Effect / trait_sd,
    Env   = factor(Env, levels = c("Control","Fe-deficiency")),
    Trait = factor(Trait, levels = c("CV","FVR","CC")),
    Day   = factor(Day, levels = c(15,28,45))
  )

# ============================================================
# 5) Reaction norm plots (Fig 5)
# ============================================================

dat_plot_clean <- dat_plot %>%
  group_by(Trait, Day, RS, Env) %>%
  summarise(
    trait_mean = first(trait_mean),
    effect_std = mean(effect_std, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  group_by(Trait, Day) %>%
  mutate(
    x_rng = diff(range(trait_mean, na.rm = TRUE)),
    x_off = ifelse(Env == "Control", -0.02 * x_rng, 0.02 * x_rng),
    x_jit = trait_mean + x_off
  ) %>%
  ungroup()

dat_path <- dat_plot_clean %>% arrange(Trait, Day, RS, Env)

trait_titles <- c(CV = "CV", FVR = "FVR", CC = "CC")

plot_trait <- function(tr) {
  ttl <- if (tr %in% names(trait_titles)) trait_titles[[tr]] else tr
  df  <- filter(dat_plot_clean, Trait == tr)
  dfp <- filter(dat_path, Trait == tr)
  
  ggplot(df, aes(x = x_jit, y = effect_std)) +
    geom_hline(yintercept = 0, linetype = 2, linewidth = 0.4) +
    geom_path(data = dfp, aes(group = interaction(RS, Day)),
              color = "grey55", linewidth = 0.6) +
    geom_point(aes(color = Env), size = 2.8) +
    scale_color_manual(values = c("Control" = "forestgreen",
                                  "Fe-deficiency" = "darkred"),
                       breaks = c("Control","Fe-deficiency")) +
    facet_wrap(~ Day, scales = "free_x", nrow = 1) +
    labs(title = ttl, x = "Trait Mean per Environment", y = NULL, color = "Environment") +
    theme_bw(base_size = 13) +
    theme(panel.grid.minor = element_blank(),
          strip.background = element_blank(),
          strip.text = element_text(face = "bold"))
}

p_cv  <- plot_trait("CV")
p_fvr <- plot_trait("FVR")
p_cc  <- plot_trait("CC")

pA <- cowplot::ggdraw(p_cv)
pB <- cowplot::ggdraw(p_fvr)
pC <- cowplot::ggdraw(p_cc)

fig_stack <- patchwork::wrap_plots(pA, pB, pC, ncol = 1, heights = c(1,1,1))

ylab <- cowplot::ggdraw() +
  cowplot::draw_label("Standardized Marker Effect",
                      angle = 90, vjust = 0.5, hjust = 0.5,
                      fontface = "bold", size = 13)

fig5_grid <- cowplot::plot_grid(ylab, fig_stack, ncol = 2, rel_widths = c(0.07, 1))
fig5_grid

ggsave("~/Downloads/IRRI_fig5.tiff", fig5_grid, width = 10, height = 10, dpi = 300)

# ------------------------------------------------------------
# Export reaction-norm plotting data
# ------------------------------------------------------------

reaction_norm_table <- dat_plot_clean %>%
  select(
    Trait,            # CV / FVR / CC
    Day,              # 15 / 28 / 45
    RS,               # SNP identifier
    Environment = Env,
    Trait_Mean = trait_mean,
    Standardized_Effect = effect_std
  ) %>%
  arrange(Trait, Day, RS, Environment)

write.csv(
  reaction_norm_table,
  "~/Downloads/IRRI_reaction_norm_data_TableSx.csv",
  row.names = FALSE
)


# ============================================================
# 6) Effect correlation + plasticity slope summaries
# What this section does:
#   (A) Aggregates SNP-level standardized effects per Trait × Day × Env
#   (B) Quantifies cross-environment stability: corr(effect_std Control vs Fe-def)
#   (C) Computes allelic "plasticity slope": Δ(effect_std) / Δ(trait_mean)
#   (D) Visualizes (A) correlations and (C) slope distributions, plus a median summary
# ============================================================

dat_agg <- dat_plot %>%
  group_by(Trait, Day, Env, RS) %>%
  summarise(
    effect_std = mean(effect_std, na.rm = TRUE),
    trait_mean = mean(trait_mean, na.rm = TRUE),
    .groups = "drop"
  )

eff_corr <- dat_agg %>%
  select(Trait, Day, Env, RS, effect_std) %>%
  pivot_wider(names_from = Env, values_from = effect_std) %>%
  group_by(Trait, Day) %>%
  summarise(
    r = cor(Control, `Fe-deficiency`, use = "pairwise.complete.obs"),
    n_pairs = sum(!is.na(Control) & !is.na(`Fe-deficiency`)),
    .groups = "drop"
  )

# ---- robust slope settings ----
tol <- 1e-6  # adjust if your trait_mean scale is large (try 1e-4)

plast <- dat_agg %>%
  select(Trait, Day, Env, RS, effect_std, trait_mean) %>%
  pivot_wider(names_from = Env, values_from = c(effect_std, trait_mean)) %>%
  rename(
    e_ctrl = `effect_std_Control`,
    e_fe   = `effect_std_Fe-deficiency`,
    m_ctrl = `trait_mean_Control`,
    m_fe   = `trait_mean_Fe-deficiency`
  ) %>%
  mutate(
    delta_e = e_fe - e_ctrl,
    delta_m = m_fe - m_ctrl,
    
    slope = case_when(
      is.na(delta_e) | is.na(delta_m) ~ NA_real_,
      abs(delta_m) < tol & abs(delta_e) < tol ~ 0,      # 0/0 -> no env shift
      abs(delta_m) < tol ~ NA_real_,                    # unstable division
      TRUE ~ delta_e / delta_m
    ),
    
    slope_flag = case_when(
      is.na(delta_e) | is.na(delta_m) ~ "missing_env_value",
      abs(delta_m) < tol & abs(delta_e) < tol ~ "no_env_shift (0/0 -> slope=0)",
      abs(delta_m) < tol ~ "tiny_delta_mean (slope undefined)",
      TRUE ~ "ok"
    )
  )

# More informative summary (you can report counts alongside medians)
plast_summary <- plast %>%
  group_by(Trait, Day) %>%
  summarise(
    median_slope = median(slope, na.rm = TRUE),
    iqr_slope    = IQR(slope, na.rm = TRUE),
    n_slope_used = sum(!is.na(slope)),
    n_ok         = sum(slope_flag == "ok"),
    n_no_shift   = sum(grepl("^no_env_shift", slope_flag)),
    n_tiny_dm    = sum(grepl("^tiny_delta_mean", slope_flag)),
    n_missing    = sum(slope_flag == "missing_env_value"),
    .groups = "drop"
  )

# Optional: quick check for your specific issue (CV Day 45)
plast %>%
  filter(Trait == "CV", Day == 45) %>%
  count(slope_flag, name = "n") %>%
  arrange(desc(n))

trait_cols <- c("CV"="lightblue", "FVR"="steelblue4", "CC"="lightgreen")

p_effcorr <- ggplot(eff_corr, aes(x = Day, y = r, color = Trait, group = Trait)) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  scale_y_continuous(limits = c(-1, 1)) +
  scale_color_manual(values = trait_cols) +
  labs(
    x = "Day",
    y = "Effect-size correlation across environments (r)",
    color = "Trait"
  ) +
  theme_bw()

p_plast_dist <- ggplot(plast, aes(x = Day, y = slope, fill = Trait)) +
  geom_boxplot(outlier.alpha = 0.3) +
  facet_wrap(~Trait, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = trait_cols) +
  labs(
    x = "Day",
    y = "Allelic plasticity slope (Δeffect_std / Δmean)",
    fill = "Trait"
  ) +
  theme_bw()

# ---- Combine first two plots into S6 Fig ----
S11_Fig <- (p_effcorr / p_plast_dist) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 16, face = "bold"))

S11_Fig

ggsave(
  filename = "~/Downloads/S11_Fig.tiff",
  plot = S11_Fig,
  width = 10,
  height = 8,
  units = "in",
  dpi = 300
)

# Optional: keep your median slope ± IQR plot
ggplot(plast_summary, aes(x = Day, y = median_slope, color = Trait, group = Trait)) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = median_slope - iqr_slope/2,
                    ymax = median_slope + iqr_slope/2),
                width = 0.2) +
  scale_color_manual(values = trait_cols) +
  labs(y = "Median slope ± IQR", x = "Day") +
  theme_bw() +
  facet_wrap(~Trait)

write.table(plast_summary, file = "~/Downloads/IRRI_plast_summary", sep = "\t", quote = FALSE, row.names = FALSE)

# ============================================================
# 7) Persistent SNPs plot + heatmaps + composite Fig4
# ============================================================

mta <- read.csv("~/Downloads/identified_MTAs.csv") %>%
  select(Trait, Timepoint, Env, RS, Chr, Marker.position, MAF, Genotype) %>%
  mutate(
    .day = suppressWarnings(as.integer(sub("^Day_", "", Timepoint))),
    .day = ifelse(!is.na(.day) & .day >= 46L, 45L, .day),
    Timepoint = ifelse(is.na(.day), Timepoint, paste0("Day_", .day))
  ) %>%
  select(-.day) %>%
  mutate(Timepoint = factor(Timepoint, levels = c("Day_15","Day_28","Day_45")))

persistent_snps <- mta %>%
  group_by(Chr, Marker.position, RS) %>%
  summarise(
    n_timepoints = n_distinct(Timepoint),
    n_envs = n_distinct(Env),
    .groups = "drop"
  ) %>%
  filter(n_timepoints > 1 | n_envs > 1)

plot_data <- mta %>%
  inner_join(persistent_snps, by = c("Chr","Marker.position","RS")) %>%
  mutate(Timepoint = factor(Timepoint, levels = c("Day_15","Day_28","Day_45")))

method_env <- plot_data %>%
  group_by(Chr, Marker.position, Timepoint, Trait) %>%
  summarise(
    Envs = n_distinct(Env),
    Env_status_method = case_when(
      Envs == 1 & all(Env == "Control")       ~ "Control only",
      Envs == 1 & all(Env == "Fe-deficiency") ~ "Fe-deficiency only",
      Envs > 1                                ~ "Both envs"
    ),
    RS_label = paste(
      unique(ifelse(grepl("^rs", RS, ignore.case = TRUE), RS, paste0("rs", RS))),
      collapse = ", "
    ),
    .groups = "drop"
  )

plot_data_unique <- method_env %>%
  group_by(Chr, Marker.position, Timepoint) %>%
  summarise(
    RS_label = first(RS_label),
    Methods  = paste(unique(Trait), collapse = ", "),
    Env_status = if (n_distinct(Env_status_method) == 1) first(Env_status_method) else "Method overlap",
    Method_tags = paste(paste0(Trait, ": ",
                               recode(Env_status_method,
                                      "Control only"       = "control",
                                      "Fe-deficiency only" = "Fe-def",
                                      "Both envs"          = "both")),
                        collapse = "; "),
    .groups = "drop"
  ) %>%
  mutate(anno_label = paste0(RS_label, "\n(", Methods, ")\n", Method_tags))

fig4 <- ggplot(plot_data_unique,
               aes(x = Marker.position/1e6,
                   y = Timepoint,
                   color = Env_status,
                   group = interaction(Chr, Marker.position))) +
  geom_line(color = "grey60", linetype = "dashed", linewidth = 0.6) +
  geom_point(size = 4) +
  geom_text_repel(aes(label = anno_label),
                  size = 3, lineheight = 0.9,
                  box.padding = 0.6, point.padding = 0.3,
                  max.overlaps = Inf, show.legend = FALSE) +
  scale_color_manual(values = c("Control only" = "green3",
                                "Fe-deficiency only" = "red3",
                                "Both envs" = "blue3",
                                "Method overlap" = "purple")) +
  labs(y = "Timepoint", color = "Environment") +
  theme_minimal(base_size = 12) +
  theme(
    axis.title.x = element_blank(),
    axis.text.x  = element_blank(),
    axis.ticks.x = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank()
  )

# ---- heatmaps for counts ----
mta2 <- mta %>%
  filter(Timepoint %in% c("Day_15","Day_28","Day_45")) %>%
  mutate(
    Timepoint = factor(Timepoint, levels = c("Day_15","Day_28","Day_45")),
    Env       = factor(Env, levels = c("Control","Fe-deficiency"))
  )

counts <- mta2 %>%
  group_by(Trait, Timepoint, Env) %>%
  summarise(n_snps = n_distinct(RS), .groups = "drop")

totals <- counts %>%
  group_by(Env) %>%
  summarise(total_mtas = sum(n_snps), .groups = "drop")

ctrl_total <- totals$total_mtas[totals$Env == "Control"]
fe_total   <- totals$total_mtas[totals$Env == "Fe-deficiency"]

ctrl_img <- path.expand("~/Downloads/plot_fig1.png")
fe_img   <- path.expand("~/Downloads/plot_image2.png")

p_ctrl <- counts %>%
  filter(Env == "Control") %>%
  ggplot(aes(x = Timepoint, y = Trait, fill = n_snps)) +
  geom_tile(color = "white") +
  geom_text(aes(label = n_snps), size = 3) +
  scale_fill_gradientn(colours = c("#F0FFF4", "#7FD48A", "#1E7F3B")) +
  labs(title = paste0("Control (", ctrl_total, ")"), x = " ", y = "Method", fill = "MTAs") +
  theme_minimal(base_size = 12) +
  theme(panel.grid = element_blank(), legend.position = "right")

p_fe <- counts %>%
  filter(Env == "Fe-deficiency") %>%
  ggplot(aes(x = Timepoint, y = Trait, fill = n_snps)) +
  geom_tile(color = "white") +
  geom_text(aes(label = n_snps), size = 3) +
  scale_fill_gradientn(colours = c("#FFF0F0", "#F28B82", "#B3261E")) +
  labs(title = paste0("Fe-deficiency (", fe_total, ")"), x = " ", y = NULL, fill = "MTAs") +
  theme_minimal(base_size = 12) +
  theme(panel.grid = element_blank(), legend.position = "right")

make_side_col <- function(img_path) {
  top <- if (file.exists(img_path)) {
    ggdraw() + draw_image(img_path, x = 0.5, y = 0.5, scale = 1)
  } else {
    ggdraw()
  }
  (top) / guide_area() + plot_layout(heights = c(2, 1))
}

ctrl_side <- make_side_col(ctrl_img)
fe_side   <- make_side_col(fe_img)

p_ctrl_full <- wrap_plots(p_ctrl, ctrl_side, ncol = 2, widths = c(4,1), guides = "collect")
p_fe_full   <- wrap_plots(p_fe,   fe_side,   ncol = 2, widths = c(4,1), guides = "collect")

# ---- final composite Fig4 ----
pA <- ggdraw(p_ctrl_full)
pB <- ggdraw(p_fe_full)
pC <- ggdraw(fig4)

fig4_grid <- (pA | pB) / pC +
  plot_layout(heights = c(1,1)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 18, face = "bold"))

fig4_grid
ggsave("~/Downloads/IRRI_fig4.tiff", fig4_grid, width = 10, height = 6, dpi = 300)
