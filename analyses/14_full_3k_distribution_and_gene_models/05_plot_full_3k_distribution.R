#!/usr/bin/env Rscript

# Plot full-3K favorable-haplotype distributions and subpopulation enrichment.
# Run this on the Mac after copying the 03_distribution files from Unity.

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(colorspace)
})

arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) < 1) {
  stop(
    "Usage: Rscript plot_full_3K_haplotype_distribution.R ",
    "/path/to/Full_3K_Haplotype_Distribution_Results"
  )
}

result_dir <- normalizePath(arguments[1], mustWork = TRUE)
distribution_file <- file.path(result_dir, "favorable_haplotype_distribution.csv")
enrichment_file <- file.path(result_dir, "favorable_haplotype_enrichment_tests.csv")

required_files <- c(distribution_file, enrichment_file)
if (any(!file.exists(required_files))) {
  stop(
    "Missing required result file(s):\n",
    paste(required_files[!file.exists(required_files)], collapse = "\n")
  )
}

distribution <- read.csv(
  distribution_file, check.names = FALSE, stringsAsFactors = FALSE
)
enrichment <- read.csv(
  enrichment_file, check.names = FALSE, stringsAsFactors = FALSE
)

subpopulation_order <- c(
  "aro", "trop", "ind1A", "indx", "aus", "ind1B",
  "ind3", "ind2", "admix", "subtrop", "temp", "japx"
)
subpopulation_colors <- setNames(
  qualitative_hcl(length(subpopulation_order), palette = "Dark 3"),
  subpopulation_order
)

make_context_label <- function(msu, haplotype, n) {
  paste0(msu, ": ", haplotype, " (n = ", n, ")")
}

all_distribution <- distribution
distribution <- distribution %>%
  filter(Panel == "Full 3K Rice Genome panel") %>%
  mutate(
    Subpopulation = factor(Subpopulation, levels = subpopulation_order),
    Trait = recode(
      phenotyping_method,
      CV = "CV score", FVR = "FVR", CC = "Chlorophyll content"
    ),
    Day_condition = paste0(day_DAS, " DAS, ", environment),
    Context = make_context_label(MSU_ID, study_haplotype, N_favorable_total)
  )

context_order <- distribution %>%
  distinct(day_DAS, environment, Trait, MSU_ID, Context) %>%
  arrange(day_DAS, environment, Trait, MSU_ID) %>%
  pull(Context)

distribution <- distribution %>%
  mutate(Context = factor(Context, levels = rev(context_order)))

# Plot how accessions with each favorable haplotype are distributed across
# subpopulations. Read the enrichment tests from the saved results.
distribution_plot <- ggplot(
  distribution,
  aes(Proportion_of_favorable_carriers, Context, fill = Subpopulation)
) +
  geom_col(width = 0.72, na.rm = TRUE) +
  facet_wrap(vars(Day_condition, Trait), ncol = 2, scales = "free_y") +
  scale_x_continuous(
    labels = scales::percent,
    breaks = seq(0, 1, 0.25),
    limits = c(0, 1),
    expand = c(0, 0)
  ) +
  scale_fill_manual(
    values = subpopulation_colors,
    breaks = subpopulation_order,
    drop = FALSE,
    name = "Subpopulation"
  ) +
  labs(
    x = "Distribution of favorable-haplotype carriers",
    y = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(
    strip.text = element_text(face = "bold"),
    axis.text.y = element_text(size = 8.5, colour = "black"),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "bottom"
  )

enrichment <- enrichment %>%
  mutate(
    Subpopulation = factor(Subpopulation, levels = subpopulation_order),
    Trait = recode(
      phenotyping_method,
      CV = "CV score", FVR = "FVR", CC = "Chlorophyll content"
    ),
    Day_condition = paste0(day_DAS, " DAS, ", environment),
    Context = paste0(
      make_context_label(MSU_ID, study_haplotype, N_favorable_total),
      "\n", Day_condition, ", ", Trait
    ),
    Context = factor(Context, levels = rev(unique(Context))),
    Log2_enrichment = ifelse(
      is.na(Observed_expected_ratio) | Observed_expected_ratio <= 0,
      NA_real_, log2(Observed_expected_ratio)
    ),
    Significance = case_when(
      !is.na(P_adjusted_within_context) & P_adjusted_within_context < 0.001 ~ "***",
      !is.na(P_adjusted_within_context) & P_adjusted_within_context < 0.01 ~ "**",
      !is.na(P_adjusted_within_context) & P_adjusted_within_context < 0.05 ~ "*",
      TRUE ~ ""
    ),
    Count_label = ifelse(
      N_subpopulation > 0,
      paste0(N_favorable, "/", N_subpopulation, Significance),
      ""
    )
  )

enrichment_plot <- ggplot(
  enrichment,
  aes(Subpopulation, Context, fill = Log2_enrichment)
) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = Count_label), size = 3) +
  scale_fill_gradient2(
    low = "#3B6FB6", mid = "white", high = "#C43C39",
    midpoint = 0, na.value = "grey92",
    name = expression(log[2](Observed/Expected))
  ) +
  labs(x = "Rice subpopulation", y = NULL) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.text.y = element_text(size = 9, colour = "black"),
    panel.grid = element_blank(),
    legend.position = "bottom"
  )

save_plot <- function(plot, stem, width, height) {
  ggsave(
    file.path(result_dir, paste0(stem, ".png")),
    plot, width = width, height = height, dpi = 400
  )
  ggsave(
    file.path(result_dir, paste0(stem, ".pdf")),
    plot, width = width, height = height
  )
  ggsave(
    file.path(result_dir, paste0(stem, ".tiff")),
    plot, width = width, height = height,
    units = "in", dpi = 300, compression = "lzw"
  )
}

save_plot(
  distribution_plot,
  "full_3K_favorable_haplotype_distribution",
  13, 8
)
save_plot(
  enrichment_plot,
  "full_3K_favorable_haplotype_enrichment",
  14, 10
)

study_distribution <- all_distribution %>%
  filter(Panel == "372-accession experimental subset") %>%
  mutate(
    Subpopulation = factor(ifelse(Subpopulation == "", NA, Subpopulation),
                           levels = subpopulation_order),
    Trait = recode(phenotyping_method, CV = "CV score", FVR = "FVR", CC = "Chlorophyll content"),
    Day_condition = paste0(day_DAS, " DAS, ", environment),
    Context = make_context_label(MSU_ID, study_haplotype, N_favorable_total),
    Context = factor(Context, levels = rev(unique(Context)))
  )
save_plot(distribution_plot %+% study_distribution,
          "study_panel_favorable_haplotype_distribution", 13, 8)

cat("Plots saved to:", result_dir, "\n")
