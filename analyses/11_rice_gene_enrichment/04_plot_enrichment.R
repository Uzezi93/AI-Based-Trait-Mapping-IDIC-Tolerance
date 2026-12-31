# S25 uses the saved g:SCS-adjusted results. Each panel has its own
# x-axis, but all six use the same term colors and gene-count scale.
plot_enrichment <- function(results, output_dir) {
  panel_names <- c(
    Day15_Control = "15 DAS, Control", Day15_Fe_deficiency = "15 DAS, Fe-deficiency",
    Day28_Control = "28 DAS, Control", Day28_Fe_deficiency = "28 DAS, Fe-deficiency",
    Day45_Control = "45 DAS, Control", Day45_Fe_deficiency = "45 DAS, Fe-deficiency"
  )
  colors <- c("GO:BP" = "#1b9e77", "GO:MF" = "#7570b3",
              "GO:CC" = "#d95f02", "KEGG" = "#e7298a")
  terms <- results %>% filter(p_value < 0.05)
  max_genes <- max(terms$intersection_size)
  panels <- lapply(names(panel_names), function(group) {
    data <- terms %>%
      filter(gene_set == group) %>%
      arrange(p_value, desc(intersection_size)) %>%
      slice_head(n = 10) %>%
      mutate(label = stringr::str_wrap(term_name, width = 37),
             label = factor(label, levels = rev(unique(label))))
    if (!nrow(data)) {
      return(ggplot() + theme_void() + labs(title = panel_names[[group]]) +
             annotate("text", x = 0, y = 0, label = "No significant terms"))
    }
    ggplot(data, aes(-log10(p_value), label, color = source, size = intersection_size)) +
      geom_point(alpha = 0.9, show.legend = TRUE) +
      scale_color_manual(values = colors, limits = names(colors), drop = FALSE) +
      scale_size_continuous(range = c(2.5, 7), limits = c(1, max_genes),
                            breaks = c(2, 4, 8, 16)) +
      guides(color = guide_legend(order = 1, override.aes = list(size = 4)),
             size = guide_legend(order = 2)) +
      labs(title = panel_names[[group]], x = expression(-log[10]("g:SCS-adjusted " * italic(P))),
           y = NULL, color = "Source", size = "Genes") +
      theme_bw(base_size = 12) +
      theme(plot.title = element_text(face = "bold", hjust = 0.5),
            axis.text.y = element_text(size = 11.5, color = "black"),
            panel.grid.minor = element_blank(), legend.position = "bottom",
            legend.text = element_text(size = 12), legend.title = element_text(size = 12))
  })
  # Use the common legend from the first panel so every source appears once.
  legend <- cowplot::get_legend(panels[[1]])
  plots <- patchwork::wrap_plots(panels, ncol = 2) & theme(legend.position = "none")
  figure <- cowplot::plot_grid(plots, legend, ncol = 1, rel_heights = c(1, 0.055))
  for (extension in c("png", "pdf", "tiff")) {
    path <- file.path(output_dir, paste0("S25_Fig.", extension))
    options <- if (extension == "tiff") list(compression = "lzw") else list()
    do.call(ggsave, c(list(filename = path, plot = figure, width = 15, height = 18,
                          dpi = 300, bg = "white"), options))
  }
}
