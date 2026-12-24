# Round 4 WP1 figures from the aggregate tables only. Sourced by run.R.

r4n_figures <- function() {
  suppressPackageStartupMessages(library(ggplot2))
  ink <- "#1c1c1a"; muted <- "#8a8984"; accent <- "#2a78d6"; accent2 <- "#b35c00"
  base_theme <- theme_minimal(base_size = 11) +
    theme(text = element_text(colour = ink), panel.grid.minor = element_blank(), plot.title.position = "plot",
          panel.grid.major.y = element_blank(), legend.position = "top",
          plot.background = element_rect(fill = "white", colour = NA))

  s <- r4n_read("r4_nulls_reference_summary.csv")
  for (list_name in c("hydra22", "hydra23")) {
    d <- s[s$list == list_name & s$scheme %in% c("uniform", "matched"), ]
    d$row <- factor(paste(d$pool, d$scheme),
                    levels = rev(c("reproducible_deg uniform", "reproducible_deg matched",
                                   "survival_fdr uniform", "survival_fdr matched")),
                    labels = rev(c("Reproducible DEG, uniform", "Reproducible DEG, matched",
                                   "Survival FDR, uniform", "Survival FDR, matched")))
    d$cell <- factor(d$cell, levels = c("E-MTAB-1980", "GSE29609_deposited", "GSE29609_reversed"),
                     labels = c("E-MTAB-1980", "GSE29609 as deposited", "GSE29609 sign-reversed"))
    d$metric <- factor(d$metric,
                       levels = c("direction_concordance", "nominal_support", "within_list_bh_support"),
                       labels = c("Same direction", "... and p < 0.05", "... and BH < 0.05"))
    p <- ggplot(d, aes(y = row)) +
      geom_linerange(aes(xmin = null_q025, xmax = null_q975, colour = "Null lists: 2.5-97.5%"), linewidth = 2.2) +
      geom_point(aes(x = null_median, colour = "Null lists: median"), shape = 124, size = 3.6) +
      geom_point(aes(x = observed, colour = "Observed list"), shape = 18, size = 3.4) +
      scale_colour_manual(NULL, values = c("Null lists: 2.5-97.5%" = "#c9c8c2",
                                           "Null lists: median" = ink, "Observed list" = accent),
        guide = guide_legend(override.aes = list(shape = c(NA, 124, 18), linewidth = c(2.2, 0, 0)))) +
      facet_grid(metric ~ cell) +
      scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
      labs(x = "Share of mapped genes", y = NULL,
           title = sprintf("Observed %s-gene list against 10,000 equal-sized lists",
                           sub("hydra", "", list_name)),
           subtitle = "Exploratory. Each share uses the list's own mapped denominator. Research use only.") +
      base_theme + theme(panel.spacing = unit(12, "pt"), strip.text.y = element_text(angle = 270))
    name <- if (list_name == "hydra22") "r4_nulls_figure_association.png" else
      "r4_nulls_figure_association_23gene.png"
    ggsave(file.path(DIRS$figures, name), p, width = 10, height = 6.2, dpi = 180, bg = "white")
  }

  if (file.exists(r4n_table("r4_nulls_panel_draws.csv"))) {
    draws <- r4n_read("r4_nulls_panel_draws.csv")
    random <- draws[draws$strategy == "random_panel", ]
    if (nrow(random) > 1L) {
      arms <- draws[draws$strategy %in% c("ridge_eligible", "ridge_all_qc"), ]
      arms$label <- ifelse(arms$strategy == "ridge_eligible", "Eligible (reproducible-DEG) ridge",
                           "All count-QC genes ridge")
      p <- ggplot(random, aes(mean_delta_c)) +
        geom_histogram(bins = 30, fill = "#c9c8c2", colour = "white", linewidth = 0.3) +
        geom_vline(data = arms, aes(xintercept = mean_delta_c, colour = label, linetype = label),
                   linewidth = 0.9) +
        scale_colour_manual(NULL, values = c("Eligible (reproducible-DEG) ridge" = accent,
                                             "All count-QC genes ridge" = accent2)) +
        scale_linetype_manual(NULL, values = c("Eligible (reproducible-DEG) ridge" = "solid",
                                               "All count-QC genes ridge" = "22")) +
        labs(x = "Mean held-out C minus clinical (10 repeats of 5-fold)", y = "Random panels",
             title = sprintf("%d random ridge panels of the eligible panel's size", nrow(random)),
             subtitle = "Exploratory. Training-only count-QC genes, same outer and inner folds. Research use only.") +
        base_theme + theme(panel.grid.major.y = element_line(colour = "#e6e5e0"))
      ggsave(file.path(DIRS$figures, "r4_nulls_figure_random_panels.png"), p, width = 8, height = 4.6,
             dpi = 180, bg = "white")
    }
  }
  invisible(NULL)
}
