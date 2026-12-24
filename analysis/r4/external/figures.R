# WP6 step 6: figures drawn from the tracked aggregate tables only.
#   Rscript analysis/r4/external/figures.R
source("analysis/r4/external/setup.R")
suppressPackageStartupMessages(library(ggplot2))

ink <- "#191919"
muted <- "#666666"
grid <- "#e7e7e7"
blue <- "#257de0"
base <- theme_minimal(base_size = 10) +
  theme(text = element_text(colour = ink), axis.text = element_text(colour = muted),
        axis.title = element_text(colour = muted), plot.subtitle = element_text(colour = muted),
        plot.caption = element_text(colour = muted, hjust = 0), plot.title.position = "plot",
        plot.caption.position = "plot", panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = grid, linewidth = 0.3),
        strip.text = element_text(colour = ink, face = "bold", hjust = 0),
        plot.background = element_rect(fill = "white", colour = NA))
save <- function(plot, name, width, height) {
  ggsave(file.path(DIRS$figures, paste0("r4_external_", name, ".png")), plot, width = width,
         height = height, dpi = 200, bg = "white")
}

# ---- simulation: probability of excluding zero, and coverage, by sample size -------------------------
power <- r4x_read(r4x_table("simulation_power"))
stopifnot(all(c("scenario_delta_c", "n", "prob_excludes_zero", "coverage") %in% names(power)))
panels <- c("Probability that the 95% interval excludes zero", "Coverage of the true value (nominal 0.95)")
long <- rbind(
  data.frame(power[c("scenario_delta_c", "n")], value = power$prob_excludes_zero, panel = panels[1L]),
  data.frame(power[c("scenario_delta_c", "n")], value = power$coverage, panel = panels[2L]))
long$panel <- factor(long$panel, levels = panels)
labels <- sprintf("true %s", format(r4x_sim_deltas, trim = TRUE, drop0trailing = TRUE, scientific = FALSE))
long$scenario <- factor(long$scenario_delta_c, levels = r4x_sim_deltas, labels = labels)
ramp <- setNames(c("#84b9f3", "#338ced", "#1b64be", "#0e3d7e"), labels)
reference <- data.frame(panel = factor(panels[2L], levels = panels), value = 0.95)
p <- ggplot(long, aes(n, value, colour = scenario, group = scenario)) +
  geom_hline(data = reference, aes(yintercept = value), colour = "#c2c2c2", linewidth = 0.5,
             linetype = "dashed") +
  geom_blank(data = data.frame(panel = factor(panels[2L], levels = panels), value = c(0.90, 1)),
             aes(y = value), inherit.aes = FALSE) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.4) +
  facet_wrap(~panel, ncol = 2, scales = "free_y") +
  scale_x_log10(breaks = r4x_sim_sizes, labels = r4x_sim_sizes) +
  scale_colour_manual(values = ramp, name = "Scenario delta C") +
  labs(x = "Patients (log scale; event fraction held at 30/171)", y = NULL,
       title = "Simulated precision of a CPTAC-3-like paired comparison",
       subtitle = "Scenarios set before simulation, not estimates of the effect. 2,000 cohorts per point.",
       caption = paste("Locked scoring rules; scores and censoring modelled on CPTAC-3 (171 patients, 30 deaths).",
                       "Monte Carlo SE of a coverage point is about 0.005.", sep = "\n")) +
  base + theme(legend.position = "bottom")
save(p, "simulation", 8.4, 4.2)

# ---- forest: augmented minus clinical for the 14 Round 3 cells and the Round 4 cohort ----------------
cells <- r4x_read(r4x_table("reconciliation"))
cells <- cells[cells$metric == "delta_c", ]
stopifnot(nrow(cells) == 14L)
reca <- r4x_read(r4x_table("recaeu_metrics"))
reca <- reca[reca$metric == "delta_c", ]
round3 <- "Round 3: the 14 transfer cells (reconciled)"
round4 <- "Round 4 addition, not among the 14"
# Display order: cohort, then orientation, then variant.
cells <- cells[order(match(cells$cohort, c("CPTAC-3", "E-MTAB-1980", "Dartmouth", "GSE29609")),
                     cells$orientation, cells$cell, method = "radix"), ]
# Dartmouth cells carry their T-category rule (D1 or D2) as a fourth part of the cell id.
variant <- vapply(strsplit(cells$cell, "|", fixed = TRUE), function(x) paste(x[-(1:2)], collapse = " "),
                  character(1))
orientation <- ifelse(cells$cohort != "GSE29609", "",
                      ifelse(cells$orientation == "flipped", "sign-reversed, ", "as deposited, "))
rows <- data.frame(group = round3, label = sprintf("%s: %s%s", cells$cohort, orientation, variant),
                   n = cells$n, events = cells$events, estimate = cells$r4_estimate, lower = cells$r4_lower,
                   upper = cells$r4_upper)
rows <- rbind(rows, data.frame(
  group = round4,
  label = paste0("RECA-EU: ", ifelse(reca$analysis == "primary_pathologic_T", "primary (specimen T)",
                                     "sensitivity (donor T)")),
  n = reca$n, events = reca$deaths, estimate = reca$estimate, lower = reca$lower, upper = reca$upper))
rows$label <- sprintf("%s  (n=%d, %d deaths)", rows$label, rows$n, rows$events)
stopifnot(!anyDuplicated(rows$label))
rows$label <- factor(rows$label, levels = rev(rows$label))
rows$group <- factor(rows$group, levels = unique(rows$group))
f <- ggplot(rows, aes(estimate, label)) +
  geom_vline(xintercept = 0, colour = "#c2c2c2", linewidth = 0.6) +
  geom_segment(aes(x = lower, xend = upper, yend = label), colour = blue, linewidth = 0.8) +
  geom_point(colour = blue, size = 2.4) +
  facet_wrap(~group, ncol = 1, scales = "free_y", space = "free_y") +
  labs(x = "Harrell C, augmented minus clinical (95% percentile bootstrap interval)", y = NULL,
       title = "External transfer of the locked models",
       subtitle = "Positive values favour the clinical plus expression model. Intervals are unadjusted.",
       caption = "Sign-reversed GSE29609 rows are a sensitivity display; orientation is not chosen by survival.") +
  base + theme(panel.grid.major.y = element_blank())
save(f, "forest", 8.4, 5.6)

r4x_finish("figures", c("analysis/r4/external/figures.R", r4x_table("simulation_power"),
                        r4x_table("reconciliation"), r4x_table("recaeu_metrics")))
