# Figures for Round 4 WP2, drawn from the aggregate tables only.
r4_figures <- function(table_dir, figure_dir) {
  read <- function(name) read.csv(file.path(table_dir, paste0("r4_metrics_", name, ".csv")), stringsAsFactors = FALSE)
  blue <- "#257de0"
  band <- "#257de033"
  ink <- "#191919"
  muted <- "#666666"
  grid_col <- "#e4e4e4"
  names_of <- c(clinical = "Clinical", de_only = "DE only", survival_only = "Survival only", hydra = "HYDRA",
                matched_control = "Matched control", ridge_eligible = "Ridge eligible")
  open <- function(name, width, height) {
    grDevices::png(file.path(figure_dir, paste0("r4_metrics_", name, ".png")), width = width, height = height,
                   res = 150)
    graphics::par(family = "sans", fg = muted, col.axis = muted, col.lab = ink, col.main = ink)
  }

  # 1. Three-year calibration curves with the distribution of predicted risk under each.
  curve <- read("calibration_curve")
  dist <- read("calibration_distribution")
  if (nrow(curve)) {
    open("calibration_3y", 1500, 1300)
    cells <- matrix(c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12), nrow = 4L, byrow = TRUE)
    graphics::layout(cells, heights = c(3, 1.1, 3, 1.1))
    limit <- ceiling(max(curve$upper, curve$predicted_risk) * 10) / 10
    top <- max(with(dist, mean_events_by_3y + mean_followed_beyond_3y + mean_censored_by_3y))
    strategies <- names(names_of)
    for (row in list(strategies[1:3], strategies[4:6])) {
      for (s in row) {
        d <- curve[curve$strategy == s, ]
        graphics::par(mar = c(1, 4, 2.5, 1))
        graphics::plot(NA, xlim = c(0, limit), ylim = c(0, limit), xaxt = "n", bty = "n", las = 1,
                       xlab = "", ylab = "Observed 3-year risk", main = names_of[[s]])
        graphics::abline(h = seq(0, limit, 0.2), v = seq(0, limit, 0.2), col = grid_col)
        graphics::abline(0, 1, col = muted, lty = 2)
        graphics::polygon(c(d$predicted_risk, rev(d$predicted_risk)), c(d$lower, rev(d$upper)), col = band,
                          border = NA)
        graphics::lines(d$predicted_risk, d$observed_risk, col = blue, lwd = 2.5)
      }
      for (s in row) {
        h <- dist[dist$strategy == s & dist$bin_low < limit, ]
        total <- h$mean_events_by_3y + h$mean_followed_beyond_3y + h$mean_censored_by_3y
        graphics::par(mar = c(4, 4, 0.2, 1))
        graphics::plot(NA, xlim = c(0, limit), ylim = c(0, top), bty = "n", las = 1, yaxt = "n",
                       xlab = "Predicted 3-year risk", ylab = "Patients")
        graphics::axis(2, at = c(0, 100 * floor(top / 100)), las = 1)
        graphics::rect(h$bin_low + 0.003, 0, h$bin_high - 0.003, total, col = "#c9c9c9", border = NA)
        graphics::rect(h$bin_low + 0.003, 0, h$bin_high - 0.003, h$mean_events_by_3y, col = ink, border = NA)
        if (s == strategies[1L]) {
          graphics::legend("topright", c("all patients", "died by 3 years"), fill = c("#c9c9c9", ink),
                           border = NA, bty = "n", cex = 0.85, text.col = muted)
        }
      }
    }
    grDevices::dev.off()
  }

  # 2. TCGA truncated Uno C and cumulative/dynamic AUC by horizon.
  summary <- read("tcga_summary")
  horizon_label <- c("1y" = "1 year", "3y" = "3 years", "5y" = "5 years")
  open("discrimination", 1500, 1000)
  graphics::par(mfrow = c(2L, 3L), mar = c(4, 8, 2.5, 1))
  rows <- rev(names(names_of))
  for (metric in c("uno_c", "auc")) {
    keep <- summary[summary$metric == metric, ]
    xlim <- range(keep$lower, keep$upper, na.rm = TRUE)
    for (h in names(horizon_label)) {
      d <- keep[keep$horizon == h, ]
      d <- d[match(rows, d$strategy), ]
      y <- seq_along(rows)
      graphics::plot(NA, xlim = xlim, ylim = c(0.5, length(rows) + 0.5), yaxt = "n", bty = "n",
                     xlab = if (metric == "uno_c") "Uno C (truncated)" else "Cumulative/dynamic AUC",
                     ylab = "", main = horizon_label[[h]])
      graphics::abline(v = pretty(xlim), col = grid_col)
      graphics::axis(2, at = y, labels = names_of[rows], las = 1, tick = FALSE)
      if (all(d$status != "available")) {
        graphics::text(mean(xlim), mean(y), paste("unavailable:", d$reason[1L]), col = muted)
      } else {
        graphics::segments(d$lower, y, d$upper, y, col = blue, lwd = 2)
        graphics::points(d$estimate, y, pch = 19, col = blue, cex = 1.3)
      }
    }
  }
  grDevices::dev.off()

  # 3. External cohorts: augmented minus clinical, every cell and horizon, unavailable cells labelled.
  external <- read("external")
  external <- external[external$metric %in% c("uno_c", "auc"), ]
  cells <- rev(unique(external$cell))
  pretty_cell <- gsub("\\|", "  ", sub("as_deposited", "deposited", cells))
  open("external_delta", 1800, 1400)
  graphics::par(mfrow = c(2L, 3L), mar = c(4, 14, 2.5, 1))
  for (metric in c("uno_c", "auc")) {
    keep <- external[external$metric == metric, ]
    xlim <- range(keep$delta_lower, keep$delta_upper, 0, na.rm = TRUE)
    for (h in names(horizon_label)) {
      d <- keep[keep$horizon == h, ]
      d <- d[match(cells, d$cell), ]
      y <- seq_along(cells)
      graphics::plot(NA, xlim = xlim, ylim = c(0.5, length(cells) + 0.5), yaxt = "n", bty = "n",
                     xlab = paste(if (metric == "uno_c") "Change in Uno C" else "Change in AUC",
                                  "(augmented - clinical)"), ylab = "", main = horizon_label[[h]])
      graphics::abline(v = pretty(xlim), col = grid_col)
      graphics::abline(v = 0, col = muted, lty = 2)
      graphics::axis(2, at = y, labels = pretty_cell, las = 1, tick = FALSE, cex.axis = 0.85)
      ok <- d$status == "available"
      graphics::segments(d$delta_lower[ok], y[ok], d$delta_upper[ok], y[ok], col = blue, lwd = 2)
      graphics::points(d$delta[ok], y[ok], pch = 19, col = blue, cex = 1.2)
      if (any(!ok)) graphics::text(mean(xlim), y[!ok], "unavailable", col = muted, cex = 0.8)
    }
  }
  grDevices::dev.off()
  invisible(TRUE)
}
