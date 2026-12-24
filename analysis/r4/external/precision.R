# WP6 step 3: paired bootstrap precision of the CPTAC-3 locked-score comparison (171 patients,
# 30 deaths). Conditional on the locked TCGA fit.
source("analysis/r4/external/setup.R")
source("analysis/r4/external/cptac.R")
data <- r4x_cptac_data()

round3 <- r4x_paired_bootstrap(data, draws = 1000L, seed = transfer_seed)
published <- r4x_read(file.path(DIRS$tables, "r3_external_metrics.csv"))
published <- published[published$cell == "CPTAC-3|as_deposited|H0", ]
q <- apply(round3$draws, 2L, quantile, probs = c(0.025, 0.975))[, published$metric]
stopifnot(all(abs(round3$point[published$metric] - published$estimate) < 5e-10),
          all(abs(q[1L, ] - published$lower) < 5e-10), all(abs(q[2L, ] - published$upper) < 5e-10))

boot <- r4x_paired_bootstrap(data, draws = r4x_boot_draws, seed = r4x_seed + 1L)
# Monte Carlo error of each percentile endpoint from ten batches of 1,000 draws.
endpoint_se <- function(x, p) {
  batch <- vapply(split(x, rep(1:10, each = length(x) / 10)), quantile, numeric(1), probs = p, names = FALSE)
  sd(batch) / sqrt(10)
}
row <- function(metric, method, draws, x, lower, upper, mc_lower = NA_real_, mc_upper = NA_real_) {
  data.frame(cohort = "CPTAC-3", n = nrow(data), events = sum(data$os_event), comparable_pairs = boot$pairs,
             metric = metric, method = method, bootstrap_draws = draws,
             estimate = unname(boot$point[metric]), bootstrap_se = sd(x), lower = lower, upper = upper,
             width = upper - lower, mc_se_lower = mc_lower, mc_se_upper = mc_upper,
             fraction_draws_at_or_below_zero = if (metric == "delta_c") mean(x <= 0) else NA_real_)
}
rows <- list()
for (metric in c("clinical_c", "augmented_c", "delta_c")) {
  x <- boot$draws[, metric]
  b <- quantile(x, c(0.025, 0.975), names = FALSE)
  rows[[length(rows) + 1L]] <- row(metric, "percentile", r4x_boot_draws, x, b[1L], b[2L],
                                   endpoint_se(x, 0.025), endpoint_se(x, 0.975))
}
ci <- r4x_intervals(data, boot)
for (method in c("basic", "normal", "bca")) {
  rows[[length(rows) + 1L]] <- row("delta_c", method, r4x_boot_draws, boot$draws[, "delta_c"],
                                   ci$lower[ci$method == method], ci$upper[ci$method == method])
}
x <- round3$draws[, "delta_c"]
rows[[length(rows) + 1L]] <- row("delta_c", "percentile_round3_reproduced", 1000L, x,
                                 published$lower[published$metric == "delta_c"],
                                 published$upper[published$metric == "delta_c"])
out <- do.call(rbind, rows)
rownames(out) <- NULL
r4x_write(out, "cptac3_precision")

events <- data$os_event == 1
censor <- survfit(Surv(os_time, 1 - os_event) ~ 1, data = data)
description <- data.frame(
  cohort = "CPTAC-3", n = nrow(data), events = sum(events), event_fraction = mean(events),
  median_followup_days_reverse_km = unname(quantile(censor, 0.5)$quantile),
  max_time_days = max(data$os_time),
  score_pearson = cor(data$clinical_lp, data$augmented_lp),
  score_spearman = cor(data$clinical_lp, data$augmented_lp, method = "spearman"),
  clinical_lp_sd = sd(data$clinical_lp), augmented_lp_sd = sd(data$augmented_lp))
r4x_write(description, "cptac3_inputs")

r4x_finish("precision", c("analysis/r4/external/functions.R", "analysis/r4/external/precision.R",
                          "analysis/r4/external/cptac.R", "tmp/r3-external/cptac3/clinical_outcomes.csv",
                          "results/tables/r3_external_metrics.csv"),
           seeds = c(transfer_seed, r4x_seed + 1L))
