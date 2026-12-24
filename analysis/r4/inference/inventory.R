# Round 4 WP7: builds the inventory, Holm families, summary, claim dependence and coverage tables.
# Sourced by run.R after the tests; uses tests, read_table, used, table_dir, draws_n.

write_out <- function(data, name) {
  for (column in names(data)) if (is.double(data[[column]])) data[[column]] <- signif(data[[column]], 10)
  rownames(data) <- NULL
  write_csv_atomic(data, file.path(table_dir, paste0("r4_inference_", name, ".csv")))
}

history <- c(
  "TCGA-KIRC" = "previously inspected (discovery and internal evaluation)",
  "GSE29609" = "previously inspected; sign orientation inferred",
  "E-MTAB-1980" = "previously inspected",
  "CPTAC-3" = "untouched at the Round 3 lock (event count seen in metadata); inspected since",
  "Dartmouth" = "outcomes unused before Round 3; contract deviations, event definition unverified; inspected since",
  "RECA-EU" = "untouched at the Round 4 contract freeze; inspected since; may share patients with GSE40435",
  "simulation" = "not patient data (CPTAC-3 score distribution and censoring)")

items <- list()
item_row <- function(id, source, cohort, endpoint = "OS", model = "", variant = "", horizon = "", estimand,
                     estimate = NA_real_, type = "none", low = NA_real_, high = NA_real_, kind = "contrast",
                     family = "", raw_p = NA_real_, reason = "", status = "exploratory", note = "") {
  test <- tests[[id]]
  if (!is.null(test)) raw_p <- test$raw_p
  if (is.na(raw_p) && !nzchar(reason)) stop("No p-value and no reason for ", id)
  if (nzchar(family) && is.na(raw_p)) stop("A family member without a p-value: ", id)
  if (!is.null(items[[id]])) stop("Duplicate inventory id: ", id)
  items[[id]] <<- data.frame(
    id = id, source_table = paste0(source, ".csv"), kind = kind, cohort = cohort, endpoint = endpoint,
    model = model, variant = variant, horizon = as.character(horizon), estimand = estimand, estimate = estimate,
    uncertainty_type = type, interval_low = low, interval_high = high, raw_p = raw_p, holm_p = NA_real_,
    test_method = if (!is.null(test)) test$method else if (is.na(raw_p)) "" else "stored by source package",
    test_draws = if (!is.null(test)) test$draws else NA_integer_,
    inspection_history = unname(history[cohort]), family = family,
    status = status, no_test_reason = if (is.na(raw_p)) reason else "", note = note, stringsAsFactors = FALSE)
}
level_reason <- "level of one model, not a contrast; no null value is pre-specified"
coverage <- list()
cover <- function(table, rows, inventoried, treatment) {
  coverage[[table]] <<- data.frame(source_table = paste0(table, ".csv"), source_rows = rows,
                                   inventory_entries = inventoried, treatment = treatment)
}
entries_of <- function(table) sum(vapply(items, function(x) x$source_table == paste0(table, ".csv"), logical(1)))

# ---- Round 3 external ----------------------------------------------------------------------------------
cboot <- "conditional bootstrap"
for (k in seq_len(nrow(r3m))) {
  r <- r3m[k, ]
  is_delta <- r$metric == "delta_c"
  primary <- r$cell == "CPTAC-3|as_deposited|H0"
  item_row(paste("r3_external", r$cell, r$metric, sep = ":"), "r3_external_metrics", r$cohort,
           model = if (is_delta) "augmented minus clinical" else sub("_c$", "", r$metric),
           variant = paste(r$orientation, r$variant, r$analysis_label),
           estimand = if (is_delta) "change in Harrell C" else "Harrell C", estimate = r$estimate, type = cboot,
           low = r$lower, high = r$upper, kind = if (is_delta) "contrast" else "level",
           family = if (is_delta) "external14" else "", reason = if (is_delta) "" else level_reason,
           status = if (primary && is_delta) "pre-registered Round 3 primary; Holm here is retrospective"
                    else "exploratory")
}
cover("r3_external_metrics", nrow(r3m), entries_of("r3_external_metrics"), "all rows")

orientation <- read_table("r3_external_orientation")
for (k in which(is.finite(orientation$lower))) {
  r <- orientation[k, ]
  item_row(paste("r3_orientation", r$item, sep = ":"), "r3_external_orientation", "GSE29609", endpoint = "none",
           estimand = "across-gene Spearman correlation (orientation diagnostic)", estimate = r$estimate,
           type = cboot, low = r$lower, high = r$upper, kind = "descriptive",
           reason = "pre-registered sign rule diagnostic, not a hypothesis test")
}
cover("r3_external_orientation", nrow(orientation), entries_of("r3_external_orientation"),
      "rows with an interval; the others are point diagnostics or decisions")

# ---- Round 3 baselines ---------------------------------------------------------------------------------
bp <- read_table("r3_baselines_paired")
for (k in seq_len(nrow(bp))) {
  r <- bp[k, ]
  layer <- if (startsWith(r$comparison, "stored")) "stored arm minus baseline" else "expression increment over baseline"
  identical_arms <- r$comparator == "clinical_full" && r$reference == "stored_clinical"
  reason <- if (identical_arms) "identical predictions by construction (refit reproduces the stored arm)" else
    "Round 3 baseline contrast: not a Holm family named by the specification; baseline predictions were not saved"
  for (metric in c("c", "brier3")) {
    column <- paste0("delta_", metric)
    item_row(paste("r3_baselines", r$comparator, r$reference, column, sep = ":"), "r3_baselines_paired",
             "TCGA-KIRC", model = paste(r$comparator, "minus", r$reference), variant = layer,
             horizon = if (metric == "brier3") "3y" else "all",
             estimand = if (metric == "c") "change in Harrell C" else "change in 3-year IPCW Brier",
             estimate = r[[column]], type = cboot, low = r[[paste0(column, "_ci_low")]],
             high = r[[paste0(column, "_ci_high")]], reason = reason)
  }
}
cover("r3_baselines_paired", nrow(bp), entries_of("r3_baselines_paired"), "delta C and delta Brier of every row")
bs <- read_table("r3_baselines_summary")
for (k in seq_len(nrow(bs))) {
  r <- bs[k, ]
  for (metric in c("c", "brier3")) {
    item_row(paste("r3_baselines_level", r$arm, metric, sep = ":"), "r3_baselines_summary", "TCGA-KIRC",
             model = r$arm, horizon = if (metric == "brier3") "3y" else "all",
             estimand = if (metric == "c") "Harrell C" else "3-year IPCW Brier", estimate = r[[paste0("mean_", metric)]],
             type = cboot, low = r[[paste0(metric, "_ci_low")]], high = r[[paste0(metric, "_ci_high")]],
             kind = "level", reason = level_reason)
  }
}
cover("r3_baselines_summary", nrow(bs), entries_of("r3_baselines_summary"), "C and Brier of every arm")

# ---- full refits ---------------------------------------------------------------------------------------
refit_type <- function(x) {
  c(none = "none", location_shifted_bootstrap_percentile = "location-shifted bootstrap",
    oob_percentile_sensitivity_range_not_ci = "sensitivity range")[[x]]
}
refit_rows <- function(table, data, superseded) {
  for (k in seq_len(nrow(data))) {
    r <- data[k, ]
    tested <- !superseded && r$estimator %in% refit_estimators
    reason <- if (superseded) "superseded by the 500-draw extension of the same draws" else switch(r$estimator,
      apparent = "apparent performance; no uncertainty", oob_mean = "sensitivity range, not a confidence interval", "")
    item_row(paste(if (superseded) "r3_full_refit" else "r4_refit", r$contrast, r$metric, r$estimator, sep = ":"),
             table, "TCGA-KIRC", model = sub("_minus_", " minus ", r$contrast), variant = r$estimator,
             horizon = if (r$metric == "brier3") "3y" else "all",
             estimand = if (r$metric == "c") "change in Harrell C" else "change in 3-year IPCW Brier",
             estimate = r$estimate, type = refit_type(r$interval_type), low = r$interval_low, high = r$interval_high,
             kind = if (superseded) "superseded" else if (tested) "contrast" else "descriptive",
             family = if (tested) "refit" else "", reason = reason)
  }
}
old_refit <- read_table("r3_full_refit_summary")
refit_rows("r3_full_refit_summary", old_refit, TRUE)
refit_rows("r4_refit_summary", refit, FALSE)
cover("r3_full_refit_summary", nrow(old_refit), entries_of("r3_full_refit_summary"), "all rows, marked superseded")
cover("r4_refit_summary", nrow(refit), entries_of("r4_refit_summary"), "all rows")
stability <- read_table("r4_refit_stability")
final <- stability[stability$draws == max(stability$draws), ]
for (k in seq_len(nrow(final))) {
  r <- final[k, ]
  item_row(paste("r4_refit_stability", r$diagnostic, sep = ":"), "r4_refit_stability", "TCGA-KIRC",
           model = "HYDRA selection", estimand = r$diagnostic, estimate = r$value,
           type = "none", kind = "descriptive",
           reason = "selection stability diagnostic (Monte Carlo SE only); no error guarantee")
}
cover("r4_refit_stability", nrow(stability), entries_of("r4_refit_stability"),
      "500-draw rows; earlier prefixes are convergence diagnostics")

# ---- WP1 nulls -----------------------------------------------------------------------------------------
ref <- read_table("r4_nulls_reference_summary")
for (k in seq_len(nrow(ref))) {
  r <- ref[k, ]
  cohort <- if (grepl("GSE29609", r$cell)) "GSE29609" else "E-MTAB-1980"
  tested <- r$role %in% c("primary", "secondary")
  item_row(paste("r4_nulls_list", r$list, r$pool, r$scheme, r$cell, r$metric, sep = ":"),
           "r4_nulls_reference_summary", cohort, model = r$list, variant = paste(r$pool, r$scheme, r$cell, r$role),
           estimand = paste(r$metric, "of the observed list against random lists"), estimate = r$observed,
           type = "permutation", low = r$null_q025, high = r$null_q975,
           kind = if (tested) "contrast" else "descriptive",
           family = if (tested) paste0("nulls_lists_", sub("hydra", "", r$list)) else "",
           raw_p = if (tested) r$p_upper else NA_real_,
           reason = if (tested) "" else "descriptive sensitivity scheme, outside every family",
           note = "interval is the 2.5-97.5% range of the null lists; p is plus-one upper tail")
}
cover("r4_nulls_reference_summary", nrow(ref), entries_of("r4_nulls_reference_summary"), "all rows")
panel <- read_table("r4_nulls_panel_summary")
for (k in seq_len(nrow(panel))) {
  r <- panel[k, ]
  item_row(paste("r4_nulls_panel", r$arm, r$metric, sep = ":"), "r4_nulls_panel_summary", "TCGA-KIRC",
           model = paste(r$arm, "against random panels"), variant = r$role,
           horizon = if (grepl("brier", r$metric)) "3y" else "all", estimand = r$metric, estimate = r$observed,
           type = "permutation", low = r$null_q025, high = r$null_q975, family = "nulls_random_panels",
           raw_p = r$p_better_tail, note = "interval is the 2.5-97.5% range of 100 random panels; p is plus-one better tail")
}
cover("r4_nulls_panel_summary", nrow(panel), entries_of("r4_nulls_panel_summary"), "all rows")
for (k in seq_len(nrow(panel_paired))) {
  r <- panel_paired[k, ]
  item_row(paste("r4_nulls_panel_paired", r$contrast, sep = ":"), "r4_nulls_panel_paired_bootstrap", "TCGA-KIRC",
           model = r$contrast, estimand = "change in Harrell C", estimate = r$delta_c, type = cboot, low = r$ci_low,
           high = r$ci_high, family = "nulls_panel_paired")
}
cover("r4_nulls_panel_paired_bootstrap", nrow(panel_paired), entries_of("r4_nulls_panel_paired_bootstrap"), "all rows")
correlation <- read_table("r4_nulls_gene_correlation")
for (k in seq_len(nrow(correlation))) {
  r <- correlation[k, ]
  item_row(paste("r4_nulls_correlation", r$list, r$pool, r$scheme, r$measure, sep = ":"), "r4_nulls_gene_correlation",
           "TCGA-KIRC", endpoint = "none", model = r$list, variant = paste(r$pool, r$scheme), estimand = r$measure,
           estimate = r$observed, type = "permutation", low = r$null_q025, high = r$null_q975, kind = "descriptive",
           reason = "residual gene correlation diagnostic")
}
cover("r4_nulls_gene_correlation", nrow(correlation), entries_of("r4_nulls_gene_correlation"), "all rows")

# ---- WP2 metrics ---------------------------------------------------------------------------------------
for (k in seq_len(nrow(tcga))) {
  r <- tcga[k, ]
  estimand <- paste(r$metric, "level")
  item_row(paste("r4_metrics_tcga_level", r$strategy, r$metric, r$horizon, sep = ":"), "r4_metrics_tcga_summary",
           "TCGA-KIRC", model = r$strategy, horizon = r$horizon, estimand = estimand, estimate = r$estimate, type = cboot,
           low = r$lower, high = r$upper, kind = "level", reason = level_reason)
  if (r$strategy == "clinical") next
  tested <- r$metric %in% c("uno_c", "auc")
  reason <- if (tested) "" else if (startsWith(r$metric, "within")) "within-fold sensitivity" else
    "repeats the stage-31 Harrell C contrast (outside Rounds 3-4 new metrics; WP3 full_cohort covers HYDRA and ridge)"
  item_row(paste("r4_metrics_tcga", r$strategy, r$metric, r$horizon, sep = ":"), "r4_metrics_tcga_summary",
           "TCGA-KIRC", model = paste(r$strategy, "minus clinical"), horizon = r$horizon,
           estimand = paste("change in", r$metric), estimate = r$delta_vs_clinical, type = cboot, low = r$delta_lower,
           high = r$delta_upper, kind = if (tested) "contrast" else "descriptive",
           family = if (tested) "metrics_tcga" else "", reason = reason)
}
cover("r4_metrics_tcga_summary", nrow(tcga), entries_of("r4_metrics_tcga_summary"), "level and change of every row")
for (k in seq_len(nrow(ext))) {
  r <- ext[k, ]
  key <- paste(r$cell, r$metric, r$horizon, sep = ":")
  available <- r$status == "available"
  if (available) {
    for (arm in c("clinical", "augmented")) {
      item_row(paste("r4_metrics_external_level", key, arm, sep = ":"), "r4_metrics_external", r$cohort, model = arm,
               variant = paste(r$orientation, r$variant), horizon = r$horizon, estimand = paste(r$metric, "level"),
               estimate = r[[arm]], type = cboot, low = r[[paste0(arm, "_lower")]], high = r[[paste0(arm, "_upper")]],
               kind = "level", reason = level_reason)
    }
  }
  tested <- available && r$metric %in% c("uno_c", "auc")
  family <- ""
  if (tested) family <- c("E-MTAB-1980" = "metrics_external_emtab1980", "CPTAC-3" = "metrics_external_cptac3",
                          "Dartmouth" = "metrics_external_dartmouth")[[r$cohort]]
  reason <- if (tested) "" else if (!available) paste("unavailable:", r$reason) else
    "same Harrell C contrast as external14; not tested twice"
  item_row(paste("r4_metrics_external", key, sep = ":"), "r4_metrics_external", r$cohort,
           model = "augmented minus clinical", variant = paste(r$orientation, r$variant), horizon = r$horizon,
           estimand = paste("change in", r$metric), estimate = r$delta, type = if (available) cboot else "none",
           low = r$delta_lower, high = r$delta_upper,
           kind = if (tested) "contrast" else if (available) "duplicate" else "unavailable", family = family,
           reason = reason)
}
cover("r4_metrics_external", nrow(ext), entries_of("r4_metrics_external"), "all rows, including suppressed ones")
slopes <- read_table("r4_metrics_slopes")
for (k in seq_len(nrow(slopes))) {
  r <- slopes[k, ]
  item_row(paste("r4_metrics_slope", r$cell, r$model, sep = ":"), "r4_metrics_slopes", r$cohort, model = r$model,
           variant = r$cell, estimand = r$slope_type, estimate = r$estimate, type = cboot, low = r$lower,
           high = r$upper, kind = "descriptive", reason = "calibration diagnostic; no test of slope = 1 pre-specified")
}
cover("r4_metrics_slopes", nrow(slopes), entries_of("r4_metrics_slopes"), "all rows")
curve <- read_table("r4_metrics_calibration_curve")
for (s in unique(curve$strategy)) {
  item_row(paste("r4_metrics_curve", s, sep = ":"), "r4_metrics_calibration_curve", "TCGA-KIRC", model = s,
           horizon = "3y", estimand = "smooth calibration curve (101 grid points, pointwise band)", type = cboot,
           kind = "descriptive", reason = "calibration curve; pointwise band, no test")
}
cover("r4_metrics_calibration_curve", nrow(curve), entries_of("r4_metrics_calibration_curve"),
      "one entry per curve, covering all grid points")

# ---- WP3 endpoints -------------------------------------------------------------------------------------
wp3_family <- function(r) paste0("endpoints_", if (r$analysis == "endpoints") r$endpoint else paste0(r$analysis, "_os"))
for (k in seq_len(nrow(paired))) {
  r <- paired[k, ]
  curated <- r$analysis == "full_cohort_curated_os_times"
  metrics <- "delta_c"
  if (r$endpoint == "os") metrics <- c(metrics, "delta_brier3")
  for (metric in metrics) {
    tested <- r$status == "ok" && !curated
    reason <- if (tested) "" else if (curated) "sensitivity of the full-cohort contrasts to curated OS times" else r$reason
    low <- r[[paste0(metric, "_ci_low")]]
    item_row(wp3_id(r, metric), "r4_endpoints_paired", "TCGA-KIRC", endpoint = toupper(r$endpoint),
             model = paste(r$comparator, "minus", r$reference),
             variant = paste(r$analysis, r$comparison_type, r$comparator_source, "vs", r$reference_source),
             horizon = if (metric == "delta_brier3") "3y" else "all",
             estimand = if (metric == "delta_c") "change in Harrell C" else "change in 3-year IPCW Brier",
             estimate = r[[metric]], type = if (r$status == "ok") cboot else "none", low = low,
             high = r[[paste0(metric, "_ci_high")]],
             kind = if (tested) "contrast" else if (curated) "descriptive" else "unavailable",
             family = if (tested) wp3_family(r) else "", reason = reason)
  }
}
cover("r4_endpoints_paired", nrow(paired), entries_of("r4_endpoints_paired"),
      "delta C of every row and delta Brier of OS rows")
em <- read_table("r4_endpoints_metrics")
for (k in seq_len(nrow(em))) {
  r <- em[k, ]
  ok <- r$status == "ok"
  metrics <- "c"
  if (r$endpoint == "os") metrics <- c(metrics, "brier3")
  for (metric in metrics) {
    item_row(paste("r4_endpoints_level", r$analysis, r$endpoint, r$score_source, r$arm, metric, sep = ":"),
             "r4_endpoints_metrics", "TCGA-KIRC", endpoint = toupper(r$endpoint), model = r$arm,
             variant = paste(r$analysis, r$score_source), horizon = if (metric == "brier3") "3y" else "all",
             estimand = if (metric == "c") "Harrell C" else "3-year IPCW Brier",
             estimate = r[[paste0("mean_", metric)]], type = if (ok) cboot else "none",
             low = r[[paste0(metric, "_ci_low")]], high = r[[paste0(metric, "_ci_high")]],
             kind = if (ok) "level" else "unavailable", reason = if (ok) level_reason else r$reason)
  }
}
cover("r4_endpoints_metrics", nrow(em), entries_of("r4_endpoints_metrics"), "all rows")
cif <- read_table("r4_endpoints_cumulative_incidence")
for (k in seq_len(nrow(cif))) {
  r <- cif[k, ]
  item_row(paste("r4_endpoints_cif", r$cohort, r$endpoint, r$group, r$cause, r$horizon_days, sep = ":"),
           "r4_endpoints_cumulative_incidence", "TCGA-KIRC", endpoint = toupper(r$endpoint), model = r$group,
           variant = paste(r$cohort, r$cause), horizon = r$horizon_days, estimand = "cumulative incidence",
           estimate = r$cumulative_incidence,
           type = if (r$status == "ok") "analytic (Aalen-Johansen)" else "none", low = r$ci_low, high = r$ci_high,
           kind = "descriptive",
           reason = if (r$status == "ok") "descriptive incidence; no group comparison was tested" else r$status)
}
cover("r4_endpoints_cumulative_incidence", nrow(cif), entries_of("r4_endpoints_cumulative_incidence"), "all rows")

# ---- WP6 external --------------------------------------------------------------------------------------
precision <- read_table("r4_external_cptac3_precision")
for (k in seq_len(nrow(precision))) {
  r <- precision[k, ]
  is_delta <- r$metric == "delta_c"
  item_row(paste("r4_external_precision", r$metric, r$method, sep = ":"), "r4_external_cptac3_precision", "CPTAC-3",
           model = if (is_delta) "augmented minus clinical" else sub("_c$", "", r$metric), variant = r$method,
           estimand = if (is_delta) "change in Harrell C" else "Harrell C", estimate = r$estimate, type = cboot,
           low = r$lower, high = r$upper, kind = if (is_delta) "duplicate" else "level",
           reason = if (is_delta) "same contrast as the CPTAC-3 H0 cell of external14 (alternative interval)" else
             level_reason)
}
cover("r4_external_cptac3_precision", nrow(precision), entries_of("r4_external_cptac3_precision"), "all rows")
reca <- read_table("r4_external_recaeu_metrics")
for (k in seq_len(nrow(reca))) {
  r <- reca[k, ]
  is_delta <- r$metric == "delta_c"
  primary <- r$analysis == "primary_pathologic_T"
  item_row(paste("r4_external_recaeu", r$analysis, r$metric, sep = ":"), "r4_external_recaeu_metrics", "RECA-EU",
           model = if (is_delta) "augmented minus clinical" else sub("_c$", "", r$metric), variant = r$analysis,
           estimand = if (is_delta) "change in Harrell C" else "Harrell C", estimate = r$estimate, type = cboot,
           low = r$lower, high = r$upper, kind = if (!is_delta) "level" else if (primary) "contrast" else "descriptive",
           family = if (is_delta && primary) "recaeu_single" else "",
           raw_p = if (is_delta) r$p_null_centred else NA_real_, reason = if (is_delta) "" else level_reason,
           status = if (is_delta && primary) "exploratory; frozen contract, evaluated once" else "exploratory",
           note = if (is_delta && !primary) "sensitivity; raw p stored by WP6, in no family" else "")
}
cover("r4_external_recaeu_metrics", nrow(reca), entries_of("r4_external_recaeu_metrics"), "all rows")
funnel <- read_table("r4_external_gse29609_funnel_comparisons")
for (k in seq_len(nrow(funnel))) {
  r <- funnel[k, ]
  item_row(paste("r4_external_funnel", r$orientation, r$comparison, sep = ":"),
           "r4_external_gse29609_funnel_comparisons", "GSE29609", model = r$comparison, variant = r$orientation,
           estimand = "difference in directional agreement rate", estimate = r$difference,
           type = if (is.finite(r$lower)) "conditional bootstrap" else "none", low = r$lower, high = r$upper,
           kind = "descriptive", reason = "descriptive funnel comparison (gene bootstrap where given); no test")
}
cover("r4_external_gse29609_funnel_comparisons", nrow(funnel),
      entries_of("r4_external_gse29609_funnel_comparisons"), "all rows")
power <- read_table("r4_external_simulation_power")
for (k in seq_len(nrow(power))) {
  r <- power[k, ]
  item_row(paste("r4_external_simulation", r$scenario_delta_c, r$n, sep = ":"), "r4_external_simulation_power",
           "simulation", model = paste("true delta C", r$scenario_delta_c), variant = paste("n", r$n),
           estimand = "probability that the 95% interval excludes zero", estimate = r$prob_excludes_zero,
           type = "simulation", low = r$prob_excludes_zero - 1.96 * r$prob_excludes_zero_mc_se,
           high = r$prob_excludes_zero + 1.96 * r$prob_excludes_zero_mc_se, kind = "descriptive",
           reason = "design simulation; interval is Monte Carlo error only")
}
cover("r4_external_simulation_power", nrow(power), entries_of("r4_external_simulation_power"), "all rows")

# ---- WP5 reordering ------------------------------------------------------------------------------------
perm <- read_table("r4_reordering_permutation")
for (k in seq_len(nrow(perm))) {
  r <- perm[k, ]
  item_row(paste("r4_reordering_permutation", r$arm, r$statistic, sep = ":"), "r4_reordering_permutation",
           "TCGA-KIRC", model = paste(r$arm, "against clinical"), estimand = r$statistic, estimate = r$observed,
           type = "permutation", low = r$reference_q025, high = r$reference_q975, kind = "descriptive",
           reason = "specification: permutation reference is descriptive (dependent pairs and fits)")
}
cover("r4_reordering_permutation", nrow(perm), entries_of("r4_reordering_permutation"), "all rows")
dist <- read_table("r4_reordering_distribution")
for (k in seq_len(nrow(dist))) {
  r <- dist[k, ]
  item_row(paste("r4_reordering_distribution", r$arm, r$bin, sep = ":"), "r4_reordering_distribution", "TCGA-KIRC",
           model = paste(r$arm, "against clinical"), variant = r$bin, estimand = "fraction of pairs in bin",
           estimate = r$observed_fraction, type = "permutation", low = r$reference_q025, high = r$reference_q975,
           kind = "descriptive", reason = "specification: permutation reference is descriptive")
}
cover("r4_reordering_distribution", nrow(dist), entries_of("r4_reordering_distribution"), "all rows")

# ---- tables with no reported inferential cell ----------------------------------------------------------
no_cell <- c(
  r3_baselines_availability = "field availability counts",
  r3_baselines_consistency = "reproduction checks",
  r3_baselines_fold_audit = "fit audit",
  r3_baselines_models = "model definitions",
  r3_baselines_provenance = "provenance",
  r3_baselines_published_scores = "score availability",
  r3_baselines_repeat_metrics = "per-repeat values summarised in r3_baselines_summary",
  r3_external_cptac3_flow = "sample flow",
  r3_external_dartmouth_flow = "sample flow",
  r3_external_flow = "sample flow and score hashes",
  r3_external_gse29609_channels = "file-level channel diagnostics",
  r3_external_harmonization_diagnostics = "distribution diagnostics without uncertainty",
  r3_external_r2_replication_check = "reproduction check",
  r3_external_search_log = "accession search log",
  r3_external_variants = "variant definitions",
  r3_full_refit_arms = "arm means without uncertainty",
  r3_full_refit_draws = "per-draw values",
  r3_full_refit_selection = "selection counts without uncertainty",
  r4_endpoints_consistency = "reproduction checks",
  r4_endpoints_definitions = "endpoint definitions",
  r4_endpoints_flow = "patient flow",
  r4_endpoints_fold_audit = "fit audit",
  r4_endpoints_hydra_selection = "selection counts",
  r4_endpoints_missingness = "missingness counts",
  r4_endpoints_os_reconciliation = "data reconciliation",
  r4_endpoints_provenance = "provenance",
  r4_endpoints_repeat_metrics = "per-repeat values summarised in r4_endpoints_metrics",
  r4_endpoints_runtime = "runtime",
  r4_endpoints_source = "source record",
  r4_endpoints_status_crosstab = "counts",
  r4_external_cptac3_inputs = "cohort description",
  r4_external_gse29609_direction_counts = "direction counts without uncertainty",
  r4_external_gse29609_genes = "gene-level family, counted in r4_inference_fdr_families",
  r4_external_gse29609_heterogeneity = "gene-level family, counted in r4_inference_fdr_families",
  r4_external_gse29609_reproduction_checks = "reproduction checks",
  r4_external_provenance = "provenance",
  r4_external_recaeu_flow = "sample flow",
  r4_external_reconciliation = "reproduction of the r3_external_metrics cells",
  r4_external_reconciliation_summary = "reproduction summary",
  r4_external_runtime = "runtime",
  r4_external_search_log = "accession search log",
  r4_external_simulation_assumptions = "assumptions",
  r4_external_simulation_calibration = "simulation calibration",
  r4_metrics_calibration_distribution = "predicted-risk distribution counts",
  r4_metrics_provenance = "provenance",
  r4_metrics_reproduction = "reproduction checks",
  r4_metrics_support = "risk sets and weights",
  r4_metrics_tcga_repeat = "per-repeat values summarised in r4_metrics_tcga_summary",
  r4_nulls_determinism = "determinism checks",
  r4_nulls_external_gene_associations = "per-gene Cox inputs to the list nulls; no multiplicity family of their own",
  r4_nulls_matching_balance = "covariate balance",
  r4_nulls_matching_relaxation = "matching record",
  r4_nulls_panel_compute = "compute record",
  r4_nulls_panel_draws = "per-panel values summarised in r4_nulls_panel_summary",
  r4_nulls_panel_folds = "per-fold diagnostics",
  r4_nulls_panel_pilot = "timing pilot",
  r4_nulls_panel_reproduction = "reproduction check",
  r4_nulls_pool_flow = "pool flow",
  r4_nulls_reference_histogram = "null histograms behind r4_nulls_reference_summary",
  r4_nulls_reproduction_checks = "reproduction checks",
  r4_nulls_run_info = "provenance",
  r4_refit_arms = "arm means with Monte Carlo SE only",
  r4_refit_convergence = "the r4_refit_summary estimands on draw prefixes (convergence diagnostic)",
  r4_refit_draws = "per-draw values",
  r4_refit_fault_check = "reproduction check",
  r4_refit_launches = "run record",
  r4_refit_prefix_check = "reproduction check",
  r4_refit_prefix_tables = "reproduction check",
  r4_refit_provenance = "provenance",
  r4_refit_rerun_check = "reproduction check",
  r4_refit_selection = "gene selection frequencies (descriptive, gene level)",
  r4_refit_validity = "valid draw counts",
  r4_reordering_acceptance = "acceptance checks",
  r4_reordering_fallback = "fallback counts",
  r4_reordering_gene_recurrence = "descriptive recurrence shares without uncertainty",
  r4_reordering_participation = "descriptive participation rates without uncertainty",
  r4_reordering_provenance = "provenance",
  r4_reordering_reconciliation = "reproduction check",
  r4_reordering_runtime = "runtime",
  r4_reordering_summary = "descriptive pair summaries without uncertainty",
  r4_reordering_totals = "pair counts")
available_tables <- sub("\\.csv$", "", list.files(DIRS$tables, "^r[34]_.*\\.csv$"))
available_tables <- sort(available_tables[!startsWith(available_tables, "r4_inference_")], method = "radix")
for (name in names(no_cell)) cover(name, nrow(read_table(name)), 0L, paste("none:", no_cell[[name]]))
missing <- setdiff(available_tables, names(coverage))
if (length(missing)) stop("Result tables without a coverage decision: ", paste(missing, collapse = ", "))

# ---- Holm ----------------------------------------------------------------------------------------------
inventory <- do.call(rbind, items)
inventory$holm_p <- wp7_holm(inventory$raw_p, inventory$family)
unused <- setdiff(names(tests), inventory$id)
if (length(unused)) stop("Tests not in the inventory: ", paste(unused, collapse = ", "))
expected <- c(external14 = 14L, refit = 12L, metrics_tcga = 30L, nulls_lists_22 = 36L, nulls_lists_23 = 36L,
              nulls_random_panels = 6L, nulls_panel_paired = 3L)
sizes <- table(inventory$family[nzchar(inventory$family)])
stopifnot(all(sizes[names(expected)] == expected))
write_out(inventory, "inventory")
write_out(do.call(rbind, coverage)[order(names(coverage), method = "radix"), ], "coverage")
test_table <- do.call(rbind, tests)
i <- match(test_table$id, inventory$id)
test_table$family <- inventory$family[i]
test_table$holm_p <- inventory$holm_p[i]
write_out(test_table, "tests")

excludes <- function(x) is.finite(x$interval_low) & is.finite(x$interval_high) &
  (x$interval_low > 0 | x$interval_high < 0)
is_perm <- inventory$uncertainty_type == "permutation"
member <- inventory[nzchar(inventory$family), ]
summary_row <- function(x, label) {
  boot <- x$uncertainty_type != "permutation"
  data.frame(family = label, contrasts = nrow(x), nominal_p_below_05 = sum(x$raw_p < 0.05),
             holm_p_below_05 = sum(x$holm_p < 0.05),
             interval_excludes_zero = if (any(boot)) sum(excludes(x)[boot]) else NA_integer_,
             interval_and_p_disagree = if (any(boot)) sum((excludes(x) != (x$raw_p < 0.05))[boot]) else NA_integer_,
             min_raw_p = min(x$raw_p), min_holm_p = min(x$holm_p))
}
summary <- do.call(rbind, lapply(sort(unique(member$family), method = "radix"),
                                 function(f) summary_row(member[member$family == f, ], f)))
summary <- rbind(summary, summary_row(member, "all_families"))
untested <- inventory[inventory$kind == "contrast" & !nzchar(inventory$family), ]
stopifnot(!nrow(untested[!is.na(untested$raw_p), ]))
summary <- rbind(summary, data.frame(
  family = "untested_contrasts (no family)", contrasts = nrow(untested), nominal_p_below_05 = NA,
  holm_p_below_05 = NA, interval_excludes_zero = sum(excludes(untested)), interval_and_p_disagree = NA,
  min_raw_p = NA, min_holm_p = NA))
write_out(summary, "summary")

# ---- headline claims -----------------------------------------------------------------------------------
smallest <- function(v) if (all(is.na(v))) NA_real_ else min(v, na.rm = TRUE)
claim <- function(label, where, ids) {
  x <- inventory[match(ids, inventory$id), ]
  if (anyNA(x$id)) stop("Unknown inventory id in claim: ", paste(ids[is.na(x$id)], collapse = ", "))
  tested <- nzchar(x$family)
  verdict <- if (!any(tested)) {
    if (any(excludes(x))) "depends on unadjusted intervals: no adjusted test" else "no interval excludes zero"
  } else if (all(tested) && all(x$holm_p < 0.05)) {
    "all listed contrasts below 0.05 after Holm (retrospective)"
  } else if (any(tested & x$holm_p < 0.05, na.rm = TRUE)) {
    "partly survives Holm; the rest depends on unadjusted evidence or is null"
  } else if (any(x$raw_p < 0.05, na.rm = TRUE)) {
    "depends on unadjusted evidence"
  } else {
    "not nominally significant"
  }
  data.frame(claim = label, reported_in = where, contrasts = nrow(x), tested = sum(tested),
             nominal_p_below_05 = sum(x$raw_p < 0.05, na.rm = TRUE),
             holm_p_below_05 = sum(x$holm_p[tested] < 0.05), min_raw_p = smallest(x$raw_p),
             min_holm_p = smallest(x$holm_p), verdict = verdict,
             inventory_ids = paste(ids, collapse = " ; "))
}
ids_where <- function(keep) inventory$id[keep & inventory$kind == "contrast"]
r3id <- function(cell) paste("r3_external", cell, "delta_c", sep = ":")
in_family <- function(f) inventory$family == f
claims <- rbind(
  claim("Locked score adds discrimination in CPTAC-3 (primary H0 cell)", "paper abstract; R3_EXTERNAL",
        r3id("CPTAC-3|as_deposited|H0")),
  claim("Locked score gain in E-MTAB-1980 (three variants)", "paper external table",
        r3id(paste0("E-MTAB-1980|as_deposited|H", 0:2))),
  claim("Locked score gain in Dartmouth (D1, D2)", "paper external table",
        r3id(paste0("Dartmouth|as_deposited|H0|D", 1:2))),
  claim("GSE29609 as deposited: locked score is worse than clinical", "paper orientation section",
        r3id(paste0("GSE29609|as_deposited|H", 0:2))),
  claim("GSE29609 sign reversed: locked score adds discrimination", "paper orientation section",
        r3id(paste0("GSE29609|flipped|H", 0:2))),
  claim("RECA-EU: locked score gain (primary)", "R4_EXTERNAL", "r4_external_recaeu:primary_pathologic_T:delta_c"),
  claim("Refit: HYDRA gene gains over clinical (C and Brier, three estimators)", "paper abstract and discussion",
        ids_where(in_family("refit") & startsWith(inventory$model, "hydra"))),
  claim("Refit: ridge gains Harrell C over clinical (three estimators)", "paper abstract; R4_REFIT",
        ids_where(in_family("refit") & startsWith(inventory$model, "ridge") & inventory$horizon == "all")),
  claim("Refit: ridge improves 3-year Brier (three estimators)", "R4_REFIT",
        ids_where(in_family("refit") & startsWith(inventory$model, "ridge") & inventory$horizon == "3y")),
  claim("Stored folds: eligible ridge beats the clinical model (C)", "paper baselines table; R4_ENDPOINTS",
        ids_where(in_family("endpoints_full_cohort_os") & inventory$model == "ridge minus clinical" &
                    inventory$horizon == "all")),
  claim("Expression adds to stage alone and to stage plus grade", "paper contributions list",
        paste("r3_baselines", c("expr_stage_only", "expr_stage_grade"), c("ref_stage_only", "ref_stage_grade"),
              "delta_c", sep = ":")),
  claim("Stored ridge exceeds Leibovich-like and SSIGN-like components (C)", "paper baselines table",
        paste("r3_baselines:stored_ridge_eligible", c("leibovich_like", "ssign_like"), "delta_c", sep = ":")),
  claim("M0 patients: refitted ridge beats clinical (C)", "R4_ENDPOINTS",
        ids_where(in_family("endpoints_m0_os") & inventory$model == "ridge minus clinical" &
                    grepl("between_models refit", inventory$variant) & inventory$horizon == "all")),
  claim("DSS and PFI: endpoint refit improves C over OS-trained scores (clinical, HYDRA)", "R4_ENDPOINTS",
        ids_where(inventory$family %in% c("endpoints_dss", "endpoints_pfi") &
                    grepl("endpoint_refit_minus", inventory$variant) &
                    inventory$model %in% c("clinical minus clinical", "hydra minus hydra"))),
  claim("TCGA: ridge has higher Uno C and AUC than clinical at 1, 3 and 5 years", "R4_METRICS",
        ids_where(in_family("metrics_tcga") & startsWith(inventory$model, "ridge_eligible"))),
  claim("TCGA: matched-control gene adds small Uno C and AUC gains", "R4_METRICS",
        ids_where(in_family("metrics_tcga") & startsWith(inventory$model, "matched_control") &
                    inventory$horizon != "1y")),
  claim("E-MTAB-1980 horizon metrics: gains at 3 years", "R4_METRICS",
        ids_where(in_family("metrics_external_emtab1980") & inventory$horizon == "3y")),
  claim("Dartmouth horizon metrics: gains at 3 years", "R4_METRICS",
        ids_where(in_family("metrics_external_dartmouth") & inventory$horizon == "3y")),
  claim("22-gene list beats uniform random lists in E-MTAB-1980", "R4_NULLS",
        ids_where(in_family("nulls_lists_22") & inventory$cohort == "E-MTAB-1980" &
                    grepl(" uniform ", inventory$variant))),
  claim("22-gene list beats matched random lists in E-MTAB-1980", "R4_NULLS",
        ids_where(in_family("nulls_lists_22") & inventory$cohort == "E-MTAB-1980" &
                    grepl(" matched ", inventory$variant))),
  claim("Eligible ridge panel beats random panels (primary C)", "R4_NULLS",
        "r4_nulls_panel:ridge_eligible:mean_delta_c"),
  claim("Eligible ridge panel beats random panels (secondary Brier and within-fold C)", "R4_NULLS",
        paste("r4_nulls_panel:ridge_eligible", c("mean_delta_brier3", "mean_within_fold_delta_c"), sep = ":")))
write_out(claims, "claims")

# ---- gene-level FDR families (counted, unchanged) ------------------------------------------------------
fdr_rows <- list()
fdr_count <- function(table, column, groups = character()) {
  x <- read_table(table)
  stopifnot(column %in% names(x), all(groups %in% names(x)))
  key <- if (length(groups)) do.call(paste, c(x[groups], sep = " | ")) else rep("all", nrow(x))
  for (g in sort(unique(key), method = "radix")) {
    v <- x[[column]][key == g]
    fdr_rows[[length(fdr_rows) + 1L]] <<- data.frame(
      source_table = paste0(table, ".csv"), adjusted_column = column, group = g, rows = length(v),
      with_adjusted_value = sum(!is.na(v)), below_05 = sum(v < 0.05, na.rm = TRUE))
  }
}
fdr_count("tcga_kirc_deseq2_tumor_vs_normal", "padj")
fdr_count("tcga_kirc_paired_deseq2_tumor_vs_normal", "padj")
fdr_count("gse40435_limma_tumor_vs_normal", "padj")
fdr_count("gse53757_limma_tumor_vs_normal", "padj")
fdr_count("gse53757_unpaired_limma_tumor_vs_normal", "padj")
fdr_count("limitations_plate_de_all_genes", "padj", "model")
fdr_count("tcga_kirc_apeglm_all_gene_survival", "global_fdr")
fdr_count("tcga_kirc_enrichment_go_bp", "p.adjust")
fdr_count("external_survival_emtab1980", "external_fdr")
fdr_count("external_survival_emtab1980", "external_adjusted_fdr")
fdr_count("external_survival_gse29609", "external_fdr")
fdr_count("funnel_external_gene_results", "fdr", c("rule", "cohort"))
fdr_count("limitations_harmonized_cox", "fdr", c("cohort", "model"))
fdr_count("limitations_heterogeneity", "fdr", c("scope", "model"))
fdr_count("checkmate025_candidate_treatment_interactions", "interaction_fdr", c("endpoint", "model"))
fdr_count("r4_external_gse29609_genes", "fdr_bh", "model")
fdr_count("r4_external_gse29609_heterogeneity", "fdr_as_deposited", "model")
fdr_count("r4_external_gse29609_heterogeneity", "fdr_sign_reversed", "model")
write_out(do.call(rbind, fdr_rows), "fdr_families")
