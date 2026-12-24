# Regenerate the concise project summary from audited tables.
source("analysis/00_config.R")
suppressPackageStartupMessages(library(readr))
tab <- function(name) read_csv(file.path(DIRS$tables, paste0(name, ".csv")), show_col_types = FALSE)
f <- tab("candidate_summary"); repro <- tab("reproducibility_summary")
nested <- tab("nested_cv_summary"); gse <- tab("external_survival_gse29609_summary"); em <- tab("external_survival_emtab1980_summary")
within <- as.data.frame(tab("within_fold")); rownames(within) <- within$strategy
risk <- as.data.frame(tab("risk_audit")); risk <- risk[risk$weight_cap == "none", ]
gap <- function(strategy, group) 100 * mean(risk$calibration_gap[risk$strategy == strategy & risk$risk_group == group])
change <- function(strategy) with(within[strategy, ], sprintf("%s corrections and %s harms, a change of %+.4f (95%% interval %+.4f to %+.4f)",
  format(corrections, big.mark = ","), format(harms, big.mark = ","), delta_c, delta_c_ci_low, delta_c_ci_high))
v <- function(x, metric) { out <- x$value[x$metric == metric]; stopifnot(length(out) == 1); out }
selection <- c(v(repro, "tcga_significant"), f$value)
stopifnot(all(c("hydra", "ridge_eligible", "survival_only") %in% rownames(within)), nrow(nested) == 1, length(selection) == 6, all(diff(selection) <= 0))
# Round 2 exploratory analyses. Every number below is read from the saved aggregate tables.
r2 <- as.data.frame(tab("r2_refit_summary")); rownames(r2) <- r2$metric
r2_draws <- as.data.frame(tab("r2_refit_draws"))
r2_metrics <- as.data.frame(tab("r2_transfer_metrics"))
r2_flow <- as.data.frame(tab("r2_transfer_cohort_flow")); rownames(r2_flow) <- r2_flow$cohort
r2_map <- as.data.frame(tab("r2_transfer_mapping"))
r2_fit <- as.data.frame(tab("r2_transfer_coefficients"))
dc <- as.data.frame(tab("r2_decision_curve"))
tm <- function(cohort, metric, col) {
  out <- r2_metrics[[col]][r2_metrics$cohort == cohort & r2_metrics$metric == metric]
  stopifnot(length(out) == 1L); out
}
pct <- function(metric, digits = 4) sprintf(paste0("%+.", digits, "f to %+.", digits, "f"),
  r2[metric, "percentile_2_5"], r2[metric, "percentile_97_5"])
r2_valid <- r2_draws[r2_draws$status == "ok", ]
r2_failed <- r2_draws[r2_draws$status != "ok", ]
r2_planned <- r2["delta_c", "planned_draws"]
stopifnot(nrow(r2_draws) == r2_planned, nrow(r2_valid) == r2["delta_c", "valid_draws"],
  r2["delta_brier3", "valid_draws"] == nrow(r2_valid), all(r2[c("delta_c", "delta_brier3"), "interval_reported"] == 1),
  all(r2$seed == 2026122101), length(unique(r2_draws$train_rows)) == 1L,
  r2["genes_retained", "mean"] == 500, nrow(r2_valid) / r2_planned >= 0.95)
r2_patients <- unique(r2_draws$train_rows)
r2_failed_text <- if (nrow(r2_failed)) sprintf("%d of %d planned draws failed and was kept without redrawing (draw %s: \"%s\")",
  nrow(r2_failed), r2_planned, paste(r2_failed$draw, collapse = ", "), paste(unique(r2_failed$reason), collapse = "; ")) else "No planned draw failed"
r2_top_lambda <- sum(r2_valid$lambda >= max(r2_valid$lambda) - 1e-9)
r2_tcga <- r2_flow["TCGA-KIRC", ]; r2_gse <- r2_flow["GSE29609", ]; r2_em <- r2_flow["E-MTAB-1980", ]
stopifnot(all(r2_metrics$status == "evaluated"), all(r2_metrics$valid_draws == r2_metrics$draws),
  r2_tcga$status == "trained", r2_gse$n_paired == tm("GSE29609", "delta_c", "n"), r2_em$n_paired == tm("E-MTAB-1980", "delta_c", "n"),
  all(r2_map$n_shared_symbols == r2_map$n_shared_symbols[1L]), r2_fit$seed == 2026122102,
  all(r2_metrics$seed == 2026122102), all(c(r2_gse$n_accession_matches, r2_em$n_accession_matches) == 0))
r2_universe <- r2_map$n_shared_symbols[1L]
r2_tcga_train <- r2_tcga$n_paired
dc0 <- dc[dc$weight_cap == "none", ]; dc_cap <- dc[dc$weight_cap != "none", ]
dc_arms <- setdiff(unique(dc0$strategy), c("clinical", "treat_all", "treat_none"))
dc_con <- dc0[dc0$strategy %in% dc_arms, ]
dc_ref <- dc0[dc0$strategy == "clinical" & dc0$threshold == min(dc0$threshold), ]
dc_matched <- merge(dc0, dc_cap, by = c("threshold", "strategy"), suffixes = c("", "_cap"))
stopifnot(all(dc$status == "ok"), all(dc$valid_draws == dc$bootstrap_draws), nrow(dc_matched) == nrow(dc0),
  max(abs(dc_matched$net_benefit - dc_matched$net_benefit_cap), na.rm = TRUE) < 1e-9,
  all(dc0$delta_net_benefit[dc0$strategy == "treat_all"] < 0), nrow(dc_ref) == 1L,
  length(unique(dc0$threshold)) == 6L, all(dc0$bootstrap_draws == 1000))
dc_label <- c(hydra = "HYDRA", ridge_eligible = "ridge", survival_only = "survival-only", de_only = "DE-only", matched_control = "matched control")
stopifnot(all(dc_arms %in% names(dc_label)))
dc_excl <- dc_con[dc_con$delta_ci_low > 0 | dc_con$delta_ci_high < 0, ]
dc_excl_text <- paste(vapply(sort(unique(dc_excl$threshold)), function(p)
  sprintf("at %.2f (%s)", p, paste(dc_label[dc_excl$strategy[dc_excl$threshold == p]], collapse = ", ")), ""), collapse = " and ")
dc_top <- dc_con[which.max(dc_con$delta_net_benefit), ]
dc_flag05 <- dc_ref$fraction_treated
# Round 3 exploratory analyses. Every number below is read from the saved aggregate tables.
ci4 <- function(lo, hi) sprintf("%+.4f to %+.4f", lo, hi)
zero <- function(lo, hi) if (lo <= 0 && hi >= 0) "includes zero" else "excludes zero"
r3_sum <- as.data.frame(tab("r3_full_refit_summary"))
r3_draws <- as.data.frame(tab("r3_full_refit_draws"))
r3_sel <- as.data.frame(tab("r3_full_refit_selection"))
rf <- function(contrast, metric, estimator, col) {
  out <- r3_sum[[col]][r3_sum$contrast == contrast & r3_sum$metric == metric & r3_sum$estimator == estimator]
  stopifnot(length(out) == 1L); out
}
rf_ci <- function(contrast, metric, estimator, digits = 4) sprintf(paste0("%+.", digits, "f to %+.", digits, "f"),
  rf(contrast, metric, estimator, "interval_low"), rf(contrast, metric, estimator, "interval_high"))
r3_boot <- r3_draws[r3_draws$draw > 0, ]
r3_planned <- unique(r3_sum$planned_draws)
r3_patients <- unique(r3_draws$train_rows)
r3_chosen <- r3_sel[r3_sel$hydra_gene != "none" & r3_sel$draws_selected > 0, ]
stopifnot(length(r3_planned) == 1L, nrow(r3_boot) == r3_planned, all(r3_draws$status == "ok"), length(r3_patients) == 1L,
  all(r3_sum$valid_draws == r3_planned), all(r3_sum$seed == 2026122201), length(unique(r3_sum$spec_version)) == 1L,
  r3_sum$role[r3_sum$contrast == "hydra_minus_clinical" & r3_sum$metric == "c"][1] == "primary",
  all(vapply(c("harrell_optimism_corrected", "bootstrap_632", "bootstrap_632plus"), function(e)
    rf("hydra_minus_clinical", "c", e, "interval_low") <= 0 || rf("hydra_minus_clinical", "c", e, "estimate") < 0.01, logical(1))),
  rf("hydra_minus_clinical", "c", "harrell_optimism_corrected", "estimate") >
    max(rf("hydra_minus_clinical", "c", "bootstrap_632", "estimate"), rf("hydra_minus_clinical", "c", "bootstrap_632plus", "estimate"),
        rf("hydra_minus_clinical", "c", "oob_mean", "estimate")),
  all(vapply(c("harrell_optimism_corrected", "bootstrap_632", "bootstrap_632plus", "oob_mean"), function(e)
    rf("ridge_minus_clinical", "c", e, "interval_low") > 0, logical(1))))
r3_hydra_oob_up <- rf("hydra_minus_clinical", "c", "oob_mean", "oob_draws_above_zero")
r3_ridge_oob_up <- rf("ridge_minus_clinical", "c", "oob_mean", "oob_draws_above_zero")
# Round 3-B, untouched-cohort and orientation analyses.
x_met <- as.data.frame(tab("r3_external_metrics"))
x_ori <- as.data.frame(tab("r3_external_orientation")); rownames(x_ori) <- x_ori$item
x_diag <- as.data.frame(tab("r3_external_harmonization_diagnostics")); rownames(x_diag) <- x_diag$cell
x_search <- as.data.frame(tab("r3_external_search_log"))
x_cflow <- as.data.frame(tab("r3_external_cptac3_flow"))
xm <- function(cell, metric, col) {
  out <- x_met[[col]][x_met$cell == cell & x_met$metric == metric]
  stopifnot(length(out) == 1L); out
}
xm_ci <- function(cell, metric = "delta_c") sprintf("%+.4f to %+.4f", xm(cell, metric, "lower"), xm(cell, metric, "upper"))
xo <- function(item, col = "estimate") { out <- x_ori[item, col]; stopifnot(length(out) == 1L, !is.na(out)); out }
cp <- "CPTAC-3|as_deposited|H0"; d1 <- "Dartmouth|as_deposited|H0|D1"; d2 <- "Dartmouth|as_deposited|H0|D2"
g_dep <- "GSE29609|as_deposited|H0"; g_flip0 <- "GSE29609|flipped|H0"; g_flip1 <- "GSE29609|flipped|H1"; g_flip2 <- "GSE29609|flipped|H2"
e_h0 <- "E-MTAB-1980|as_deposited|H0"; e_h1 <- "E-MTAB-1980|as_deposited|H1"
x_cells <- unique(x_met$cell)
stopifnot("valid_draws" %in% names(x_ori), all(x_met$valid_draws == x_met$draws), all(x_met$seed == 2026122102), nrow(x_cflow) == 1L, x_cflow$n_tcga_patient_overlap == 0L,
  x_ori["decision_sign", "detail"] == "decided_single_line_O3", xo("decision_sign") == -1, xo("s_O3") == -1,
  all(x_ori[grep("^O3_(grade|t)_GSE29609_vs_", rownames(x_ori)), "valid_draws"] == 1000L),
  xo("O2_raw_channel_test") == 0, xo("O3_control_grade_Emtab_vs_TCGA") > 0.20,
  all(x_met$orientation_rule_status == "decided_single_line_O3"),
  xm(g_flip0, "delta_c", "lower") <= 0, xm(g_flip1, "delta_c", "lower") <= 0, xm(g_flip0, "delta_c", "upper") >= 0, xm(g_flip1, "delta_c", "upper") >= 0,
  xm(g_flip2, "delta_c", "lower") <= 0, xm(g_flip2, "delta_c", "upper") >= 0,
  xm(d1, "delta_c", "lower") <= 0, xm(d2, "delta_c", "lower") <= 0, xm(g_dep, "delta_c", "upper") < 0, xm(cp, "delta_c", "lower") > 0,
  xm(e_h0, "delta_c", "lower") <= 0, xm(e_h1, "delta_c", "lower") <= 0)
gmarker <- function(cohort) xo(paste0("O4_marker_median_grade_rho_", cohort))
# Round 3-C, baselines.
b_sum <- as.data.frame(tab("r3_baselines_summary")); rownames(b_sum) <- b_sum$arm
b_pair <- as.data.frame(tab("r3_baselines_paired"))
b_cons <- as.data.frame(tab("r3_baselines_consistency"))
b_audit <- as.data.frame(tab("r3_baselines_fold_audit"))
b_pub <- as.data.frame(tab("r3_baselines_published_scores"))
b_models <- c(stage_only = "stage alone", stage_grade = "stage and grade", clinical_full = "age, sex, stage and grade")
bi <- function(model, col) {
  row <- b_pair[b_pair$comparator == paste0("expr_", model) & b_pair$reference == paste0("ref_", model), ]
  stopifnot(nrow(row) == 1L); row[[col]]
}
bi_text <- function(model) sprintf("%+.4f over %s (%+.4f to %+.4f)", bi(model, "delta_c"), b_models[[model]],
                                    bi(model, "delta_c_ci_low"), bi(model, "delta_c_ci_high"))
b_layer2 <- b_pair[grepl("^expr_", b_pair$comparator), ]
b_layer2_n <- nrow(b_layer2)
b_c_excl <- sum(b_layer2$delta_c_ci_low > 0 | b_layer2$delta_c_ci_high < 0)
b_brier_incl <- sum(b_layer2$delta_brier3_ci_low <= 0 & b_layer2$delta_brier3_ci_high >= 0)
b_hyd <- b_pair[b_pair$comparator == "stored_hydra" & b_pair$reference == "clinical_full", ]
stopifnot(nrow(b_audit) == 600L, all(b_audit$status == "ok"), all(b_cons$value == 0), b_layer2_n == 6L, nrow(b_hyd) == 1L,
  bi("stage_only", "delta_c") > bi("stage_grade", "delta_c"), bi("stage_grade", "delta_c") > bi("clinical_full", "delta_c"),
  all(b_pub$point_table_verified == "no"), all(grepl("^not computable", b_pub$status)), all(b_layer2$bootstrap_draws == 1000L))
b_pub_names <- paste0(paste(b_pub$score[-nrow(b_pub)], collapse = ", "), ", and ", b_pub$score[nrow(b_pub)])
r3_cell_count <- length(x_cells)
# Round 4 exploratory analyses. Every result below is read from the saved aggregate tables.
r4 <- function(name) as.data.frame(tab(paste0("r4_", name)))
one <- function(d, keep, col) { out <- d[[col]][which(keep)]; stopifnot(length(out) == 1L); out }
num <- function(x) format(x, big.mark = ",", trim = TRUE)
pc <- function(x, digits = 1) sprintf(paste0("%.", digits, "f%%"), 100 * x)
# Refit.
q_sum <- r4("refit_summary"); q_stab <- r4("refit_stability"); q_sel <- r4("refit_selection")
q_pre <- r4("refit_prefix_check"); q_rerun <- r4("refit_rerun_check")
qf <- function(contrast, estimator, col, metric = "c")
  one(q_sum, q_sum$contrast == contrast & q_sum$metric == metric & q_sum$estimator == estimator, col)
q_text <- function(contrast, estimator, metric = "c") sprintf("%+.4f (%+.4f to %+.4f)",
  qf(contrast, estimator, "estimate", metric), qf(contrast, estimator, "interval_low", metric), qf(contrast, estimator, "interval_high", metric))
q_stat <- function(diagnostic) one(q_stab, q_stab$draws == max(q_stab$draws) & q_stab$diagnostic == diagnostic, "value")
q_full <- q_sel[q_sel$selected_in_full_cohort_fit, ]
q_draws <- unique(q_sum$draws)
stopifnot(length(q_draws) == 1L, q_draws == max(q_stab$draws), nrow(q_full) == 1L, all(q_sum$valid_draws == q_draws),
  all(q_pre$row_identical), all(q_pre$predictions_identical), all(q_rerun$row_identical), all(q_rerun$predictions_identical),
  qf("hydra_minus_clinical", "harrell_optimism_corrected", "interval_low") <= 0,
  qf("ridge_minus_clinical", "harrell_optimism_corrected", "interval_low") > 0)
# Null comparisons.
n_ref <- r4("nulls_reference_summary"); n_pan <- r4("nulls_panel_summary"); n_boot <- r4("nulls_panel_paired_bootstrap")
n_list <- n_ref[n_ref$list == "hydra22" & n_ref$role == "primary", ]
n_uni <- n_list[n_list$scheme == "uniform" & n_list$cell == "E-MTAB-1980", ]
n_mat <- n_list[n_list$scheme == "matched", ]
np <- function(metric, col) one(n_pan, n_pan$arm == "ridge_eligible" & n_pan$metric == metric, col)
stopifnot(nrow(n_uni) > 0, nrow(n_mat) > 0, all(n_uni$p_upper < 0.05), all(n_mat$p_upper >= 0.05), np("mean_delta_c", "p_better_tail") >= 0.05)
# Metrics.
m_sum <- r4("metrics_tcga_summary"); m_slope <- r4("metrics_slopes")
m_arm <- function(arm) m_sum[m_sum$strategy == arm & m_sum$status == "available", ]
m_hyd <- m_arm("hydra"); m_rid <- m_arm("ridge_eligible")
m_incl <- function(d) sum(d$delta_lower <= 0 & d$delta_upper >= 0)
m_c3 <- function(arm) { d <- m_arm(arm); d <- d[d$metric == "uno_c" & d$horizon == "3y", ]; stopifnot(nrow(d) == 1L)
  sprintf("%+.4f (%+.4f to %+.4f)", d$delta_vs_clinical, d$delta_lower, d$delta_upper) }
m_tcga_slope <- m_slope[m_slope$cohort == "TCGA-KIRC", ]
stopifnot(nrow(m_hyd) > 0, m_incl(m_hyd) == nrow(m_hyd), all(m_tcga_slope$estimate < 1))
# Endpoints.
e_pair <- r4("endpoints_paired"); e_flow <- r4("endpoints_flow"); e_fold <- r4("endpoints_fold_audit")
e_m0 <- function(arm) {
  d <- e_pair[e_pair$analysis == "m0" & e_pair$comparison_type == "between_models" & e_pair$comparator == arm &
    e_pair$comparator_source == "refit" & e_pair$reference == "clinical" & e_pair$reference_source == "refit", ]
  stopifnot(nrow(d) == 1L); d
}
e_text <- function(d) sprintf("%+.4f (%+.4f to %+.4f)", d$delta_c, d$delta_c_ci_low, d$delta_c_ci_high)
e_failed <- function(endpoint) {
  d <- e_fold[e_fold$analysis == "endpoints" & e_fold$endpoint == endpoint & e_fold$arm == "ridge", ]
  stopifnot(nrow(d) > 0, sum(d$status != "ok") > 0); sprintf("%d of %d %s folds", sum(d$status != "ok"), nrow(d), toupper(endpoint))
}
stopifnot(e_m0("ridge")$delta_c_ci_low > 0, e_m0("hydra")$delta_c_ci_low <= 0, e_m0("hydra")$delta_c_ci_high >= 0)
# Reordering.
o_sum <- r4("reordering_summary")
ov <- function(arm, measure) one(o_sum, o_sum$arm == arm & o_sum$measure == measure, "value")
o_text <- function(arm) sprintf("%s pairs (%s) corrected and %s (%s) harmed", num(ov(arm, "consistently_beneficial")),
  pc(ov(arm, "fraction_beneficial"), 2), num(ov(arm, "consistently_harmful")), pc(ov(arm, "fraction_harmful"), 2))
# External.
z_eu <- r4("external_recaeu_metrics"); z_flow <- r4("external_recaeu_flow"); z_cp <- r4("external_cptac3_precision"); z_sim <- r4("external_simulation_power")
z_e <- function(col) one(z_eu, z_eu$analysis == "primary_pathologic_T" & z_eu$metric == "delta_c", col)
z_c <- function(col) one(z_cp, z_cp$metric == "delta_c" & z_cp$method == "percentile", col)
z_n <- min(z_sim$n)
z_p <- function(delta) one(z_sim, z_sim$n == z_n & abs(z_sim$scenario_delta_c - delta) < 1e-9, "prob_excludes_zero")
stopifnot(z_e("lower") <= 0, z_e("upper") >= 0, z_c("n") == z_n)
# Inference.
i_all <- r4("inference_summary"); i_test <- r4("inference_tests")
i_total <- i_all[i_all$family == "all_families", ]
i_untested <- i_all[startsWith(i_all$family, "untested_contrasts"), ]
i_sum <- i_all[i_all$family != "all_families" & !startsWith(i_all$family, "untested_contrasts"), ]
stopifnot(nrow(i_total) == 1L, nrow(i_untested) == 1L, sum(i_sum$contrasts) == i_total$contrasts,
  sum(i_sum$holm_p_below_05) == i_total$holm_p_below_05)
i_ext <- i_sum[i_sum$family == "external14", ]
i_cp <- one(i_test, i_test$id == "r3_external:CPTAC-3|as_deposited|H0:delta_c", "holm_p")
i_refit <- i_sum[i_sum$family == "refit", ]
stopifnot(nrow(i_ext) == 1L, nrow(i_refit) == 1L, i_cp >= 0.05)
lines <- c(
  "# HYDRA-ccRCC", "",
  "![HYDRA evidence overview](paper/figures/hydra_evidence_overview.svg)", "",
  "The overview is the author-supplied SVG. The paper uses a PDF conversion of this same artwork.", "",
  "> **Research use only. Not for clinical use.** Nothing in this repository is a validated clinical tool, diagnostic or prognostic test. No result here should inform patient care, treatment decisions or clinical risk estimates, and no clinical decision or patient benefit was evaluated.", "",
  "HYDRA is a computational-genomics evidence-hardening study. It asks which tumor-normal transcriptomic associations in clear cell renal cell carcinoma retain prognostic support under expression replication, clinical adjustment, held-out evaluation, and tissue-composition checks. It contributes a reproducible workflow and evidence audit, not a new statistical algorithm or a validated clinical panel.", "",
  sprintf("The discovery funnel is %s genes. External survival, coefficient uncertainty, prediction, purity, and cell-source analyses assess the shortlist; they are not further exclusion gates.", paste(format(selection, big.mark = ",", trim = TRUE), collapse = " -> ")), "",
  sprintf("As deposited, survival direction agrees for %d/%d mapped genes in GSE29609 and %d/%d in E-MTAB-1980. Both cohorts were previously inspected. **The GSE29609 figures are superseded.** The Round 3 orientation check (below) found that GSE29609's deposited expression values are very probably sign-inverted, so its agreement count and every earlier GSE29609 survival and transfer number are kept only as a record of what was computed and have not been recomputed. The E-MTAB-1980 and TCGA-KIRC numbers are not affected. The selection-aware one-gene procedure changes pooled held-out concordance by %.4f in %d patients, with a conditional patient-bootstrap 95%% interval of %.4f to %.4f, and fails the project's prediction criterion. These results do not establish clinical utility. Rounds 2, 3 and 4 add exploratory analyses, described below; they leave this prediction criterion and its failure unchanged.",
    v(gse, "same_direction_candidates"), v(gse, "platform_present_candidates"), v(em, "same_direction_candidates"), v(em, "platform_present_candidates"),
    nested$mean_delta_c, nested$n_patients, nested$patient_bootstrap_ci_low, nested$patient_bootstrap_ci_high), "",
  "## Cohort inspection status", "",
  "Read this before interpreting any external result.", "",
  "- **TCGA-KIRC** is the discovery and training cohort.",
  "- **E-MTAB-1980 and GSE29609 were previously inspected** in earlier stages of this project (stages 13, 14, 24 and 46, and Round 2). Neither is an untouched validation cohort, and every analysis on them is exploratory.",
  "- **Only CPTAC-3 and RECA-EU were not inspected before their analyses were locked.** Both have been inspected since, so any further analysis of them is exploratory.",
  "- **CPTAC-3 clear cell RCC (GDC)** had not been inspected before the Round 3 specification was locked. Before the lock only aggregate GDC and PDC metadata were read (event counts and the marginal grade and T-category counts). No survival time, no expression value and no outcome-versus-score relation had been read, and the TCGA-trained model had been frozen and hashed earlier. It was evaluated once. It is an untouched-cohort evaluation within this repository, not independent clinical validation.",
  "- **Dartmouth (GSE337928)** was not used in earlier stages, but its GEO header marginals (event, grade, stage and sex counts) were read before its specification was locked, and it departs from the locked contract in three documented ways. It is a transport probe, not an untouched validation.",
  "- **RECA-EU (ICGC CAGEKID)** was added in Round 4. Its mapping and analysis contract was frozen before any vital status, survival time or follow-up value was read, and it was evaluated once. It may share patients with GSE40435, which entered the repository only as a tumor-versus-normal filter, and patient independence cannot be checked with open data.", "",
  "## Quickstart", "",
  "Offline verification needs only Python 3.10 or newer and the standard library; the saved aggregate tables and predictions are in the repository, so no raw data, R or network access is required:", "",
  "```powershell", "git clone https://github.com/ArjunCodess/HYDRA-ccRCC.git", "cd HYDRA-ccRCC", "python verify.py", "```", "",
  "`python verify.py` ends with `ok verify.py` and exits nonzero with a `FAIL` message otherwise. It checks the saved predictions against a pinned SHA-256, runs the Python unit tests (including the checks of the saved Round 3 and Round 4 tables), and regenerates the Python audit tables twice each, comparing them with the saved copies (see [verification](docs/VERIFY.md)).", "",
  "Full regeneration is a Windows PowerShell workflow and needs more:", "",
  "- R 4.6.1 with the packages in [environment/package_versions.csv](environment/package_versions.csv) (`.\\run_pipeline.ps1` installs them unless `-SkipInstall` is given), and Python 3.10 or newer.",
  "- For a pinned environment, `renv.lock` (R), `requirements-lock.txt` (Python, with hashes) and `Rscript environment/r4/restore.R` restore the recorded versions; see [the environment notes](docs/R4_ENVIRONMENT.md). No Dockerfile or other container files are provided, by choice. The restore was checked on one Windows machine and has not been run on Linux.",
  "- The cohort inputs under `data/`, which are not tracked. Stages 01 and 02 download them, and `-ForceDownload` refreshes them as a new retrieval. Several gigabytes of free disk space are needed. The Round 3 external route downloads further public inputs into the ignored `tmp/r3-external/`.",
  "- Chrome or Edge for the overview SVG export, and MiKTeX (`pdflatex` and `bibtex`) for the paper.", "",
  "| Goal | Command |", "| --- | --- |",
  "| Verify the saved results offline | `python verify.py` |",
  "| Standard pipeline (cached Round 2 and Round 3 aggregates reused) | `.\\run_pipeline.ps1 -SkipInstall` |",
  "| Prediction audits from the saved predictions | `python analysis/within_fold.py`, `python analysis/risk_audit.py --reference results/tables/nested_benchmark_repeat_metrics.csv`, `python analysis/paired_figure.py` |",
  "| Round 2 refit, transfer, cached curves | `-R2Refit`, `-R2Transfer`, `-R2Cached` (see Round 2 commands) |",
  "| Round 3 refit, external check, baselines | `-R3FullRefit`, `-R3External`, `-R3Baselines` (see Round 3 commands) |",
  "| Round 4 analyses | `-R4Refit`, `-R4Reordering`, `-R4Nulls`, `-R4Metrics`, `-R4Endpoints`, `-R4External`, `-R4Inference` (see Round 4 commands) |",
  "| Rebuild the paper | `.\\build_paper.ps1` (`-Target chil2027`, `workshop` or `all` for the blinded conference versions; `chil2027-camera` and `workshop-camera` write untracked copies with the author name), then refresh the provenance records in the order given under Regeneration |",
  "| Regenerate this README from the saved tables | `Rscript analysis/30_update_readme.R` |", "",
  "## Manuscript and evidence", "",
  "- Submission versions: [double-blind CHIL 2027 paper](paper/chil2027.pdf) in the official PMLR/JMLR template and [blinded 4-page version](paper/workshop.pdf), not in a venue template, with [submission notes](docs/SUBMISSION_NOTES.md), a [TRIPOD+AI self-assessment](docs/TRIPOD_AI_CHECKLIST.md) and [artifact statements](docs/ARTIFACT_STATEMENTS.md). `analysis/paper_final.py` writes their extra macros, tables and blinded inputs; `Rscript analysis/blind_figures.R` redraws the four figures that name the procedure. `python tools/make_anonymous_export.py` writes the anonymised code supplement outside the repository.",
  "- [Revised manuscript](paper/main.pdf) and [LaTeX source](paper/main.tex), with procedural details and complete tables in [the supplement](paper/supplement.tex).",
  "- [Candidate ledger](results/tables/candidate_ledger.csv) contains one row per mapped gene and cohort/model evidence; [the schema](docs/CANDIDATE_LEDGER_SCHEMA.md) explains missing assessments and diagnostic branches.",
  "- [Review response matrix](docs/ICBINB_REVIEW_RESPONSE_MATRIX.md) connects the revision to the supplied review summary.",
  "- Round 2 methods, results and limits: [reduced refit](docs/R2_REFIT.md), [score transfer](docs/R2_TRANSFER.md), [decision curves](docs/R2_DECISION_CURVE.md), and the [plan with its status](docs/IMPROVEMENT_PLAN_R2.md). Generated paper pieces are `paper/r2_macros.tex`, `paper/r2_results.tex` and `paper/r2_curve_figure.tex`.",
  "- Round 3 methods, results and limits: [selection-aware refit](docs/R3_FULL_REFIT.md), [external cohorts and orientation](docs/R3_EXTERNAL.md), [stage and grade baselines](docs/R3_BASELINES.md), the [red-team review](docs/R3_REDTEAM.md) that prompted them, and the [bibliography verification](docs/BIB_VERIFICATION.md).",
  "- Round 4 methods, results and limits: [refit and selection stability](docs/R4_REFIT.md), [patient-pair ranking changes](docs/R4_REORDERING.md), [random-gene and matched nulls](docs/R4_NULLS.md), [censoring, discrimination and calibration](docs/R4_METRICS.md), [M0 disease and other endpoints](docs/R4_ENDPOINTS.md), [external evidence and precision](docs/R4_EXTERNAL.md), [multiplicity audit](docs/R4_INFERENCE.md), [environment](docs/R4_ENVIRONMENT.md), [artifact hygiene](docs/R4_ARTIFACTS.md), and the [frozen specification](docs/R4_SPEC.md) with its dated amendments.",
  "- [Validation record](docs/REVIEW_VALIDATION.md) and [command log](results/tables/revision_command_log.csv) report execution status; the [artifact inventory](results/tables/review_artifact_sources.csv) links every maintained output to its source and producer.",
  "- [Overview figure edit guide](docs/HYDRA_OVERVIEW_FIGURE_EDIT_GUIDE.md) records the author-maintained SVG and its scripted PDF export.",
  "- [Protocol](protocol.md), [input hashes](results/tables/input_manifest.csv), and [package versions](environment/package_versions.csv) specify reproduction. Original cached-input retrieval dates are unknown.", "",
  "## Exploratory prediction audits", "",
  "Standard reporting gives one net concordance change and one Brier change per strategy. The pooled concordance also ranks patients scored by different fold models. Two paired audits of the saved predictions show what those net numbers can hide: how many pair orderings each strategy corrects and harms when the same fitted model scores both patients, and how far predicted risk is from observed risk within clinical-risk groups. Same-round comparison, reclassification, and censoring-weighted Brier scores are established ideas. Their joint use on identical patients, folds, and pairs is the contribution here, not a new estimator.", "",
  "Findings from the current tables:", "",
  sprintf("- HYDRA made %s among %s same-model pairs summed over %d repeats. The interval includes zero.", change("hydra"), format(within["hydra", "comparable_pairs"], big.mark = ","), within["hydra", "repeats"]),
  sprintf("- Ridge made %s. Its gain does not depend on comparing patients across fold models, but it has not been tested externally.", change("ridge_eligible")),
  sprintf("- Survival-only selection reordered %.1f%% of the pairs, with %s.", 100 * (within["survival_only", "gain"] + within["survival_only", "loss"]), change("survival_only")),
  sprintf("- In the highest third of clinical predicted risk, mean predicted three-year risk minus the Kaplan-Meier estimate was %.2f percentage points for clinical, %.2f for HYDRA, and %.2f for ridge.", gap("clinical", "high"), gap("hydra", "high"), gap("ridge_eligible", "high")), "",
  "Both audits were specified after the benchmark results were known. They reuse one cohort, omit refitting uncertainty, and support research use only.", "",
  "The [within-fold ranking audit](docs/WITHIN_FOLD.md) compares clinical with HYDRA, DE only, survival only, matched control, and ridge on the same comparable pairs scored by the same fitted model. It separates corrected and harmed pairs and accounts for ties. The paired patient bootstrap uses 1,000 draws with seed 20260778, sharing the patient weights across repeats and strategies. The pointwise intervals are conditional on the fitted models, selected genes, and splits.", "",
  "The [three-year absolute-risk audit](docs/RISK_AUDIT.md) compares mean predicted risk with Kaplan-Meier event risk and reports paired IPCW Brier differences overall and within clinical-risk groups. It reports censoring support and sensitivity to weight caps. These descriptive comparisons use fixed predictions and add no selection gates. They address ranking and absolute risk in the observed cohort. Generalization and clinical benefit require separate evaluation.", "",
  "The pipeline runs these commands after the nested benchmark and generates the [supplementary comparison](paper/paired_audit.tex) and the [numbers quoted in the paper](paper/paired_macros.tex). Run them directly from the repository root to use the saved predictions:", "",
  "```powershell", "python analysis/within_fold.py", "python analysis/risk_audit.py --reference results/tables/nested_benchmark_repeat_metrics.csv", "python analysis/paired_figure.py", "```", "",
  "The `--reference` option stops the risk audit before it writes a table if the uncapped overall Brier scores differ from the stored benchmark repeat metrics.", "",
  "Run `python verify.py` for [offline verification](docs/VERIFY.md) with Python 3.10 or newer. It checks the saved predictions against a pinned SHA-256, reports source hashes, runs syntax checks and the Python unit tests, and compares two isolated regenerations of each audit table, now including the Round 2 decision-curve table, with the saved copy. The tests use hand-checked synthetic data and also check the saved results. They recompute the per-repeat concordance changes and Brier metrics from the predictions, recompute the Brier interval bounds from the saved patient-bootstrap draws, and regenerate the supplementary comparison in a temporary directory to compare it with the saved copy. They also check the saved Round 3 tables: pinned headers and digests, a scan for patient identifiers, the refit estimators recomputed from the saved draws, the paired concordance differences and the orientation decision rule recomputed from the saved tables, and the baseline summaries recomputed from the per-repeat metrics. [CI](.github/workflows/verify.yml) runs the same command on Ubuntu 24.04 and Windows Server 2025 for every push and pull request, asserting Python 3.12.7. A second workflow, [r-tests.yml](.github/workflows/r-tests.yml), restores the locked R test packages and runs the R tests that need no raw data on the same two systems. The `verify` and `r-tests` workflows passed on Ubuntu 24.04 and Windows Server 2025 at commit `0397b06`; later edits are covered by the CI run of their own commit (see Actions). `verify.py` itself runs no R and uses the saved predictions without fitting the R models or fetching cohort data.", "",
  "**Portability.** An earlier hosted run failed when `verify.py` compared a regenerated `risk_audit.csv` with the committed table. The first differing column was not recorded, so the following repairs target suspected platform-dependent floating-point rounding and serialization and are not a confirmed root-cause fix. The risk audit now squares residuals by multiplication and writes its three Brier columns to 14 decimal places, keeping the strict 1e-12 reference check against the stored benchmark metrics. `.gitattributes` fixes LF endings for maintained text files and marks binaries. The run manifest uses contract `artifact-bytes-v1`: text paths hash with only CRLF converted to LF, and every other path hashes its exact bytes. `Rscript analysis/12_validate_outputs.R --manifest-only` checks that manifest without raw inputs. These steps support byte-level traceability across checkouts, not scientific validity.", "",
  "## Round 2 exploratory analyses", "",
  "Three analyses were designed after the Round 1 results were known. They add no selection gate. They do not change the HYDRA selection rule, the nested benchmark or the acceptance criterion, which the one-gene procedure still fails. They support research use only and make no clinical recommendation: no threshold, intervention, treatment decision or patient benefit is evaluated or implied.", "",
  sprintf("- **A. Reduced TCGA refit with out-of-bag scoring.** Raw STAR counts were converted to log2(1 + CPM). A clinical Cox model (age, sex, stage, grade) and the same model plus ridge-penalized expression (up to %d genes chosen by training-set variance, a fixed grid of 12 penalties) were refitted on each of %d patient bootstraps of the %d complete-case patients and scored on the patients each draw left out. %d of %d draws were valid. Ridge minus clinical Harrell C averaged %+.4f (median %+.4f; 2.5th to 97.5th percentile %s) and was above zero in %d draws. The three-year Brier difference averaged %+.5f (median %+.5f; percentiles %s), with ridge scoring worse in %d draws, so these refits give no sign that expression improves absolute three-year risk. The percentile ranges describe sensitivity to refitting and out-of-bag composition (each draw trains on about %.0f%% of the distinct patients). They are not confidence intervals. This is a separate reduced model, **not a refit of HYDRA** or of the benchmark's ridge arm, and it does not test the HYDRA selection rule. %s. The largest penalty on the grid was chosen in %d of %d valid draws, so the grid's upper edge was often binding. Specification version 1 was fixed before any comparative result was read, and its two independent full runs produced byte-identical tables. After those results were reviewed, version 1.1 added an explicit check, not pre-specified, that fails a draw by name when a training set has a clinical level with no death, where version 1 relied on the solver failing. The saved tables come from a full version 1.1 rerun that refitted all 250 draws from the same seed: the summary table and all 249 valid rows were byte-identical to version 1, and only the stated reason for draw 109 changed. Each percentile rests on a few draws, and the lower concordance tail is sparse, so the limit carries Monte Carlo error.",
    r2["genes_retained", "mean"], r2_planned, r2_patients, nrow(r2_valid), r2_planned,
    r2["delta_c", "mean"], r2["delta_c", "median"], pct("delta_c"), r2["delta_c", "draws_above_zero"],
    r2["delta_brier3", "mean"], r2["delta_brier3", "median"], pct("delta_brier3"), r2["delta_brier3", "draws_above_zero"],
    100 * r2["train_unique", "mean"] / r2_patients, r2_failed_text, r2_top_lambda, nrow(r2_valid)),
  sprintf("- **B. Score transfer to two external cohorts.** A separate TCGA-trained clinical-plus-rank-expression ridge score (up to %d features, percentile ranks within a shared universe of %s symbols, age, collapsed grade and T category as clinical terms) was frozen and hashed before any target outcome was joined, then applied to deposited survival fields. TCGA training used %d patients (%d deaths). This differs from the %d patients in A because B needs grade and T category and A uses the stage-31 complete-case rules for age, sex, stage and grade. In E-MTAB-1980 (%d patients, %d deaths) concordance was %.4f for the clinical model and %.4f with the score, a paired change of %+.4f (95%% bootstrap percentile interval %+.4f to %+.4f, which includes zero). The deposited observation period is in months, and its time origin and the identity of its endpoint are unverified. In GSE29609 (%d patients, %d deaths) the as-deposited paired change was %+.4f (%+.4f to %+.4f). **Superseded by Round 3-B:** the orientation check below finds that this cohort's deposited sign is very probably inverted, so this value and its earlier reading as an assay-mismatch stress test are withdrawn. Its time unit and origin are also unverified. Both cohorts are small and were inspected in earlier stages, the intervals condition on the locked TCGA fits and are unadjusted for multiplicity, and exact accession overlap across cohorts was zero, which does not prove patient independence. This is not an external validation, and absolute-risk transfer was not attempted.",
    r2_fit$panel_size_limit, format(r2_universe, big.mark = ","), r2_tcga_train, r2_tcga$n_events_paired, r2_patients,
    r2_em$n_paired, r2_em$n_events_paired, tm("E-MTAB-1980", "clinical_c", "estimate"), tm("E-MTAB-1980", "augmented_c", "estimate"),
    tm("E-MTAB-1980", "delta_c", "estimate"), tm("E-MTAB-1980", "delta_c", "lower"), tm("E-MTAB-1980", "delta_c", "upper"),
    r2_gse$n_paired, r2_gse$n_events_paired, tm("GSE29609", "delta_c", "estimate"), tm("GSE29609", "delta_c", "lower"), tm("GSE29609", "delta_c", "upper")),
  sprintf("- **C. Decision curves on the saved three-year risks.** Net benefit at day 1,095 was computed for the six benchmark strategies plus treat-all and treat-none at six thresholds fixed in advance (0.05 to 0.30), with censoring weights shared across strategies and a paired patient bootstrap (1,000 draws, seed 2026122103). No model was refit, and the thresholds are illustrative analytic scenarios, not recommended cutoffs. Of the %d strategy-by-threshold contrasts against clinical, %d have 95%% intervals that exclude zero, %s, with no multiplicity adjustment. At 0.05 the clinical rule already flags %.1f%% of patients, close to treat-all, so those contrasts say little about discrimination. The largest contrast was %+.4f (%s at %.2f). Treat-all is below clinical at every threshold in point estimate. The intervals condition on the saved predictions and omit refitting and split uncertainty, and the saved risks underestimate three-year mortality in the highest clinical-risk third (see the absolute-risk audit above). A cap of 10 on the censoring weights left every point estimate unchanged. The data are one cohort and one horizon.",
    nrow(dc_con), nrow(dc_excl), dc_excl_text, 100 * dc_flag05, dc_top$delta_net_benefit, dc_label[[dc_top$strategy]], dc_top$threshold), "",
  "**Strength of evidence.** All three analyses reuse TCGA-KIRC, two previously inspected external cohorts, or predictions saved from Round 1. They are hypothesis-generating. Ridge ranks patients better than the clinical model in most refits and in the E-MTAB-1980 point estimate, but the refit percentile range and the E-MTAB interval include zero, the GSE29609 as-deposited result is superseded by Round 3-B and supports no reading either way, the refits show no improvement in absolute risk, and the net-benefit contrasts are small with most intervals including zero. The one-gene criterion still fails, and HYDRA's within-fold change remains unresolved. None of these analyses replaces the benchmark, tests the full selection procedure under refitting, or establishes transportability or clinical utility.", "",
  "**Future work (as stated after Round 2; Round 3 below partly addresses the first and third items).** A full selection-aware HYDRA refit with calibrated uncertainty, held-out institutions or plates, an untouched external cohort with independently verified patient identity and endpoint, absolute-risk transport with independent recalibration fitted inside each training set, and prospective evaluation of any intervention. These need further compute or data and are outside this work.", "",
  "### Round 2 commands and workflow flags", "",
  "Set `LC_ALL=C`. Stages 53 and 54 read the verified local TCGA counts and cohort files in place and use R 4.6.1, so run only one count-heavy R process at a time. Scratch data and per-draw checkpoints go under ignored `tmp/r2-*` directories, and the committed tables hold aggregate rows only. Seeds are 2026122101 (refit), 2026122102 (transfer) and 2026122103 (decision curve).", "",
  "```powershell", "$env:LC_ALL = 'C'", "$env:OMP_NUM_THREADS = '1'", "$env:OPENBLAS_NUM_THREADS = '1'",
  "Rscript analysis/tests/test_r2_refit.R", "Rscript analysis/53_r2_refit.R --draws 10 --output-dir tmp/r2-refit/pilot", "Rscript analysis/53_r2_refit.R",
  "Rscript analysis/tests/test_r2_transfer.R", "Rscript analysis/54_r2_transfer.R --smoke", "Rscript analysis/54_r2_transfer.R",
  "python analysis/r2_decision_curve.py", "python analysis/r2_curve_figure.py", "python analysis/r2_paper.py", "```", "",
  "A run of fewer than 100 draws must use `--output-dir`, so a pilot cannot overwrite the results tables. The full refit and transfer are opt-in pipeline stages:", "",
  "| Command | Runs |", "| --- | --- |",
  "| `.\\run_pipeline.ps1 -SkipInstall` | The standard pipeline. Round 2 contributes only the cached steps `r2_decision_curve.py`, `r2_curve_figure.py` and `r2_paper.py`, which reuse the saved refit and transfer tables. |",
  "| `.\\run_pipeline.ps1 -SkipInstall -R2Refit` | Adds `tests/test_r2_refit.R` and `53_r2_refit.R`, which refit the 250 bootstrap models from raw counts. |",
  "| `.\\run_pipeline.ps1 -SkipInstall -R2Transfer` | Adds `tests/test_r2_transfer.R` and `54_r2_transfer.R`, which refit the TCGA score and re-score both cohorts. |",
  "| `.\\run_pipeline.ps1 -R2Cached` | Only the three cached steps above, with no R, cohort inputs or provenance refresh. It rejects `-ForceDownload`, `-R2Refit` and `-R2Transfer`. |", "",
  "`-StartAt` resumes from a named step in any of these routes. After any of them, refresh the provenance records in the order given under Regeneration. `python analysis/r2_paper.py` writes `paper/r2_macros.tex` and `paper/r2_results.tex` from the saved aggregate tables, and `python analysis/r2_curve_figure.py` writes `paper/r2_curve_figure.tex`. Stage 53 reuses a saved per-draw record only when its specification, inputs, sources, package versions and cohort digest match. Stage 54 refits from the cached inputs on every run.", "",
  "## Round 3 exploratory analyses", "",
  "Round 3 followed a red-team review of the revised paper ([review](docs/R3_REDTEAM.md)). The analyses are post hoc relative to Rounds 1 and 2: TCGA-KIRC, E-MTAB-1980 and GSE29609 had already been inspected, and nothing here is confirmatory. Each specification was written before its full run, and each document records what had been seen first. A bootstrap pilot of the baselines package showed its comparative metrics before the full runs, so that specification was frozen before the full runs and not before every number was seen. The external package's orientation rule was written after the reviewer's survival-direction counts were known, and uses none of them. The refit's version 1.1 changed one runtime-fault rule before any comparative metric was read. Specifications, seeds and every caveat are in the [refit](docs/R3_FULL_REFIT.md), [external](docs/R3_EXTERNAL.md) and [baselines](docs/R3_BASELINES.md) documents. All three leave the HYDRA selection rule, the nested benchmark and the acceptance criterion unchanged, add no selection gate, make no clinical recommendation and support research use only.", "",
  sprintf("- **A. Selection-aware bootstrap refit of HYDRA.** The tumor-versus-normal differential expression, replication filter, survival gates, evidence-score selection and ridge tuning were rerun on each of %d patient bootstraps of the %d complete-case TCGA-KIRC patients and once on the full cohort; every fit was valid. The preregistered primary estimate, the Harrell optimism-corrected concordance difference (HYDRA minus clinical), is %+.4f (95%% location-shifted bootstrap interval %s, which %s). The .632+ estimate is %+.4f (%s) and the mean out-of-bag difference is %+.4f, with HYDRA ahead out of bag in %d of %d draws. The estimators disagree, and the preregistered one is the most favorable to HYDRA. None of the three corrected estimates pairs a point estimate of at least 0.01 with an interval above zero. The selected gene was unstable: %d different genes in %d draws, the most frequent in %d. Ridge on the same in-resample reproducible genes had a Harrell-corrected concordance difference of %+.4f (%s) and was ahead out of bag in %d of %d draws. Its three-year Brier difference was %+.4f (%s) by the Harrell estimator and %+.4f (%s) by .632+. The intervals come from %d draws, rest on tail percentiles that carry Monte Carlo error, and the location-shifted construction can undercover. The Round 4 extension of this refit supersedes these estimates (see Round 4). They condition on the fixed GEO tables and cover no other cohort, institution or platform.",
    r3_planned, r3_patients, rf("hydra_minus_clinical", "c", "harrell_optimism_corrected", "estimate"), rf_ci("hydra_minus_clinical", "c", "harrell_optimism_corrected"),
    zero(rf("hydra_minus_clinical", "c", "harrell_optimism_corrected", "interval_low"), rf("hydra_minus_clinical", "c", "harrell_optimism_corrected", "interval_high")),
    rf("hydra_minus_clinical", "c", "bootstrap_632plus", "estimate"), rf_ci("hydra_minus_clinical", "c", "bootstrap_632plus"),
    rf("hydra_minus_clinical", "c", "oob_mean", "estimate"), r3_hydra_oob_up, r3_planned,
    nrow(r3_chosen), r3_planned, max(r3_chosen$draws_selected),
    rf("ridge_minus_clinical", "c", "harrell_optimism_corrected", "estimate"), rf_ci("ridge_minus_clinical", "c", "harrell_optimism_corrected"), r3_ridge_oob_up, r3_planned,
    rf("ridge_minus_clinical", "brier3", "harrell_optimism_corrected", "estimate"), rf_ci("ridge_minus_clinical", "brier3", "harrell_optimism_corrected"),
    rf("ridge_minus_clinical", "brier3", "bootstrap_632plus", "estimate"), rf_ci("ridge_minus_clinical", "brier3", "bootstrap_632plus"), r3_planned),
  sprintf("- **B1. Untouched-cohort evaluation and harmonization.** The Round 2 locked score, frozen and hashed before any CPTAC-3 data were obtained, was evaluated once, as specified beforehand, in CPTAC-3 clear cell RCC from the GDC (%d patients, %d deaths after the exclusions in the [flow table](results/tables/r3_external_cptac3_flow.csv); zero patient overlap with TCGA-KIRC). Clinical concordance was %.4f and %.4f with the expression score, a paired change of %+.4f (95%% bootstrap percentile interval %s, which %s). The two secondary harmonization checks gave the same point estimate (intervals %s and %s). This is an untouched-cohort evaluation within this repository, not independent clinical validation: it has few events, its follow-up fields are GDC fields not verified against source protocols, two GDC workflow versions are mixed, and the case mix is a proteogenomic series. A second public cohort (Dartmouth, GSE337928) records no T category and covers only part of the model's gene universe, so it was scored under documented departures from the locked contract. With T omitted the paired change was %+.4f (%s; %d patients, %d events), and with AJCC stage III/IV as a stand-in for T it was %+.4f (%s; %d patients, %d events). Both intervals include zero, and these are transport probes, not validations. Cohort-level within-gene rank alignment (H1) and z-scoring (H2) were specified beforehand and evaluated in full. They moved the panel features onto the locked scale (mean absolute panel-feature mean %.3f in GSE29609 before and %.4f after H1, in units of the locked SD) but did not improve transfer over the sign-corrected rank score, and left E-MTAB-1980 essentially unchanged (%+.4f under H1 against %+.4f under the reproduced Round 2 score). Harmonized scores depend on the other patients in a cohort and cannot be computed for a single patient. The panel's co-expression structure agreed less well with TCGA-KIRC in GSE29609 (%.2f) than in E-MTAB-1980 (%.2f) or CPTAC-3 (%.2f). All %d evaluated outcome cells are reported; Round 3 adjusted none of them for multiplicity (Round 4 does so retrospectively). A search of GEO, BioStudies, cBioPortal, GDC, PDC and ICGC logged %d candidates ([log](results/tables/r3_external_search_log.csv)).",
    xm(cp, "delta_c", "n"), xm(cp, "delta_c", "events"), xm(cp, "clinical_c", "estimate"), xm(cp, "augmented_c", "estimate"), xm(cp, "delta_c", "estimate"), xm_ci(cp),
    zero(xm(cp, "delta_c", "lower"), xm(cp, "delta_c", "upper")), xm_ci("CPTAC-3|as_deposited|H1"), xm_ci("CPTAC-3|as_deposited|H2"),
    xm(d1, "delta_c", "estimate"), xm_ci(d1), xm(d1, "delta_c", "n"), xm(d1, "delta_c", "events"),
    xm(d2, "delta_c", "estimate"), xm_ci(d2), xm(d2, "delta_c", "n"), xm(d2, "delta_c", "events"),
    x_diag["GSE29609|flipped|H0", "mean_abs_feature_mean"], x_diag["GSE29609|flipped|H1", "mean_abs_feature_mean"],
    xm(e_h1, "delta_c", "estimate"), xm(e_h0, "delta_c", "estimate"),
    x_diag["GSE29609|flipped|H1", "panel_correlation_agreement"], x_diag["E-MTAB-1980|as_deposited|H1", "panel_correlation_agreement"],
    x_diag["CPTAC-3|as_deposited|H1", "panel_correlation_agreement"], r3_cell_count, nrow(x_search)),
  sprintf("- **B2. GSE29609 orientation (supersedes the earlier GSE29609 results).** A red-team review suspected that GSE29609's expression values are sign-inverted. A rule written before any GSE29609 survival evaluation in this package used the sample record, the raw Agilent files, and expression-versus-grade and expression-versus-T associations against two references. It read no survival field. The deposited sample record describes the values as tumor over pooled reference, and the raw-file reference-channel test was inconclusive. The genome-wide association of expression with grade in GSE29609 correlates %.3f with E-MTAB-1980 and %.3f with TCGA-KIRC, against %+.3f between those two references, and the median grade correlation of the pre-registered proliferation markers is %+.3f in GSE29609 against %+.3f in E-MTAB-1980 and %+.3f in TCGA-KIRC. The rule therefore decided, on that one line of evidence, that the deposited sign is inverted. The deposit and the data conflict and the cause could not be determined here, so the orientation is **inferred from data and not confirmed by the data submitters**. As deposited, the locked score's paired change was %+.4f (%s). With the inferred sign it is %+.4f (%s) with the unharmonized score and %+.4f (%s) under the pre-registered primary harmonization. Every sign-corrected interval includes zero, with %d deaths, so GSE29609 supports neither a gain nor a loss. **The earlier GSE29609 numbers are superseded:** the Round 2 transfer change, the survival-direction agreement counts, the hazard ratios and opposite-direction statements from stages 13, 24 and 46, and the GSE29609 rows of the candidate ledger were computed on the deposited sign and have not been recomputed. The E-MTAB-1980 and TCGA-KIRC results are not affected.",
    xo("O3_grade_GSE29609_vs_E-MTAB-1980"), xo("O3_grade_GSE29609_vs_TCGA-KIRC"), xo("O3_control_grade_Emtab_vs_TCGA"),
    gmarker("GSE29609"), gmarker("E-MTAB-1980"), gmarker("TCGA-KIRC"),
    xm(g_dep, "delta_c", "estimate"), xm_ci(g_dep), xm(g_flip0, "delta_c", "estimate"), xm_ci(g_flip0), xm(g_flip1, "delta_c", "estimate"), xm_ci(g_flip1),
    xm(g_flip1, "delta_c", "events")),
  sprintf("- **C. Established-score and stage/grade baselines.** On the same patients, folds and endpoint as the stage-31 benchmark, pooled Harrell C was %.4f for AJCC stage alone, %.4f for stage and grade, and %.4f for age, sex, stage and grade. %s could not be computed because tumor size, necrosis and performance status are absent from the TCGA-KIRC files, and the two models fitted on the components that do exist are not those scores. Adding ridge-penalized expression (the Round 2 reduced pipeline) to the same covariates changed concordance by %s, %s and %s (95%% patient-bootstrap intervals conditional on the out-of-fold predictions; over age, sex, stage and grade the interval %s). Across the %d covariate sets the concordance interval excludes zero for %d, and the three-year Brier interval includes zero for %d. The stored stage-31 HYDRA arm minus the age, sex, stage and grade model was %+.4f (%s).",
    b_sum["stage_only", "mean_c"], b_sum["stage_grade", "mean_c"], b_sum["clinical_full", "mean_c"], b_pub_names,
    bi_text("stage_only"), bi_text("stage_grade"), bi_text("clinical_full"), zero(bi("clinical_full", "delta_c_ci_low"), bi("clinical_full", "delta_c_ci_high")),
    b_layer2_n, b_c_excl, b_brier_incl, b_hyd$delta_c, ci4(b_hyd$delta_c_ci_low, b_hyd$delta_c_ci_high)), "",
  "**Strength of evidence, Round 3.** The refit gives no HYDRA estimate that combines a worthwhile point estimate with an interval above zero, while ridge on the same genes improves concordance under every estimator. In the untouched CPTAC-3 cohort the locked score's interval excludes zero, but it rests on few events, one comparison and a case mix that is not unbiased, and the intervals for E-MTAB-1980, Dartmouth and the sign-corrected GSE29609 include zero. The orientation finding removes GSE29609 as evidence in either direction until its sign is confirmed with the data submitters. Expression adds less concordance over stronger clinical baselines than over weaker ones. All intervals are conditional on what each document states, none of the intervals is adjusted for multiplicity, and nothing here establishes transportability or clinical utility.", "",
  "### Round 3 commands and workflow flags", "",
  sprintf("Set `LC_ALL=C`, and run only one count-heavy R process at a time. Downloads, per-patient scores, count matrices and per-draw records go under ignored `tmp/r3-*` directories, and the committed tables hold aggregate rows only. Seeds are %d (refit and orientation bootstrap), %d (external bootstraps) and 20260756 (baseline bootstrap). The external route needs the locked Round 2 model that `-R2Transfer` writes to `tmp/r2-transfer/locked_model.rds`.", unique(r3_sum$seed), unique(x_met$seed)), "",
  "```powershell", "$env:LC_ALL = 'C'", "$env:OMP_NUM_THREADS = '1'", "$env:OPENBLAS_NUM_THREADS = '1'",
  "Rscript analysis/tests/r3_full_refit_test.R", "Rscript analysis/r3_full_refit.R --draws 5 --workers 3 --output-dir tmp/r3-full-refit/pilot", "Rscript analysis/r3_full_refit.R --workers 2",
  "Rscript analysis/tests/test_r3_baselines.R", "Rscript analysis/r3_baselines.R --workers 2",
  "python -I analysis/r3_external_download_cptac3.py", "python -I analysis/r3_external_download_dartmouth.py", "python -I analysis/r3_external_gse29609_channels.py",
  "Rscript analysis/tests/test_r3_external.R", "Rscript analysis/r3_external_orientation.R", "Rscript analysis/r3_external_run.R", "```", "",
  "A refit run of fewer than the planned draws must use `--output-dir` and writes only a status table. The three routes are opt-in pipeline stages:", "",
  "| Command | Runs |", "| --- | --- |",
  "| `.\\run_pipeline.ps1 -SkipInstall -R3FullRefit` | Adds `tests/r3_full_refit_test.R` and `r3_full_refit.R` (two workers), the selection-aware bootstrap refit. |",
  "| `.\\run_pipeline.ps1 -SkipInstall -R3Baselines` | Adds `tests/test_r3_baselines.R` and `r3_baselines.R`, the stage and grade baselines with and without expression. |",
  "| `.\\run_pipeline.ps1 -SkipInstall -R2Transfer -R3External` | Adds the CPTAC-3, Dartmouth and raw GSE29609 downloads (isolated Python), `tests/test_r3_external.R`, the orientation check and the external evaluation. `-R2Transfer` can be omitted if `tmp/r2-transfer/locked_model.rds` exists. |",
  "| `.\\run_pipeline.ps1 -R2Cached` | Rejects `-R3FullRefit`, `-R3External`, `-R3Baselines` and the Round 4 switches, as well as the Round 2 flags. |", "",
  "`analysis/r3_external_search.py` is a dated network snapshot of the cohort search and belongs to no route. A default run reuses the saved `results/tables/r3_*.csv` tables and runs `python analysis/paper_round3.py`, which writes `paper/r3_*.tex` and `results/tables/gse29609_orientation_views.csv` from them. `-StartAt` works in every route. After any of them, refresh the provenance records in the order given under Regeneration.", "",
  "## Round 4 exploratory analyses", "",
  "Round 4 adds the analyses in the [frozen specification](docs/R4_SPEC.md): a longer refit, matched and random-gene nulls, censoring-aware metrics, M0 and alternative endpoints, patient-pair ranking changes, external precision with one more cohort, and a multiplicity audit. Each package's open parameters are recorded as dated amendments. **All of it is exploratory**, because the existing results had been inspected. It leaves the HYDRA selection rule and the failed prediction criterion unchanged, gives no clinical recommendation and supports research use only.", "",
  sprintf("- **Selection-aware refit, %s draws** (supersedes the %s-draw Round 3 refit). The Harrell optimism-corrected concordance difference against the clinical model is %s for HYDRA, which includes zero, and %s for ridge; .632+ gives %s and %s. The first %s draws and %d rerun draws reproduced row by row. Selection was unstable: %s different genes were chosen, and the full-cohort choice, %s, in %s of draws.",
    num(q_draws), num(r3_planned), q_text("hydra_minus_clinical", "harrell_optimism_corrected"), q_text("ridge_minus_clinical", "harrell_optimism_corrected"),
    q_text("hydra_minus_clinical", "bootstrap_632plus"), q_text("ridge_minus_clinical", "bootstrap_632plus"), num(nrow(q_pre)), nrow(q_rerun),
    num(q_stat("distinct_selected_genes")), q_full$symbol, pc(q_full$selection_frequency_500)),
  sprintf("- **Null comparisons.** In E-MTAB-1980 the 22-gene list is supported more often than uniformly drawn gene lists (%d of %d primary comparisons with unadjusted p < 0.05), but **not more often than lists matched on TCGA expression and survival strength** (%d of %d below 0.05 across both pools and all three cohort orientations). The random-panel result is also null on the primary metric: ridge on the eligible panel gained %+.4f in concordance over the clinical model, against a mean of %+.4f for random panels of the same size, with %d of %d random panels at least as good (plus-one p %.3f). Secondary Brier and within-fold results favor the eligible panel by little.",
    sum(n_uni$p_upper < 0.05), nrow(n_uni), sum(n_mat$p_upper < 0.05), nrow(n_mat), np("mean_delta_c", "observed"), np("mean_delta_c", "null_mean"),
    np("mean_delta_c", "n_null_ge"), np("mean_delta_c", "null_draws"), np("mean_delta_c", "p_better_tail")),
  sprintf("- **Censoring-aware metrics** (saved predictions). For HYDRA, %d of %d Uno C and AUC differences against clinical have intervals that include zero. At three years Uno C changes by %s for HYDRA and %s for ridge. Every TCGA calibration slope point estimate is below 1 (%.2f to %.2f).",
    m_incl(m_hyd), nrow(m_hyd), m_c3("hydra"), m_c3("ridge_eligible"), min(m_tcga_slope$estimate), max(m_tcga_slope$estimate)),
  sprintf("- **M0 disease and other endpoints.** In %s documented M0 patients (%s deaths), refitted ridge minus refitted clinical concordance is %s and HYDRA minus clinical %s. The disease-specific and progression-free ridge refits are suppressed, because %s and %s failed.",
    num(one(e_flow, e_flow$flow == "m0" & e_flow$step == "included: documented pathologic M0", "patients")), num(one(e_flow, e_flow$flow == "m0" & e_flow$step == "included: documented pathologic M0", "os_deaths")),
    e_text(e_m0("ridge")), e_text(e_m0("hydra")), e_failed("dss"), e_failed("pfi")),
  sprintf("- **Patient-pair ranking changes.** Of %s comparable pairs, under the 80%% rule HYDRA has %s consistently; ridge has %s. Recurrence shows that a change is tied to the two patients, not that it is right, and the permutation reference is descriptive.",
    num(ov("hydra", "comparable_pairs")), o_text("hydra"), o_text("ridge")),
  sprintf("- **External evidence.** In RECA-EU (%s patients, %s deaths) the locked score's concordance change is %+.4f (%+.4f to %+.4f), which includes zero. The CPTAC-3 change of %+.4f has a 10,000-draw interval of %+.4f to %+.4f. In a scenario simulation at that cohort size, the interval excluded zero with probability %.2f for a true gain of 0.025 and %.2f for 0.05. This is a design analysis under stated assumptions, not a power statement about the observed estimate.",
    num(z_e("n")), num(z_e("deaths")), z_e("estimate"), z_e("lower"), z_e("upper"), z_c("estimate"), z_c("lower"), z_c("upper"), z_p(0.025), z_p(0.05)),
  sprintf("- **Multiplicity audit.** %s contrasts were tested in %d Holm families: %s have unadjusted p < 0.05 and %s remain below 0.05 after adjustment. In the %s external transfer contrasts, %s are nominally significant and %s survives. The CPTAC-3 primary contrast has Holm p %.2f. %s of %s refit contrasts survive. A further %s Round 3 baseline contrasts have intervals but no test.",
    num(i_total$contrasts), nrow(i_sum), num(i_total$nominal_p_below_05), num(i_total$holm_p_below_05),
    num(i_ext$contrasts), num(i_ext$nominal_p_below_05), num(i_ext$holm_p_below_05), i_cp, num(i_refit$holm_p_below_05), num(i_refit$contrasts), num(i_untested$contrasts)), "",
  "**Multiplicity caveat.** The audit is retrospective: families were defined after the estimates were known, and adjustment is within a family only, so the error rate across families and across rounds is not controlled. Surviving adjustment does not make a result confirmatory, and the intervals quoted above are unadjusted. Tests hold fitted models fixed except the refit contrasts.", "",
  "### Round 4 commands and workflow flags", "",
  "Each route is opt-in and runs the package's `test.R` and `run.R` with a C locale and single-threaded BLAS; a default run reuses the saved `results/tables/r4_*.csv` tables. Run times are approximate, from the machine used here.", "",
  "| Switch (after `.\\run_pipeline.ps1 -SkipInstall`) | Needs | Approximate time |", "| --- | --- | --- |",
  "| `-R4Refit` | the Round 3 refit records (`-R3FullRefit`) | 26 h with two workers, including interruptions; resumable |",
  "| `-R4Reordering` | the `-R4Refit` outputs | 13 min |",
  "| `-R4Nulls` | the stored benchmark and cohort inputs | about 6.5 h wall with the two-worker `analysis/r4/nulls/launch.ps1`; this route fits in one process, about 16 CPU-hours |",
  "| `-R4Metrics` | Round 3 score files (`-R3External`) | 4 min |",
  "| `-R4Endpoints` | the stored benchmark; network access once | 3.5 h with two workers; resumable |",
  "| `-R4External` | `-R2Transfer` and `-R3External` outputs; network access once | 1 h |",
  "| `-R4Inference` | `-R3External`, `-R4Nulls` and `-R4Endpoints` outputs; run last | 2 min |", "",
  "`-ListSteps` prints the stages a set of switches would run, after the input checks, and runs nothing. `-R2Cached` rejects every Round 4 switch. When `analysis/paper_round4.py` is present the pipeline runs it after `paper_round3.py`.", "",
  "## Regeneration", "",
  "From the repository root, using R 4.6.1, the locked local R library, Python, Chrome/Edge for SVG export, and MiKTeX:", "",
  "```powershell", ".\\run_pipeline.ps1 -SkipInstall", ".\\build_paper.ps1", "```", "",
  "The build rewrites the PDF and appends to the command log, so the pipeline's provenance records are stale afterwards. Refresh them in this order, using the R 4.6.1 `Rscript`:", "",
  "```powershell", "python analysis/41_review_claim_audit.py", "python analysis/42_review_artifact_manifest.py", "Rscript analysis/18_write_manifest.R", "Rscript analysis/12_validate_outputs.R", "```", "",
  "The Round 2 flags (`-R2Refit`, `-R2Transfer`, `-R2Cached`) and Round 3 flags (`-R3FullRefit`, `-R3External`, `-R3Baselines`) and the Round 4 flags are described in the Round 2, Round 3 and Round 4 sections above. Stage 41 checks the manuscript's claim links, citations, and counts, and updates the command table in the validation record. Stage 42 rebuilds the artifact inventory, stage 18 hashes the final files, and stage 12 checks those hashes. The [artifact source map](docs/REVIEW_ARTIFACT_SOURCES.md) explains why the inventory and manifest come last. These checks establish traceability, not scientific or clinical validity.", "",
  "The pipeline validates cached public input hashes before analysis. Primary and benchmark checkpoints are reused only when recorded source/input signatures match. The normalization audit preserved original outputs, reproduced all original primary predictions before correcting test transforms, and required fresh benchmark fits. Stage 44's historical migration does not authorize reuse across this preprocessing change. `-ForceDownload` refreshes inputs and is a new retrieval, not reproduction from the saved inputs. Leave several gigabytes of free disk space for atomic DESeq2 cache writes and Windows paging.", "",
  "Full regeneration requires local cohort inputs. The [source provenance table](results/tables/source_provenance.csv) lists public dataset locations, and the [artifact source map](docs/REVIEW_ARTIFACT_SOURCES.md) identifies the inputs each stage needs. The Python audits use the saved benchmark prediction CSV and write aggregate outputs.", "",
  "After a failed stage has been repaired and successfully rerun, `-StartAt analysis/11_hardening_outputs.R` can resume from that named stage; prior outputs must already be validated. [Validation record](docs/REVIEW_VALIDATION.md) distinguishes failures, retries, and cache checks from scientific results.", "",
  "Stage 33 can reuse a complete permutation result only when source, inputs, first-repeat caches, R/package versions, and resampling count match its recorded signature. Cached resampling results are identified in the execution log.", "",
  "The submitted commit is `1f345735013853f3a3c09a088475fc177329369f`, preserved under `icbinb-bio-2026-submitted`. The revision branch is `icbinb-review-improvements`. AI assisted this development draft; author verification is required before submission. No clinical decision or patient benefit was evaluated.", "",
  "## License", "",
  "The code and the aggregate tables in this repository are released under the [MIT License](LICENSE). The cohort data the analyses read are public datasets under their own terms (see the [source provenance table](results/tables/source_provenance.csv)); they are not redistributed here. The license covers the software, not any claim about clinical use, which is not supported.", "",
  "## Citation", "",
  "If you use this software or its derived results, please cite it with the metadata in [CITATION.cff](CITATION.cff); GitHub offers a ready-made citation from that file. The work is for research use only."
)
writeBin(charToRaw(paste0(paste(lines, collapse = "\n"), "\n")), "README.md")
message("README regenerated from audited result tables.")
