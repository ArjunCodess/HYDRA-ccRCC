# Tests for the Round 3 baselines. Synthetic checks run anywhere; the last section
# needs the stored benchmark and local TCGA clinical table.
source("analysis/00_config.R")
source("analysis/functions/io.R")
source("analysis/functions/tcga_metadata.R")
source("analysis/functions/nested_benchmark.R")
source("analysis/functions/r2_refit.R")
source("analysis/functions/r3_baselines_spec.R")
source("analysis/functions/r3_baselines_data.R")
source("analysis/functions/r3_baselines_fit.R")
source("analysis/functions/r3_baselines_eval.R")
suppressPackageStartupMessages(library(survival))

near <- function(a, b, tolerance = 1e-10) {
  length(a) == length(b) && all(is.finite(a), is.finite(b)) && max(abs(a - b)) < tolerance
}
fails <- function(expression, pattern) {
  message <- tryCatch({
    force(expression)
    NA_character_
  }, error = conditionMessage)
  !is.na(message) && grepl(pattern, message)
}
passed <- function(name) message("ok: ", name)

spec <- r3_spec()
models <- r3_models()
stopifnot(spec$bootstrap_draws == 1000L, spec$bootstrap_seed_offset == 31L, spec$inner_seed == 2026122201L,
          all(models$model_id %in% c("stage_only", "grade_only", "stage_grade", "leibovich_like", "ssign_like",
                                     "clinical_full")))
published <- r3_published_scores()
stopifnot(all(published$point_table_verified == "no"), all(grepl("^not computable", published$status)))
passed("specification fixed and no published score is claimed")

# ---- covariate coding -----------------------------------------------------------
raw <- data.frame(
  submitter_id = sprintf("P%d", 1:8), os_time = c(100, 200, 300, 400, 500, 600, 700, 800),
  os_event = c(1, 0, 1, 0, 1, 0, 1, 0), age_at_diagnosis = 365.25 * c(50, 60, 55, 65, 70, 45, 52, 58),
  gender = c("male", "female", "male", "female", "male", "female", "male", "female"),
  ajcc_pathologic_stage = c("Stage I", "Stage II", "Stage III", "Stage IV", "Stage I", "Stage II", "Stage III", "Stage IV"),
  tumor_grade = c("G1", "G2", "G3", "G4", "GX", NA, "G3", "G2"),
  ajcc_pathologic_t = c("T1a", "T1b", "T2", "T3a", "T3", "T4", "T2b", "T1"),
  ajcc_pathologic_n = c("N0", "N1", "NX", "NX", "N0", "N1", "NX", "N0"),
  ajcc_pathologic_m = c("M0", "M1", "MX", NA, "M0", "M0", "M1", "MX"),
  stringsAsFactors = FALSE)
frame <- r3_covariate_frame(raw, spec$levels)
stopifnot(identical(as.character(frame$pT), c("T1", "T1", "T2", "T3", "T3", "T4", "T2", "T1")),
          identical(as.character(frame$pN), c("Not N1", "N1", "Not N1", "Not N1", "Not N1", "N1", "Not N1", "Not N1")),
          identical(frame$pN_raw, c("N0", "N1", "NX", "NX", "N0", "N1", "NX", "N0")),
          identical(as.character(frame$pM), c("Not M1", "M1", "Not M1", "Not M1", "Not M1", "Not M1", "M1", "Not M1")),
          identical(frame$pM_raw, c("M0", "M1", "MX", "missing", "M0", "M0", "M1", "MX")),
          identical(as.character(frame$grade3), c("G1-2", "G1-2", "G3", "G4", NA, NA, "G3", "G1-2")),
          identical(as.character(frame$grade), c("Low grade", "Low grade", "High grade", "High grade", NA, NA,
                                                  "High grade", "Low grade")),
          levels(frame$grade)[1] == "High grade")
passed("NX and MX stay distinguishable and T sub-stages collapse to T1-T4")
bad <- raw
bad$ajcc_pathologic_t[1] <- "T9"
stopifnot(identical(as.character(r3_covariate_frame(bad, spec$levels)$pT[1]), NA_character_))
passed("an unreadable T category becomes missing, not a guess")

# ---- level check ----------------------------------------------------------------
synthetic_patients <- function(n, seed) {
  set.seed(seed)
  p <- data.frame(
    patient_barcode = sprintf("S%03d", seq_len(n)), sample_barcode = sprintf("S%03d-01", seq_len(n)),
    age = runif(n, 35, 85),
    sex = factor(sample(spec$levels$sex, n, TRUE), spec$levels$sex),
    stage = factor(sample(spec$levels$stage, n, TRUE), spec$levels$stage),
    grade = factor(sample(spec$levels$grade, n, TRUE), spec$levels$grade),
    grade3 = factor(sample(spec$levels$grade3, n, TRUE), spec$levels$grade3),
    pT = factor(sample(spec$levels$pT, n, TRUE), spec$levels$pT),
    pN = factor(sample(spec$levels$pN, n, TRUE, prob = c(0.8, 0.2)), spec$levels$pN),
    pM = factor(sample(spec$levels$pM, n, TRUE, prob = c(0.8, 0.2)), spec$levels$pM))
  risk <- 0.4 * as.integer(p$stage) + 0.5 * as.integer(p$grade3) + 0.6 * (p$pM == "M1") + 0.03 * p$age
  death <- rexp(n, exp(risk - mean(risk))) * 1000
  censor <- runif(n, 300, 2500)
  p$os_time <- pmax(10, ceiling(pmin(death, censor)))
  p$os_event <- as.integer(death <= censor)
  p
}
sp <- synthetic_patients(240, 11)
stopifnot(r3_check_levels(sp, seq_len(240), "stage + grade3 + pT + pN + pM", "toy"))
no_death <- sp
no_death$os_event[no_death$stage == "Stage II"] <- 0L
stopifnot(fails(r3_check_levels(no_death, seq_len(240), "stage", "toy fit"), "level_without_death in the toy fit: stage=Stage II"))
only_some <- which(sp$pN == "N1")
sp_rows <- setdiff(seq_len(240), only_some)  # N1 absent entirely: also has no death
stopifnot(fails(r3_check_levels(sp, sp_rows, "pN", "toy"), "pN=N1 \\(0 patients\\)"))
stopifnot(r3_check_levels(no_death, seq_len(240), "grade", "age is skipped"))
passed("a level without a death, absent or all-censored, fails by name")

# ---- benchmark container for synthetic data -----------------------------------
make_benchmark <- function(patients, repeats = 2L, seed = 5) {
  n <- nrow(patients)
  folds <- do.call(rbind, lapply(seq_len(repeats), function(r) {
    f <- with_random_seed(seed + r, event_stratified_folds(patients$os_event, 5L))
    data.frame(repeat_id = r, patient_index = seq_len(n), fold = f)
  }))
  list(patients = patients, folds = folds, repeats = seq_len(repeats))
}
bench <- make_benchmark(sp)

# ---- layer 1: training-only fits ---------------------------------------------
rows <- r3_fold_rows(bench, 1L, 2L)
stopifnot(length(intersect(rows$train, rows$test)) == 0L, length(c(rows$train, rows$test)) == 240L)
base <- r3_fit_covariate_fold(sp, rows, "stage + grade3 + pT + pN + pM", spec$horizon)
changed <- sp
changed$os_time[rows$test] <- rev(changed$os_time[rows$test]) + 5
changed$os_event[rows$test] <- 1L - changed$os_event[rows$test]
again <- r3_fit_covariate_fold(changed, rows, "stage + grade3 + pT + pN + pM", spec$horizon)
stopifnot(identical(base$prediction$lp, again$prediction$lp), identical(base$prediction$risk3, again$prediction$risk3))
direct <- coxph(Surv(os_time, os_event) ~ stage + grade3 + pT + pN + pM, data = sp[rows$train, ])
risk <- cox_risk(direct, sp[rows$test, ], spec$horizon)
stopifnot(near(base$prediction$lp, risk$lp), near(base$prediction$risk3, risk$risk3),
          identical(base$prediction$patient_index, rows$test))
passed("layer 1 predictions use training rows only and match coxph with the stage-31 risk code")

layer1 <- r3_run_covariate_layer(bench, models, spec)
stopifnot(all(layer1$audit$status == "ok"), nrow(layer1$audit) == 6 * 2 * 5,
          nrow(layer1$predictions) == 6 * 2 * 240)
failing <- sp
failing$os_event[failing$stage == "Stage IV"] <- 0L
failed <- r3_run_covariate_layer(make_benchmark(failing), models[models$model_id == "stage_only", ], spec)
stopifnot(all(failed$audit$status == "failed"), all(grepl("level_without_death", failed$audit$reason)),
          is.null(failed$predictions))
passed("every model, repeat and fold is fitted, and a failed fold keeps a named reason")

# ---- scoring ------------------------------------------------------------------
set.seed(3)
n <- 240
sc_time <- ceiling(sp$os_time / 25) * 25  # ties
arm_a <- rnorm(n)
arm_b <- arm_a + rnorm(n, 0, 0.5)
long <- do.call(rbind, lapply(c("a", "b"), function(arm) do.call(rbind, lapply(1:2, function(r) {
  lp <- if (arm == "a") arm_a else arm_b
  data.frame(patient_index = seq_len(n), arm = arm, repeat_id = r, fold = bench$folds$fold[bench$folds$repeat_id == r],
             lp = lp + r * 0.01, risk3 = plogis(lp - 1))
}))))
tied <- sp
tied$os_time <- sc_time
arrays <- r3_arrays(tied, long, c("a", "b"), 1:2, bench$folds)
metrics <- r3_repeat_metrics(arrays, spec$horizon)
for (r in 1:2) for (arm in c("a", "b")) {
  ref <- score_one(sc_time, tied$os_event, arrays[[r]]$lp[, arm], arrays[[r]]$risk[, arm], spec$horizon)
  row <- metrics[metrics$repeat_id == r & metrics$arm == arm, ]
  stopifnot(near(row$c, ref$c, 1e-14), near(row$brier3, ref$brier3, 1e-14), near(row$calibration_slope, ref$calibration_slope, 1e-12))
}
stopifnot(all(metrics$c_within_fold > 0.4 & metrics$c_within_fold < 1))
passed("the shared-weight scorer equals score_one, with tied times")

dup <- long
dup$patient_index[1] <- 2L
stopifnot(fails(r3_arrays(tied, dup, c("a", "b"), 1:2, bench$folds), "exactly once"))
passed("an arm that duplicates or drops a patient is rejected")

# ---- bootstrap ----------------------------------------------------------------
small <- spec
small$bootstrap_draws <- 12L
w1 <- r3_bootstrap_weights(tied, small, RESAMPLING$seed)
set.seed(99)
w2 <- r3_bootstrap_weights(tied, small, RESAMPLING$seed)
stopifnot(identical(w1, w2), all(colSums(w1) == n))
direct_draws <- with_random_seed(RESAMPLING$seed + 31L, {
  vapply(1:12, function(d) as.integer(table(factor(sample(tied$patient_barcode, n, replace = TRUE),
                                                    levels = tied$patient_barcode))), integer(n))
})
stopifnot(identical(w1, direct_draws))
passed("bootstrap multiplicities equal the stage-31 construction and ignore the global stream")

boot1 <- r3_bootstrap(arrays, w1, spec$horizon, 1L)
manual <- vapply(1:3, function(d) {
  idx <- rep(seq_len(n), w1[, d])
  mean(vapply(1:2, function(r) score_one(tied$os_time[idx], tied$os_event[idx], arrays[[r]]$lp[idx, "a"],
                                         arrays[[r]]$risk[idx, "a"], spec$horizon)$c, numeric(1)))
}, numeric(1))
stopifnot(near(boot1[1:3, "a", "c"], manual, 1e-12))
boot2 <- r3_bootstrap(arrays, w1, spec$horizon, 2L)
stopifnot(identical(boot1, boot2))
passed("bootstrap scores match score_one on expanded rows and do not depend on the worker count")

pairs <- data.frame(comparison = "x", comparator = c("a", "a"), reference = c("a", "b"), stringsAsFactors = FALSE)
paired <- r3_paired_table(metrics, boot1, pairs, small)
stopifnot(paired$delta_c[1] == 0, paired$delta_c_ci_low[1] == 0, paired$delta_c_ci_high[1] == 0,
          paired$delta_brier3[1] == 0, paired$bootstrap_draws[1] == 12L,
          near(paired$delta_c[2], mean(metrics$c[metrics$arm == "a"]) - mean(metrics$c[metrics$arm == "b"])),
          paired$delta_c_ci_low[2] <= paired$delta_c_ci_high[2])
passed("paired differences against themselves are exactly zero")

# ---- layer 2 on a synthetic cohort ----------------------------------------------
n_genes <- 60
set.seed(21)
signal <- as.numeric(scale(as.integer(sp$stage) + rnorm(240)))
log_cpm <- matrix(rnorm(n_genes * 240, 5, 1), n_genes, 240,
                  dimnames = list(sprintf("ENSG%03d.1", seq_len(n_genes)), sp$patient_barcode))
log_cpm[1:5, ] <- log_cpm[1:5, ] + rep(signal, each = 5) * 0.6
cohort <- list(patients = sp, log_cpm = log_cpm, detected = log_cpm > 0, genes_measured = n_genes)
tiny <- r2_spec()
tiny$max_genes <- 20L
tiny$lambda <- 10^seq(1, -1, length.out = 4L)
tiny_spec <- spec
two <- models[models$model_id %in% c("stage_only", "clinical_full"), ]
fold_a <- r3_expression_fold(cohort, bench, two, 1L, 3L, tiny_spec, tiny)
fold_b <- r3_expression_fold(cohort, bench, two, 1L, 3L, tiny_spec, tiny)
stopifnot(identical(fold_a, fold_b))
test_rows <- r3_fold_rows(bench, 1L, 3L)$test
stopifnot(nrow(fold_a$predictions) == 2 * 2 * length(test_rows),
          setequal(fold_a$predictions$arm, c("ref_stage_only", "expr_stage_only", "ref_clinical_full", "expr_clinical_full")),
          all(fold_a$audit$status == "ok"), all(fold_a$audit$lambda %in% tiny$lambda),
          all(fold_a$audit$max_kkt < tiny$kkt_tolerance))
# Held-out outcomes and expression never enter a fit.
perturbed <- cohort
perturbed$patients$os_time[test_rows] <- rev(perturbed$patients$os_time[test_rows]) + 1
perturbed$patients$os_event[test_rows] <- 1L - perturbed$patients$os_event[test_rows]
perturbed_bench <- bench
perturbed_bench$patients <- perturbed$patients
fold_p <- r3_expression_fold(perturbed, perturbed_bench, two, 1L, 3L, tiny_spec, tiny)
stopifnot(identical(fold_p$predictions, fold_a$predictions), identical(fold_p$audit$lambda, fold_a$audit$lambda))
passed("layer 2 is deterministic and held-out outcomes cannot change a prediction")

# The reference arm is the unpenalized covariate model.
ref_rows <- fold_a$predictions[fold_a$predictions$arm == "ref_stage_only", ]
train <- r3_fold_rows(bench, 1L, 3L)$train
fit_ref <- coxph(Surv(os_time, os_event) ~ stage, data = sp[train, ], ties = "efron")
stopifnot(near(ref_rows$lp - mean(ref_rows$lp), predict(fit_ref, sp[test_rows, ], type = "lp") -
                 mean(predict(fit_ref, sp[test_rows, ], type = "lp")), 1e-8))
passed("the layer 2 reference arm is the Efron Cox model on the same covariates")

# A level without a death in an inner split fails before any fit.
starved <- cohort
starved$patients$os_event[starved$patients$pT == "T4"] <- 0L
starved_bench <- bench
starved_bench$patients <- starved$patients
stopifnot(fails(r3_expression_fold(starved, starved_bench, models[models$model_id == "ssign_like", ], 1L, 1L,
                                   tiny_spec, tiny), "level_without_death"))
passed("layer 2 stops with a named reason when a training set has a level without a death")

stopifnot(r3_environmental_error("cannot allocate vector of size 604 Kb"),
          r3_environmental_error("'arg' must be NULL or a character vector"),
          !r3_environmental_error("level_without_death in the final fit"))
passed("only environmental faults are retried")

# ---- local data ----------------------------------------------------------------
predictions_path <- file.path(DIRS$tables, "nested_benchmark_predictions.csv")
if (file.exists(predictions_path) && file.exists(FILES$tcga_clinical) && file.exists(FILES$tcga_coldata)) {
  b <- r3_load_benchmark(predictions_path, FILES$tcga_clinical, spec)
  stopifnot(nrow(b$patients) == 517L, sum(b$patients$os_event) == 170L, length(b$repeats) == 10L,
            r3_folds_match_regeneration(b, RESAMPLING$seed))
  clin <- r3_run_covariate_layer(b, models[models$model_id == "clinical_full", ], spec)
  stored <- r3_stored_arms(b)
  stored <- stored[stored$arm == "stored_clinical", ]
  merged <- merge(clin$predictions, stored, by = c("patient_index", "repeat_id"))
  stopifnot(nrow(merged) == 5170L, near(merged$lp.x, merged$lp.y, 1e-8), near(merged$risk3.x, merged$risk3.y, 1e-10))
  passed("the refit clinical model reproduces the stored clinical predictions")

  avail <- r3_availability(b$patients, FILES$tcga_clinical, FILES$tcga_coldata)
  status <- stats::setNames(avail$status, avail$field)
  stopifnot(status[["tumor size (cm)"]] == "not computable", status[["histologic tumor necrosis"]] == "not computable",
            status[["ECOG or Karnofsky performance status"]] == "not computable",
            status[["pathologic N status"]] == "partly available",
            all(avail$n_available + avail$n_missing == avail$n_patients))
  passed("size, necrosis and performance status are reported as not computable")
} else {
  message("skipped: local benchmark inputs are absent")
}
message("All Round 3 baseline tests passed.")
