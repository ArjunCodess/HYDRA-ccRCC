# Tests for Round 4 WP3 (endpoints). Synthetic data only, from the repository root:
#   Rscript analysis/tests/r4_endpoints.R
# R4_LOCAL=1 additionally refits stored stage-31 repeat 1, fold 1 from the local
# TCGA inputs and requires the clinical and HYDRA predictions to be reproduced.
for (file in c("analysis/00_config.R", "analysis/functions/io.R", "analysis/functions/tcga_metadata.R",
               "analysis/functions/patient_samples.R", "analysis/functions/frozen_normalization.R",
               "analysis/functions/nested_benchmark.R", "analysis/functions/r2_refit.R",
               "analysis/functions/r3_baselines_data.R", "analysis/functions/r3_baselines_eval.R",
               "analysis/functions/r3_full_refit.R", "analysis/r4/endpoints/core.R",
               "analysis/r4/endpoints/score.R", "analysis/r4/endpoints/aggregate.R")) source(file)
suppressPackageStartupMessages({
  library(survival)
  library(DESeq2)
})

passed <- function(name) message("ok: ", name)
errors <- function(expr, pattern) {
  out <- tryCatch({
    force(expr)
    ""
  }, error = conditionMessage)
  grepl(pattern, out)
}
spec <- r4_spec()
say <- function(...) invisible()
stopifnot(spec$seed == 2026122303L, spec$repeats == 10L, spec$folds == 5L, spec$bootstrap_draws == 2000L)

# ---- endpoint join ------------------------------------------------------------
ids <- sprintf("TCGA-%02d", 1:6)
cdr <- data.frame(
  bcr_patient_barcode = ids, type = "KIRC", OS = c("1", "1", "0", "0", "1", "0"),
  OS.time = as.character(1:6 * 100), DSS = c("1", "0", "0", "0", "#N/A", "0"),
  DSS.time = as.character(1:6 * 100), PFI = c("1", "0", "1", "0", "0", "0"),
  PFI.time = c("50", "200", "150", "400", "500", "#N/A"), vital_status = "x", tumor_status = "y",
  cause_of_death = "[Not Available]", Redaction = "", stringsAsFactors = FALSE)
extra <- data.frame(
  bcr_patient_barcode = rev(ids), type = "KIRC", DSS_cr = rev(c("1", "2", "0", "0", "#N/A", "0")),
  DSS.time.cr = rev(cdr$DSS.time), PFI.cr = rev(c("1", "2", "1", "0", "0", "0")),
  PFI.time.cr = rev(cdr$PFI.time), stringsAsFactors = FALSE)
joined <- r4_join_endpoints(cdr, extra, ids[c(3, 1, 2, 4, 5, 6)])
stopifnot(identical(joined$patient_barcode, ids[c(3, 1, 2, 4, 5, 6)]),
          identical(joined$dss_state, c(0, 1, 2, 0, NA, 0)),
          identical(joined$pfi_state, c(1, 1, 2, 0, 0, 0)), is.na(joined$pfi_time[6]))
stopifnot(errors(r4_join_endpoints(rbind(cdr, cdr[1, ]), extra, ids), "Duplicate patient"),
          errors(r4_join_endpoints(cdr, extra, c(ids, "TCGA-99")), "absent"),
          errors(r4_join_endpoints(cdr, extra, ids[c(1, 1)]), "Duplicate barcode"))
bad <- extra
bad$DSS_cr[bad$bcr_patient_barcode == ids[2]] <- "1"
stopifnot(errors(r4_join_endpoints(cdr, bad, ids), "DSS and DSS_cr disagree"))
passed("endpoint join is one-to-one and keeps competing deaths distinct")

# A death without a known cause stays missing; a competing death is censored.
frame <- data.frame(os_time_repo = 1:4, os_event_repo = c(1L, 1L, 1L, 0L), dss_time = c(10, 20, 30, 0),
                    dss_state = c(1, 2, NA, 0), pfi_time = c(1, 2, 3, 4), pfi_state = c(1, 2, 0, 0))
d <- r4_endpoint_frame(frame, "dss")
stopifnot(identical(d$os_event, c(1L, 0L, NA, 0L)), identical(d$eligible, c(TRUE, TRUE, FALSE, FALSE)),
          identical(r4_endpoint_frame(frame, "os")$os_event, c(1L, 1L, 1L, 0L)))
passed("cause of death is never inferred; competing deaths are censored")

# ---- M0 and covariate levels --------------------------------------------------
clinical <- data.frame(
  submitter_id = sprintf("p%d", 1:5), os_time = 1:5, os_event = 0L, age_at_diagnosis = 20000,
  gender = "male", ajcc_pathologic_stage = "Stage I", tumor_grade = "G2", ajcc_pathologic_t = "T1a",
  ajcc_pathologic_n = "NX", ajcc_pathologic_m = c("M0", "M1", "MX", NA, "M0"))
cov_frame <- r3_covariate_frame(clinical, r4_levels())
stopifnot(identical(which(cov_frame$pM_raw == "M0"), c(1L, 5L)), identical(cov_frame$pM_raw[3:4], c("MX", "missing")))
passed("MX and missing M are not M0")

x <- factor(rep(c("Stage I", "Stage II", "Stage III", "Stage IV"), c(20, 8, 9, 3)), r4_levels()$stage)
m <- r4_merge_levels(x, 5L)
stopifnot(identical(levels(m), c("Stage I", "Stage II", "Stage III-IV")), sum(m == "Stage III-IV") == 12L)
t4 <- factor(rep(c("T1", "T2", "T3", "T4"), c(20, 8, 9, 3)), r4_levels()$pT)
stopifnot(identical(levels(r4_merge_levels(t4, 5L)), c("T1", "T2", "T3-4")),
          identical(levels(r4_merge_levels(factor(rep(c("T1", "T2", "T3"), c(2, 9, 9))), 5L)), c("T1-2", "T3")),
          identical(levels(r4_merge_levels(factor(rep(c("a", "b"), c(9, 9))), 5L)), c("a", "b")))
set.seed(1)
pick <- function(name, n, p = NULL) factor(sample(r4_levels()[[name]], n, TRUE, p), r4_levels()[[name]])
cov_frame <- data.frame(age = runif(200, 40, 80), sex = pick("sex", 200), stage = pick("stage", 200),
                        grade = pick("grade", 200), grade3 = pick("grade3", 200), pT = pick("pT", 200),
                        pN = pick("pN", 200), pM = factor(rep("Not M1", 200), r4_levels()$pM))
prepared <- r4_prepare_covariates(cov_frame, 5L)
stopifnot(identical(prepared$removed_terms, "pM"), !"pM" %in% prepared$richer_terms,
          all(c("age", "pT", "pN", "grade3") %in% prepared$richer_terms), !"stage" %in% prepared$richer_terms)
passed("sparse levels merge and the constant M term is removed")

# ---- folds ----------------------------------------------------------------------
set.seed(2)
primary <- rbinom(411, 1, 0.25)
secondary <- sample(c("I", "II", "III"), 411, TRUE, c(0.6, 0.13, 0.27))
state <- .Random.seed
fold <- r4_stratified_folds(primary, secondary, 5L, 7L)
stopifnot(identical(state, .Random.seed), identical(fold, r4_stratified_folds(primary, secondary, 5L, 7L)),
          !identical(fold, r4_stratified_folds(primary, secondary, 5L, 8L)),
          diff(range(table(fold))) <= 1L, diff(range(table(fold[primary == 1]))) <= 1L,
          all(vapply(split(fold, paste(primary, secondary)),
                     function(f) diff(range(tabulate(f, 5L))) <= 1L, logical(1))))
passed("folds are stratified by event and stage, deterministic, and leave the RNG state alone")

# ---- concordance, bootstrap and pairing ---------------------------------------------
set.seed(3)
n <- 80L
time <- sample(seq(10, 200, 10), n, TRUE)
event <- rbinom(n, 1, 0.5)
lp <- round(rnorm(n), 1)
weights <- r4_bootstrap_weights(n, 25L, 11L)
stopifnot(all(colSums(weights) == n), identical(weights, r4_bootstrap_weights(n, 25L, 11L)))
fast <- r4_weighted_c(time, event, lp, cbind(rep(1, n), weights))
slow <- vapply(1:26, function(i) {
  w <- cbind(rep(1, n), weights)[, i]
  index <- rep(seq_len(n), w)
  r4_concordance(time[index], event[index], lp[index])
}, numeric(1))
stopifnot(anyDuplicated(time) > 0, max(abs(fast - slow)) < 1e-12)
passed("weighted concordance equals survival::concordance on resampled rows with ties")

lps <- matrix(rnorm(n * spec$repeats), n)
risk <- plogis(lps - 1)
folds <- replicate(spec$repeats, sample(rep(1:5, length.out = n)))
one <- r4_score_arm(time, event, lps, risk, folds, weights, 100, TRUE)
index <- rep(seq_len(n), weights[, 2])
direct <- mean(vapply(seq_len(spec$repeats), function(r) {
  score_one(time[index], event[index], lps[index, r], risk[index, r], 100)$brier3
}, numeric(1)))
stopifnot(abs(one$boot_brier[2] - direct) < 1e-12)
zero <- r4_paired_row(one, one, spec)
two <- r4_score_arm(time, event, -lps, risk, folds, weights, 100, FALSE)
stopifnot(zero$delta_c == 0, zero$delta_c_ci_low == 0, zero$delta_c_ci_high == 0, zero$delta_brier3 == 0,
          all(is.na(two$per_repeat$brier3)), is.na(r4_paired_row(one, two, spec)$delta_brier3),
          abs(r4_paired_row(one, two, spec)$delta_c + r4_paired_row(two, one, spec)$delta_c) < 1e-12)
passed("paired differences vanish for identical scores and reverse with the order")

# ---- cumulative incidence ------------------------------------------------------------
time <- c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10)
state <- c(1, 2, 1, 0, 2, 1, 0, 1, 2, 0)
cif <- r4_cumulative_incidence(time, state, c(6, 9), 2L)
# Aalen-Johansen by hand.
surv <- 1
inc <- c(0, 0)
for (i in 1:6) {
  if (state[i] > 0) {
    inc[state[i]] <- inc[state[i]] + surv / (11 - i)
    surv <- surv * (1 - 1 / (11 - i))
  }
}
stopifnot(abs(cif$cumulative_incidence[cif$cause == "event" & cif$horizon_days == 6] - inc[1]) < 1e-12,
          abs(cif$cumulative_incidence[cif$cause == "competing" & cif$horizon_days == 6] - inc[2]) < 1e-12,
          cif$at_risk[cif$horizon_days == 9][1] == 2L, cif$status[cif$horizon_days == 9][1] == "ok")
suppressed <- r4_cumulative_incidence(time, state, 10, 2L)
stopifnot(all(is.na(suppressed$cumulative_incidence)), grepl("fewer than 2", suppressed$status))
naive <- 1 - summary(survfit(Surv(time, state == 1) ~ 1), times = 6)$surv
stopifnot(inc[1] < naive)
passed("cumulative incidence treats competing death as a state, not as censoring")

# ---- unsupported fits -------------------------------------------------------------------
level_data <- data.frame(age = 1:6, stage = factor(c("a", "a", "a", "b", "b", "b")),
                         os_event = c(1L, 0L, 1L, 0L, 0L, 0L))
stopifnot(errors(r4_check_levels(level_data, 1:6, c("age", "stage"), "training fold"),
                 "level_without_event in the training fold: stage=b"))
passed("a level without an event is named and refused")

# ---- one fold end to end on a synthetic cohort ---------------------------------------------
synthetic <- function(n, n_normal, n_genes, seed) {
  set.seed(seed)
  signal <- rnorm(n)
  frame <- data.frame(age = runif(n, 35, 85), sex = pick("sex", n),
                      stage = pick("stage", n, c(0.4, 0.15, 0.25, 0.2)), grade = pick("grade", n),
                      grade3 = pick("grade3", n), pT = pick("pT", n, c(0.4, 0.2, 0.3, 0.1)),
                      pN = pick("pN", n, c(0.85, 0.15)), pM = pick("pM", n, c(0.85, 0.15)))
  death <- rexp(n, exp(1.0 * signal + 0.5 * (as.integer(frame$stage) - 1))) * 1500
  censor <- runif(n, 300, 4000)
  frame$os_time_repo <- pmax(10, ceiling(pmin(death, censor)))
  frame$os_event_repo <- as.integer(death <= censor)
  competing <- frame$os_event_repo == 1 & runif(n) < 0.3
  frame$dss_time <- frame$pfi_time <- frame$os_time_repo
  frame$dss_state <- ifelse(frame$os_event_repo == 0, 0, ifelse(competing, 2, 1))
  frame$pfi_state <- frame$dss_state
  frame$dss_state[1:4] <- NA
  frame$os_event <- frame$os_event_repo
  genes <- sprintf("ENSG%011d.1", seq_len(n_genes))
  base <- runif(n_genes, 2, 7)
  up <- c(rep(2, 30), rep(-2, 10), rep(0, n_genes - 40))
  prognostic <- c(rep(0.9, 8), rep(0, n_genes - 8))
  mu <- exp(base + up + outer(prognostic, signal))
  patients <- data.frame(patient_barcode = sprintf("P%03d", seq_len(n)),
                         sample_barcode = sprintf("P%03d-01A", seq_len(n)))
  tumor <- matrix(rnbinom(n * n_genes, mu = mu, size = 8), n_genes,
                  dimnames = list(genes, patients$sample_barcode))
  normals <- data.frame(patient_barcode = sprintf("X%03d", seq_len(n_normal)))
  normals$sample_barcode <- paste0(normals$patient_barcode, "-11A")
  normal <- matrix(rnbinom(n_normal * n_genes, mu = exp(base), size = 8), n_genes,
                   dimnames = list(genes, normals$sample_barcode))
  symbols <- data.frame(ENSEMBL = sub("\\..*$", "", genes), SYMBOL = sprintf("G%03d", seq_len(n_genes)))
  geo <- dplyr::tibble(tcga_gene_id = genes, ensembl = symbols$ENSEMBL, symbol = symbols$SYMBOL,
                       gse40435_log2fc = ifelse(up != 0, up / 2, 0.1),
                       gse40435_pvalue = ifelse(up != 0, 1e-4, 0.5),
                       gse53757_log2fc = ifelse(up != 0, up / 2, 0.1),
                       gse53757_pvalue = ifelse(up != 0, 1e-4, 0.5))
  list(cohort = r3_make_cohort(patients, tumor, normals, normal, geo, symbols, r3_spec()),
       prepared = r4_prepare_covariates(frame, 5L))
}
s <- synthetic(200L, 20L, 250L, 21L)
fold_id <- r4_outer_folds(s$prepared$data, "endpoints", 1L, spec)
fit_fold <- function(cohort, prepared) {
  test <- which(fold_id == 1L)
  fd <- suppressMessages(r3_fit_de(cohort, which(fold_id != 1L), r3_normal_keep(cohort, test), r3_spec()))
  r4_fold_arms(prepared, fd, fold_id, "endpoints", 1L, 1L, spec)
}
base_fit <- fit_fold(s$cohort, s$prepared)
audit <- base_fit$audit
stopifnot(nrow(audit) == 8L, all(audit$status == "ok"), setequal(audit$endpoint, c("dss", "pfi")),
          all(is.na(base_fit$predictions$risk3)), audit$reproducible_degs[1] >= 20,
          !is.na(audit$selected_gene[audit$arm == "hydra" & audit$endpoint == "pfi"]),
          !any(1:4 %in% base_fit$predictions$patient_index[base_fit$predictions$endpoint == "dss"]))
passed("all arms fit both endpoints; patients without an endpoint are not scored for it")

# Test-fold outcomes cannot change any prediction.
altered <- s$prepared
test <- which(fold_id == 1L)
altered$data$os_time_repo[test] <- altered$data$os_time_repo[test] * 3 + 7
altered$data$dss_time[test] <- altered$data$dss_time[test] * 2 + 3
altered$data$pfi_time[test] <- rev(altered$data$pfi_time[test])
known <- test[!is.na(altered$data$dss_state[test])]
altered$data$dss_state[known] <- rev(altered$data$dss_state[known])
altered$data$pfi_state[test] <- rev(altered$data$pfi_state[test])
stopifnot(identical(fit_fold(s$cohort, altered)$predictions, base_fit$predictions))
passed("held-out outcomes do not reach any training fit")

# One held-out patient's counts change only that patient's predictions.
changed <- s$cohort
target <- test[5]
changed$tumor_counts[, target] <- rev(changed$tumor_counts[, target]) * 3L
after <- fit_fold(changed, s$prepared)$predictions
moved <- after$patient_index[abs(after$lp - base_fit$predictions$lp) > 1e-12]
stopifnot(identical(after$patient_index, base_fit$predictions$patient_index), all(moved == target),
          length(moved) > 0L)
passed("held-out expression reaches only its own prediction")

# Failures are recorded per arm, with a reason, and are not replaced.
broken <- s$prepared
broken$data$pN <- factor(ifelse(seq_len(nrow(broken$data)) %in% test[1:6], "N1", "Not N1"), c("Not N1", "N1"))
out <- fit_fold(s$cohort, broken)
failed <- out$audit[out$audit$status != "ok", ]
stopifnot(identical(unique(failed$arm), "richer"), all(grepl("level_without_event", failed$reason)),
          !any(out$predictions$arm == "richer"))
passed("an unsupported arm is suppressed with its reason and others still fit")

# Suppressed arms stay in the tables with their reason.
rows <- 1:60
set.seed(4)
matrices <- function() list(lp = matrix(rnorm(600), 60), risk3 = matrix(runif(600), 60),
                            fold = matrix(rep(1:5, length.out = 600), 60))
sources <- list(refit = list(matrices = list(clinical = matrices(), hydra = matrices(), ridge = matrices()),
                             suppressed = list(richer = "3 of 50 folds failed")))
time <- rexp(60) * 1000
event <- rbinom(60, 1, 0.5)
small <- spec
small$bootstrap_draws <- 50L
full_spec <- spec
spec <- small
scores <- score_set("test", time, event, sources, rows, FALSE)
metrics <- metric_rows("a", "dss", sources, scores, time, event, 0L)
paired <- paired_rows("a", "dss", sources, scores, time, event)
spec <- full_spec
stopifnot(nrow(metrics) == 4L, metrics$status[metrics$arm == "richer"] == "suppressed",
          metrics$reason[metrics$arm == "richer"] == "3 of 50 folds failed",
          nrow(paired) == 6L, sum(paired$status == "suppressed") == 3L,
          all(is.na(paired$delta_c[paired$status == "suppressed"])),
          all(is.finite(paired$delta_c[paired$status == "ok"])))
passed("suppressed fits keep their reason in the metric and paired tables")

# ---- optional reproduction of a stored stage-31 fold --------------------------------------
if (identical(Sys.getenv("R4_LOCAL"), "1")) {
  geo_paths <- file.path(DIRS$tables, c("gse40435_limma_tumor_vs_normal.csv",
                                        "gse53757_limma_tumor_vs_normal.csv"))
  cohort <- r3_load_cohort(FILES$tcga_se, FILES$tcga_clinical, geo_paths, r3_spec())
  stored <- utils::read.csv(file.path(DIRS$tables, "nested_benchmark_predictions.csv"))
  stored <- stored[stored$repeat_id == 1L, ]
  one_arm <- function(name) {
    x <- stored[stored$strategy == name, ]
    x[match(cohort$patients$patient_barcode, x$patient_barcode), ]
  }
  fold_id <- one_arm("clinical")$fold
  frame <- r3_covariate_frame(as.data.frame(readr::read_csv(FILES$tcga_clinical, show_col_types = FALSE)),
                              r4_levels())
  frame <- frame[match(cohort$patients$patient_barcode, frame$patient_barcode), ]
  frame$os_time_repo <- frame$os_time
  frame$os_event_repo <- as.integer(frame$os_event)
  prepared <- r4_prepare_covariates(frame, spec$min_level)
  test <- which(fold_id == 1L)
  fd <- r3_fit_de(cohort, which(fold_id != 1L), r3_normal_keep(cohort, test), r3_spec())
  data <- r4_endpoint_frame(prepared$data, "os")
  clinical <- r4_covariate_arm(data, which(fold_id != 1L), test, r4_clinical_terms, spec$horizon)
  hydra <- r4_hydra_arm(data, fd, which(fold_id != 1L), test, THRESHOLDS, spec$horizon)
  stopifnot(max(abs(clinical$lp - one_arm("clinical")$lp[test])) < 1e-8,
            max(abs(clinical$risk3 - one_arm("clinical")$risk3[test])) < 1e-8,
            max(abs(hydra$lp - one_arm("hydra")$lp[test])) < 1e-8,
            max(abs(hydra$risk3 - one_arm("hydra")$risk3[test])) < 1e-8,
            identical(hydra$info$gene, one_arm("hydra")$selected_gene[1]))
  passed("stored stage-31 repeat 1 fold 1 clinical and HYDRA predictions are reproduced")
} else {
  message("skipped: stage-31 reproduction (set R4_LOCAL=1)")
}
message("All WP3 endpoint tests passed.")
