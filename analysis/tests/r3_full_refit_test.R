# Tests for the Round 3 selection-aware HYDRA refit.
#   Rscript analysis/tests/r3_full_refit_test.R
# The last section needs the local TCGA inputs. It refits stage-31 repeat 1,
# fold 1 with this package's code and requires the stored stage-31 HYDRA gene,
# ridge penalty and held-out predictions to be reproduced. Set
# R3_SKIP_LOCAL=1 to run only the synthetic checks.
source("analysis/00_config.R")
source("analysis/functions/io.R")
source("analysis/functions/tcga_metadata.R")
source("analysis/functions/patient_samples.R")
source("analysis/functions/frozen_normalization.R")
source("analysis/functions/nested_benchmark.R")
source("analysis/functions/r2_refit.R")
source("analysis/functions/r3_full_refit.R")
suppressPackageStartupMessages({
  library(survival)
  library(DESeq2)
})

near <- function(a, b, tolerance = 1e-8) {
  length(a) == length(b) && all(is.finite(a), is.finite(b)) && max(abs(a - b)) < tolerance
}
passed <- function(name) message("ok: ", name)
spec <- r3_spec()
stopifnot(spec$seed == 2026122201L, spec$planned_draws == 60L, spec$ridge_inner_folds == 5L,
          spec$horizon == 1095, identical(spec$thresholds, THRESHOLDS))

# ---- synthetic cohort ---------------------------------------------------------
synthetic <- function(n, n_normal, n_genes, seed) {
  set.seed(seed)
  signal <- rnorm(n)
  patients <- data.frame(
    patient_barcode = sprintf("P%03d", seq_len(n)), sample_barcode = sprintf("P%03d-01A", seq_len(n)),
    age = runif(n, 35, 85),
    sex = factor(sample(spec$levels$sex, n, TRUE), spec$levels$sex),
    stage = factor(sample(spec$levels$stage, n, TRUE, prob = c(0.4, 0.15, 0.25, 0.2)), spec$levels$stage),
    grade = factor(sample(spec$levels$grade, n, TRUE), spec$levels$grade),
    stringsAsFactors = FALSE)
  death <- rexp(n, exp(1.0 * signal + 0.03 * (patients$age - 60) +
                         0.5 * (as.integer(patients$stage) - 1))) * 1200
  censor <- runif(n, 300, 4000)
  patients$os_time <- pmax(10, ceiling(pmin(death, censor) / 10) * 10)
  patients$os_event <- as.integer(death <= censor)
  genes <- sprintf("ENSG%011d.1", seq_len(n_genes))
  base <- runif(n_genes, 2, 7)
  up <- c(rep(2, 30), rep(-2, 10), rep(0, n_genes - 40))
  prognostic <- c(rep(0.8, 8), rep(0, n_genes - 8))
  mu_t <- exp(base + up + outer(prognostic, signal))
  tumor <- matrix(rnbinom(n * n_genes, mu = mu_t, size = 8), n_genes, dimnames = list(genes, patients$sample_barcode))
  normals <- data.frame(patient_barcode = c(patients$patient_barcode[seq_len(n_normal - 5)],
                                            sprintf("X%03d", seq_len(5))), stringsAsFactors = FALSE)
  normals$sample_barcode <- paste0(normals$patient_barcode, "-11A")
  normal <- matrix(rnbinom(n_normal * n_genes, mu = exp(base), size = 8), n_genes,
                   dimnames = list(genes, normals$sample_barcode))
  symbols <- data.frame(ENSEMBL = sub("\\..*$", "", genes), SYMBOL = sprintf("G%03d", seq_len(n_genes)))
  geo <- dplyr::tibble(tcga_gene_id = genes, ensembl = symbols$ENSEMBL, symbol = symbols$SYMBOL,
                       gse40435_log2fc = ifelse(up != 0, up / 2, 0.1), gse40435_pvalue = ifelse(up != 0, 1e-4, 0.5),
                       gse53757_log2fc = ifelse(up != 0, up / 2, 0.1), gse53757_pvalue = ifelse(up != 0, 1e-4, 0.5))
  r3_make_cohort(patients, tumor, normals, normal, geo, symbols, spec)
}
cohort <- synthetic(160L, 25L, 300L, 11L)
time <- cohort$patients$os_time
event <- cohort$patients$os_event

# ---- streams, sampling and grouped folds ----------------------------------------
streams <- r2_draw_streams(spec$seed, 4L)
a <- r3_draw_sample(streams[[2]], event, 5L)
b <- r3_draw_sample(streams[[2]], event, 5L)
stopifnot(identical(a, b), !identical(a$rows, r3_draw_sample(streams[[3]], event, 5L)$rows),
          !length(intersect(a$rows, a$oob)), length(a$rows) == length(event),
          all(vapply(split(a$folds, a$rows), function(f) length(unique(f)), integer(1)) == 1L),
          setequal(unique(a$folds), 1:5))
passed("streams are reproducible and copies share an inner fold")

# ---- pipeline on a bootstrap draw -------------------------------------------------
keep_normals <- r3_normal_keep(cohort, a$oob)
stopifnot(!any(cohort$normals$patient_barcode[keep_normals] %in% cohort$patients$patient_barcode[a$oob]),
          any(grepl("^X", cohort$normals$patient_barcode[keep_normals])))
set.seed(1)
fit <- r3_fit_pipeline(cohort, a$rows, keep_normals, a$folds, spec)
stopifnot(!is.na(fit$hydra_gene), fit$hydra_gene %in% rownames(cohort$tumor_counts)[1:8],
          is.finite(fit$ridge_lambda), fit$ridge_genes > 0, fit$n_tumor_columns == length(a$rows),
          fit$n_normals == length(keep_normals), all(dim(fit$lp) == c(nrow(cohort$patients), 3L)))
passed("pipeline selects a prognostic DE gene and fits all arms on repeated rows")

# Out-of-bag patients: their outcomes, their tumor counts and their normals
# cannot change anything that is fitted.
perturbed <- cohort
oob <- a$oob
perturbed$patients$os_time[oob] <- rev(perturbed$patients$os_time[oob]) + 7
perturbed$patients$os_event[oob] <- 1L - perturbed$patients$os_event[oob]
perturbed$tumor_counts[, oob] <- perturbed$tumor_counts[, rev(oob)]
oob_normals <- which(cohort$normals$patient_barcode %in% cohort$patients$patient_barcode[oob])
perturbed$normal_counts[, oob_normals] <- perturbed$normal_counts[, oob_normals] * 3L
set.seed(1)
fit2 <- r3_fit_pipeline(perturbed, a$rows, keep_normals, a$folds, spec)
inbag <- sort(unique(a$rows))
stopifnot(identical(fit$hydra_gene, fit2$hydra_gene), identical(fit$ridge_lambda, fit2$ridge_lambda),
          identical(fit$repro_degs, fit2$repro_degs),
          identical(fit$lp[inbag, ], fit2$lp[inbag, ]), identical(fit$risk3[inbag, ], fit2$risk3[inbag, ]))
passed("out-of-bag outcomes, counts and normals leave every fit unchanged")

# A level without a death among the distinct training patients fails by name.
no_death <- cohort
no_death$patients$os_event[no_death$patients$stage == "Stage II"] <- 0L
stopifnot(grepl("level_without_death in the final fit: stage=Stage II",
                tryCatch(r3_fit_pipeline(no_death, a$rows, keep_normals, a$folds, spec),
                         error = conditionMessage)))
passed("level without death fails by name")

# ---- evaluation ---------------------------------------------------------------------
lp <- cbind(clinical = rnorm(10), hydra = rnorm(10), ridge = rnorm(10))
risk <- cbind(clinical = runif(10), hydra = runif(10), ridge = runif(10))
t10 <- c(100, 200, 300, 400, 500, 1200, 1300, 1400, 800, 900)
e10 <- c(1, 0, 1, 1, 0, 1, 0, 0, 1, 1)
idx <- c(1, 1, 2, 3, 3, 3, 4, 6, 7, 9)
s <- r3_score_set(t10, e10, lp, risk, idx, 1095)
expand_pairs <- 0
for (i in seq_along(idx)) for (j in seq_along(idx)) {
  ti <- t10[idx[i]]; tj <- t10[idx[j]]
  if (e10[idx[i]] == 1 && ti < tj) expand_pairs <- expand_pairs + 1
}
stopifnot(s$pairs == expand_pairs,
          near(s$clinical_c, concordance(Surv(t10[idx], e10[idx]) ~ lp[idx, 1], reverse = TRUE)$concordance))
w <- r2_ipcw(t10[idx], e10[idx], 1095)
stopifnot(near(s$hydra_brier3, mean(w$weight * (w$target - risk[idx, "hydra"])^2)))
passed("repeated rows: copies never pair; Brier uses the shared weights")

g <- r3_no_information_brier(t10, e10, risk[, 1], 1095)
w1 <- r2_ipcw(t10, e10, 1095)
manual <- mean(sapply(seq_along(t10), function(i) w1$weight[i] * mean((w1$target[i] - risk[, 1])^2)))
stopifnot(near(g, manual))
passed("no-information Brier")

# ---- estimators on hand-made rows -------------------------------------------------------
stopifnot(near(r3_632plus_loss(0.2, 0.3, 0.5), {
  R <- (0.3 - 0.2) / (0.5 - 0.2); wgt <- 0.632 / (1 - 0.368 * R); (1 - wgt) * 0.2 + wgt * 0.3 }),
  near(r3_632plus_loss(0.2, 0.15, 0.5), 0.368 * 0.2 + 0.632 * 0.15),
  near(r3_632plus_loss(0.2, 0.7, 0.5), 0.5))
make_rows <- function(n) {
  rows <- do.call(rbind, lapply(0:n, function(d) r3_empty_row(spec)))
  rows$draw <- 0:n
  rows$status <- "ok"
  set.seed(5)
  for (set in c("boot", "orig", "oob")) for (arm in spec$arms) for (m in c("c", "brier3")) {
    rows[[paste0(set, "_", arm, "_", m)]] <- if (m == "c") runif(n + 1, 0.6, 0.8) else runif(n + 1, 0.1, 0.2)
  }
  rows
}
rows <- make_rows(40L)
gamma <- list(clinical = 0.25, hydra = 0.25, ridge = 0.25)
summ <- r3_summarize(rows, gamma, spec)
h <- summ[summ$contrast == "hydra_minus_clinical" & summ$metric == "c", ]
boot <- rows[-1, ]
d <- function(set) boot[[paste0(set, "_hydra_c")]] - boot[[paste0(set, "_clinical_c")]]
app <- rows$orig_hydra_c[1] - rows$orig_clinical_c[1]
opt <- mean(d("boot") - d("orig"))
q <- quantile(d("boot"), c(0.025, 0.975), names = FALSE)
hr <- h[h$estimator == "harrell_optimism_corrected", ]
stopifnot(near(hr$estimate, app - opt), near(c(hr$interval_low, hr$interval_high), q - opt),
          near(h$estimate[h$estimator == "oob_mean"], mean(d("oob"))),
          near(h$estimate[h$estimator == "bootstrap_632"], 0.368 * app + 0.632 * mean(d("oob"))),
          h$role[1] == "primary", all(summ$valid_draws == 40L))
rows$status[2:4] <- "failed"
stopifnot(all(r3_summarize(rows, gamma, spec)$estimator == "not_reported"))
passed("optimism, .632, .632+, location-shifted intervals and the 95% valid-draw rule")

# ---- checkpoints ---------------------------------------------------------------
calls <- 0L
fake_fit <- function(cohort, rows, normal_keep, folds, spec) {
  calls <<- calls + 1L
  n <- nrow(cohort$patients)
  lp <- cbind(clinical = cohort$patients$age / 50, hydra = cohort$patients$age / 40, ridge = -cohort$patients$os_time / 1000)
  list(lp = lp, risk3 = plogis(lp - 2), hydra_gene = NA_character_, hydra_n_pass = 0L, hydra_fallback = TRUE,
       ridge_lambda = 1, ridge_genes = 3L, ridge_reason = "", repro_degs = 3L, train_universe = 10L,
       n_tumor_columns = length(rows), n_normals = length(normal_keep), replacement_fallback = FALSE)
}
dir <- file.path(tempdir(), "r3-records")
unlink(dir, recursive = TRUE)
dir.create(dir)
key <- list(spec = spec, tag = "test")
first <- lapply(0:3, function(i) r3_do_draw(cohort, i, streams[[i + 1]], spec, key, dir, fake_fit))
again <- lapply(0:3, function(i) r3_do_draw(cohort, i, streams[[i + 1]], spec, key, dir, fake_fit))
stopifnot(calls == 4L, all(vapply(again, `[[`, logical(1), "reused")))
unlink(r3_draw_path(dir, 2L))
invisible(r3_do_draw(cohort, 2L, streams[[3]], spec, key, dir, fake_fit))
changed <- r3_do_draw(cohort, 1L, streams[[2]], spec, c(key, list(extra = 1)), dir, fake_fit)
stopifnot(calls == 6L, !changed$reused)
rec <- readRDS(r3_draw_path(dir, 0L))
stopifnot(rec$row$status == "ok", rec$row$oob_n == 0L, rec$row$train_unique == nrow(cohort$patients),
          identical(rec$row$boot_hydra_c, rec$row$orig_hydra_c))
passed("draw records are reused only with an identical key; draw 0 is the full-cohort fit")

# A machine fault re-executes the same draw on the same stream; a statistical
# failure is kept. The re-executed record equals an undisturbed one.
attempts <- 0L
flaky_fit <- function(cohort, rows, normal_keep, folds, spec) {
  attempts <<- attempts + 1L
  if (attempts <= 2L) stop("cannot allocate vector of size 144.2 Mb")
  fake_fit(cohort, rows, normal_keep, folds, spec)
}
dir2 <- file.path(tempdir(), "r3-records-flaky")
unlink(dir2, recursive = TRUE)
dir.create(dir2)
flaky <- r3_do_draw(cohort, 1L, streams[[2]], spec, key, dir2, flaky_fit, pause = 0)
stopifnot(flaky$status == "ok", flaky$faults == 2L, attempts == 3L,
          nrow(read.csv(file.path(dir2, "runtime_faults.csv"))) == 2L)
clean <- file.path(tempdir(), "r3-records-clean")
unlink(clean, recursive = TRUE)
dir.create(clean)
invisible(r3_do_draw(cohort, 1L, streams[[2]], spec, key, clean, fake_fit))
stopifnot(identical(readRDS(r3_draw_path(dir2, 1L))$row, readRDS(r3_draw_path(clean, 1L))$row))
stat_fail <- function(...) stop("level_without_death in the final fit: stage=Stage II (3 distinct patients)")
kept <- r3_do_draw(cohort, 2L, streams[[3]], spec, key, dir2, stat_fail, pause = 0)
stopifnot(kept$status == "failed", kept$faults == 0L)
always <- function(...) stop("std::bad_alloc")
gave_up <- r3_do_draw(cohort, 3L, streams[[4]], spec, key, dir2, always, pause = 0)
stopifnot(gave_up$status == "failed", gave_up$faults == spec$runtime_retries + 1L,
          grepl("^runtime_fault after", readRDS(r3_draw_path(dir2, 3L))$row$reason))
faults_seen <- c("cannot allocate vector of size 144.2 Mb", "std::bad_alloc",
                 "cannot change value of locked binding for '.Generic'",
                 "DESeq2 raised default method not implemented for type 'expression' in three attempts",
                 "Can't compute indices. Caused by error in `vec_as_subscript()`: ! `numeric` must be one of \"cast\" or \"error\".")
stopifnot(all(grepl(spec$runtime_fault_pattern, faults_seen)),
          !grepl(spec$runtime_fault_pattern, "level_without_death in the final fit: stage=Stage II (3 distinct patients)"),
          !grepl(spec$runtime_fault_pattern, "No event in the training rows."),
          spec$version == "r3-full-refit-1.1")
passed("machine faults re-execute the same draw; statistical failures are kept")

# ---- local inputs: reproduce stage-31 repeat 1 fold 1 ------------------------------
if (identical(Sys.getenv("R3_SKIP_LOCAL"), "1") || !file.exists(FILES$tcga_se)) {
  message("skipped: local stage-31 reproduction (inputs absent or R3_SKIP_LOCAL=1)")
} else {
  geo_paths <- file.path(DIRS$tables, c("gse40435_limma_tumor_vs_normal.csv", "gse53757_limma_tumor_vs_normal.csv"))
  r2_check_inputs(c(FILES$tcga_se, FILES$tcga_clinical), file.path(DIRS$tables, "input_manifest.csv"))
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")  # the draw streams switched the generator
  real <- r3_load_cohort(FILES$tcga_se, FILES$tcga_clinical, geo_paths, spec)
  stored <- read.csv(file.path(DIRS$tables, "nested_benchmark_predictions.csv"), stringsAsFactors = FALSE)
  stopifnot(nrow(real$patients) == 517L, sum(real$patients$os_event) == 170L,
            identical(sort(unique(stored$patient_barcode)), real$patients$patient_barcode))
  set.seed(RESAMPLING$seed + 22L + 1L)
  fold_id <- event_stratified_folds(real$patients$os_event, 5L)
  train_idx <- which(fold_id != 1L)
  test_idx <- which(fold_id == 1L)
  ridge_folds <- with_random_seed(RESAMPLING$seed + 31000L + 1L * 10L + 1L,
                                  event_stratified_folds(real$patients$os_event[train_idx], 5L))
  keep <- r3_normal_keep(real, test_idx)
  ref <- read.csv(file.path(DIRS$tables, "nested_benchmark_folds.csv"), stringsAsFactors = FALSE)
  ref <- ref[ref$repeat_id == 1L & ref$fold == 1L, ]
  local_fit <- r3_fit_pipeline(real, train_idx, keep, ridge_folds, spec,
                               force_fallback = ref$outlier_replacement_fallback[1])
  pick <- function(s) ref[ref$strategy == s, ]
  stopifnot(identical(local_fit$hydra_gene, pick("hydra")$selected_gene),
            local_fit$hydra_n_pass == pick("hydra")$n_pass,
            local_fit$train_universe == pick("hydra")$train_universe,
            local_fit$repro_degs == pick("hydra")$train_repro_genes,
            local_fit$ridge_genes == pick("ridge_eligible")$n_pass,
            near(local_fit$ridge_lambda, pick("ridge_eligible")$lambda, 1e-5))
  s <- stored[stored$repeat_id == 1L & stored$fold == 1L, ]
  arm_of <- c(clinical = "clinical", hydra = "hydra", ridge = "ridge_eligible")
  worst <- 0
  for (arm in names(arm_of)) {
    x <- s[s$strategy == arm_of[[arm]], ]
    i <- match(x$patient_barcode, real$patients$patient_barcode)
    stopifnot(setequal(i, test_idx))
    worst <- max(worst, abs(local_fit$lp[i, arm] - x$lp), abs(local_fit$risk3[i, arm] - x$risk3))
  }
  message(sprintf("stage-31 repeat 1 fold 1: largest absolute difference in lp or risk3 = %.3g", worst))
  stopifnot(worst < 1e-6)
  passed("stage-31 repeat 1 fold 1 reproduced (gene, DEG count, ridge penalty, held-out predictions)")
}
message("All r3 full-refit tests passed.")
