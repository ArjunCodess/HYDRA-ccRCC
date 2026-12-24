# Round 4 WP7: multiplicity and inference audit. Research use only; everything here is retrospective.
#   Rscript analysis/r4/inference/run.R [--output-dir DIR] [--draws N]
# Rules: analysis/r4/inference/amendment.md. Reads aggregate tables, the stored benchmark predictions,
# the Round 3 score files and the ignored WP1/WP3 prediction checkpoints; writes aggregate tables only.
args <- commandArgs(trailingOnly = TRUE)
invisible(compiler::enableJIT(0L))
stopifnot(Sys.setlocale("LC_ALL", "C") == "C")
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
option <- function(flag, default) {
  i <- match(flag, args)
  if (is.na(i)) default else args[i + 1L]
}
stopifnot(length(args) %% 2L == 0L, all(args[seq_along(args) %% 2L == 1L] %in% c("--draws", "--output-dir")))
started <- proc.time()[["elapsed"]]

endpoint_sources <- c("analysis/00_config.R", "analysis/functions/io.R", "analysis/functions/tcga_metadata.R",
                      "analysis/functions/patient_samples.R", "analysis/functions/frozen_normalization.R",
                      "analysis/functions/nested_benchmark.R", "analysis/functions/r2_refit.R",
                      "analysis/functions/r3_baselines_data.R", "analysis/functions/r3_baselines_eval.R",
                      "analysis/functions/r3_full_refit.R", "analysis/r4/endpoints/core.R",
                      "analysis/r4/endpoints/score.R", "analysis/r4/endpoints/aggregate.R")
code_files <- c(endpoint_sources, "analysis/functions/r2_transfer.R", "analysis/functions/r3_external_core.R",
                "analysis/functions/r3_external_inputs.R", "analysis/r4/external/functions.R",
                "analysis/r4/metrics/functions.R", "analysis/r4/inference/functions.R",
                "analysis/r4/inference/run.R")
for (file in setdiff(code_files, "analysis/r4/inference/run.R")) source(file)
suppressPackageStartupMessages(library(survival))

draws_n <- as.integer(option("--draws", wp7_draws))
output_dir <- option("--output-dir", NA_character_)
if (draws_n != wp7_draws && is.na(output_dir)) stop("A pilot (--draws) needs --output-dir.")
table_dir <- if (is.na(output_dir)) DIRS$tables else output_dir
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
say <- function(...) message(sprintf("[%5.0f s] ", proc.time()[["elapsed"]] - started), ...)

inputs_used <- character()
read_table <- function(name) {
  path <- file.path(DIRS$tables, paste0(name, ".csv"))
  inputs_used <<- union(inputs_used, path)
  utils::read.csv(path, stringsAsFactors = FALSE)
}
used <- function(path) {
  inputs_used <<- union(inputs_used, path)
  invisible(path)
}

# Runtime faults are known on this machine. Every wrapped block is deterministic (seeded draws), so it
# is recomputed, never dropped, and logged.
retries <- character()
attempt <- function(label, expr, attempts = 5L) {
  expr <- substitute(expr)
  env <- parent.frame()
  for (i in seq_len(attempts)) {
    result <- tryCatch(list(value = eval(expr, env)), error = function(e) e)
    if (!inherits(result, "error")) return(result$value)
    retries <<- c(retries, paste0(label, ": ", conditionMessage(result)))
    message("retry ", i, " for ", label, ": ", conditionMessage(result))
  }
  stop("Failed ", attempts, " times at ", label, ": ", conditionMessage(result))
}

# ---- tests -------------------------------------------------------------------------------------------
tests <- list()
add_test <- function(id, stored, recomputed, p, draws, seed, boot = NULL, method, tolerance = 5e-9) {
  difference <- abs(recomputed - stored)
  if (!is.na(difference) && difference > tolerance) {
    stop("Point estimate not reproduced for ", id, ": ", stored, " vs ", recomputed)
  }
  q <- if (is.null(boot)) c(NA_real_, NA_real_) else {
    stats::quantile(boot[is.finite(boot)], c(0.025, 0.975), names = FALSE)
  }
  stopifnot(is.null(tests[[id]]))
  tests[[id]] <<- data.frame(id = id, estimate = stored, recomputed = recomputed, abs_difference = difference,
                             raw_p = p, draws = draws, seed = seed, boot_lower = q[1L], boot_upper = q[2L],
                             nonfinite = if (is.null(boot)) 0L else sum(!is.finite(boot)), method = method)
}
paired_method <- "paired patient bootstrap, null-centred, two-sided, conditional on saved fits"

# ---- external14: Round 3 transfer cells ----------------------------------------------------------------
say("external transfer cells")
flow <- read_table("r3_external_flow")
r3m <- read_table("r3_external_metrics")
stopifnot(nrow(flow) == 14L)
score_file <- function(cell) used(file.path("tmp/r3-external/scores",
                                            paste0(gsub("[^A-Za-z0-9]+", "_", cell), "_scores.csv")))
cptac <- r3_cptac_labels(used("tmp/r3-external/cptac3/clinical_outcomes.csv"))
used("data/processed/gse29609_series_matrix.rds")
used("data/raw/arrayexpress/E-MTAB-1980/supplementary_table_1.xlsx")
used("tmp/r3-external/dartmouth/clinical_outcomes.csv")
labels <- list("GSE29609" = r3_gse29609_labels(), "E-MTAB-1980" = r3_emtab_labels(),
               "CPTAC-3" = data.frame(sample = cptac$patient, os_time = cptac$os_time, os_event = cptac$os_event),
               "Dartmouth" = r3_dartmouth_labels())
cohort_key <- function(cell, cohort) if (cohort == "Dartmouth") paste0("Dartmouth|", sub(".*\\|", "", cell)) else cohort
cell_data <- list()
for (k in seq_len(nrow(flow))) {
  cell <- flow$cell[k]
  path <- score_file(cell)
  stopifnot(identical(unname(tools::md5sum(path)), flow$score_md5[k]))
  dat <- transfer_join_labels(utils::read.csv(path, stringsAsFactors = FALSE), labels[[flow$cohort[k]]])
  dat <- dat[order(dat$sample, method = "radix"), ]
  stopifnot(nrow(dat) == flow$n_paired[k], sum(dat$os_event) == flow$n_events_paired[k])
  cell_data[[cell]] <- dat
  seed <- wp7_seed(cohort_key(cell, flow$cohort[k]))
  boot <- attempt(paste("external", cell), r4x_paired_bootstrap(dat, draws = draws_n, seed = seed))
  stored <- r3m$estimate[r3m$cell == cell & r3m$metric == "delta_c"]
  d <- boot$draws[, "delta_c"]
  # Round 3 stores 10 significant digits.
  add_test(paste("r3_external", cell, "delta_c", sep = ":"), stored, signif(unname(boot$point["delta_c"]), 10),
           wp7_null_p(unname(boot$point["delta_c"]), d), draws_n, seed, d, paired_method, tolerance = 1e-12)
}

# ---- metrics_tcga: WP2 Uno C and AUC changes -----------------------------------------------------------
say("TCGA metric contrasts")
prediction_path <- used(file.path(DIRS$tables, "nested_benchmark_predictions.csv"))
p <- utils::read.csv(prediction_path, stringsAsFactors = FALSE)
patients <- sort(unique(p$patient_barcode), method = "radix")
strategies <- c("clinical", "de_only", "survival_only", "hydra", "matched_control", "ridge_eligible")
n <- length(patients)
stopifnot(n == 517L)
stored_matrix <- function(strategy, column) {
  vapply(1:10, function(r) {
    x <- p[p$strategy == strategy & p$repeat_id == r, ]
    i <- match(patients, x$patient_barcode)
    stopifnot(nrow(x) == n, !anyNA(i))
    as.numeric(x[[column]][i])
  }, numeric(n))
}
lp <- stats::setNames(lapply(strategies, stored_matrix, column = "lp"), strategies)
first <- p[p$strategy == "clinical" & p$repeat_id == 1L, ]
first <- first[match(patients, first$patient_barcode), ]
time <- first$os_time
event <- first$os_event
horizons <- m_horizons("days")
tcga <- read_table("r4_metrics_tcga_summary")
seed <- wp7_seed("TCGA|full")
set.seed(seed)
full_weights <- r4x_weights(n, draws_n)
columns <- as.vector(outer(c("uno_c_", "auc_"), names(horizons), paste0))
point_sum <- boot_sum <- stats::setNames(rep(list(0), length(strategies)), strategies)
for (r in 1:10) {
  scores <- vapply(strategies, function(s) lp[[s]][, r], numeric(n))
  a <- attempt(paste("tcga point", r), m_evaluate(time, event, scores, horizons, matrix(1, n, 1L)))
  b <- attempt(paste("tcga bootstrap", r), m_evaluate(time, event, scores, horizons, full_weights))
  for (s in strategies) {
    point_sum[[s]] <- point_sum[[s]] + a[[s]][, columns, drop = FALSE] / 10
    boot_sum[[s]] <- boot_sum[[s]] + b[[s]][, columns, drop = FALSE] / 10
  }
  invisible(gc())
  say("repeat ", r, " of 10")
}
for (k in which(tcga$metric %in% c("uno_c", "auc") & tcga$strategy != "clinical")) {
  row <- tcga[k, ]
  column <- paste0(row$metric, "_", row$horizon)
  est <- unname(point_sum[[row$strategy]][1L, column] - point_sum$clinical[1L, column])
  d <- unname(boot_sum[[row$strategy]][, column] - boot_sum$clinical[, column])
  add_test(paste("r4_metrics_tcga", row$strategy, row$metric, row$horizon, sep = ":"),
           row$delta_vs_clinical, est, wp7_null_p(est, d), draws_n, seed, d, paired_method)
}

# ---- metrics_external: WP2 external horizon metrics ----------------------------------------------------
say("external horizon metric contrasts")
ext <- read_table("r4_metrics_external")
use <- ext[ext$status == "available" & ext$metric %in% c("uno_c", "auc"), ]
for (cell in unique(use$cell)) {
  rows <- use[use$cell == cell, ]
  dat <- cell_data[[cell]]
  m <- nrow(dat)
  unit <- unique(rows$time_unit)
  h <- m_horizons(unit)[unique(rows$horizon)]
  seed <- wp7_seed(cohort_key(cell, rows$cohort[1L]))
  set.seed(seed)
  w <- r4x_weights(m, draws_n)
  x <- cbind(clinical = dat$clinical_lp, augmented = dat$augmented_lp)
  a <- attempt(paste("external point", cell), m_evaluate(dat$os_time, dat$os_event, x, h, matrix(1, m, 1L)))
  b <- attempt(paste("external bootstrap", cell), m_evaluate(dat$os_time, dat$os_event, x, h, w))
  for (k in seq_len(nrow(rows))) {
    column <- paste0(rows$metric[k], "_", rows$horizon[k])
    est <- unname(a$augmented[1L, column] - a$clinical[1L, column])
    d <- unname(b$augmented[, column] - b$clinical[, column])
    add_test(paste("r4_metrics_external", cell, rows$metric[k], rows$horizon[k], sep = ":"),
             rows$delta[k], est, wp7_null_p(est, d), draws_n, seed, d, paired_method)
  }
}

# ---- endpoints: WP3 paired contrasts -------------------------------------------------------------------
say("WP3 endpoint contrasts")
spec <- r4_spec()
predictions_path <- prediction_path
prepared <- readRDS(used("tmp/r4/endpoints/main/prepared.rds"))
fold_files <- sort(list.files("tmp/r4/endpoints/main/folds", "\\.rds$", full.names = TRUE), method = "radix")
stopifnot(length(fold_files) == 100L)
records <- lapply(fold_files, function(f) readRDS(used(f)))
predictions <- do.call(rbind, lapply(records, function(r) cbind(analysis = r$key$analysis, r$predictions)))
os_trained <- attempt("os-trained scores", os_trained_scores(prepared))
analyses <- prepared$analyses
base <- prepared$frame
os_matrices <- function(rows, arm) {
  x <- os_trained$arms[[arm]]
  arm_matrices(x[x$patient_index %in% rows, ], os_trained$fold_of, rows)
}
refit_matrices <- function(analysis, endpoint, rows, arm) {
  fold_of <- lapply(seq_len(spec$repeats), function(r) r4_outer_folds(analyses[[analysis]]$data, analysis, r, spec))
  x <- predictions[predictions$analysis == analysis & predictions$endpoint == endpoint & predictions$arm == arm, ]
  arm_matrices(x, fold_of, rows)
}
sets <- list()
sets[["full_cohort:os"]] <- list(key = "TCGA|full", time = base$os_time_repo, event = base$os_event_repo,
                                 brier = TRUE, get = function(source, arm) os_matrices(seq_len(nrow(base)), arm))
m0 <- analyses$m0
sets[["m0:os"]] <- list(key = "TCGA|m0", time = m0$data$os_time_repo, event = m0$data$os_event_repo, brier = TRUE,
  get = function(source, arm) {
    if (source == "os_trained") os_matrices(m0$rows, arm) else refit_matrices("m0", "os", seq_len(nrow(m0$data)), arm)
  })
endpoint_set <- function(endpoint) {
  data <- r4_endpoint_frame(analyses$endpoints$data, endpoint)
  rows <- which(data$eligible)
  list(key = paste0("TCGA|", endpoint), time = data$os_time[rows], event = data$os_event[rows], brier = FALSE,
       get = function(source, arm) {
         if (source == "os_trained") os_matrices(rows, arm) else refit_matrices("endpoints", endpoint, rows, arm)
       })
}
sets[["endpoints:dss"]] <- endpoint_set("dss")
sets[["endpoints:pfi"]] <- endpoint_set("pfi")
paired <- read_table("r4_endpoints_paired")
wp3_id <- function(r, metric) paste("r4_endpoints", r$analysis, r$endpoint, paste0(r$comparator, "@", r$comparator_source),
                                    paste0(r$reference, "@", r$reference_source), metric, sep = ":")
for (name in names(sets)) {
  set <- sets[[name]]
  rows <- paired[paste(paired$analysis, paired$endpoint, sep = ":") == name & paired$status == "ok", ]
  seed <- wp7_seed(set$key)
  set.seed(seed)
  w <- if (set$key == "TCGA|full") full_weights else r4x_weights(length(set$time), draws_n)
  if (set$brier) {
    censor <- attempt(paste("censoring weights", name),
                      wp7_censor_matrix(set$time, set$event, spec$horizon, w, r3_censor_weights))
    point_censor <- r3_censor_weights(set$time, set$event, spec$horizon)$weight
  }
  cache <- list()
  arm <- function(source, a) {
    key <- paste(source, a)
    if (is.null(cache[[key]])) {
      m <- set$get(source, a)
      cache[[key]] <<- attempt(paste("concordance", name, key), list(
        point = unname(wp7_c(set$time, set$event, m$lp, matrix(1, length(set$time), 1L))),
        boot = wp7_c(set$time, set$event, m$lp, w),
        brier_point = if (set$brier) wp7_brier(set$time, set$event, spec$horizon, m$risk3, matrix(point_censor)),
        brier_boot = if (set$brier) wp7_brier(set$time, set$event, spec$horizon, m$risk3, censor * w)))
    }
    cache[[key]]
  }
  for (k in seq_len(nrow(rows))) {
    r <- rows[k, ]
    a <- arm(r$comparator_source, r$comparator)
    b <- arm(r$reference_source, r$reference)
    est <- a$point - b$point
    d <- a$boot - b$boot
    add_test(wp3_id(r, "delta_c"), r$delta_c, est, wp7_null_p(est, d), draws_n, seed, d, paired_method)
    if (set$brier && is.finite(r$delta_brier3)) {
      est <- a$brier_point - b$brier_point
      d <- a$brier_boot - b$brier_boot
      add_test(wp3_id(r, "delta_brier3"), r$delta_brier3, est, wp7_null_p(est, d), draws_n, seed, d, paired_method)
    }
  }
  say(name, ": ", nrow(rows), " contrasts")
}

# ---- nulls_panel_paired: WP1 paired panel contrasts -----------------------------------------------------
say("WP1 panel contrasts")
allqc <- matrix(NA_real_, n, 10L)
for (r in 1:10) for (fold in 1:5) {
  saved <- readRDS(used(sprintf("tmp/r4/nulls/panels/allqc_r%02d_f%d.rds", r, fold)))
  i <- match(saved$test_patients, patients)
  stopifnot(!anyNA(i), all(is.na(allqc[i, r])))
  allqc[i, r] <- saved$fits[["0"]]$lp
}
stopifnot(!anyNA(allqc))
panel_lp <- list(clinical = lp$clinical, ridge_eligible = lp$ridge_eligible, ridge_all_qc = allqc)
panel_point <- lapply(panel_lp, function(m) unname(wp7_c(time, event, m, matrix(1, n, 1L))))
panel_boot <- lapply(panel_lp, function(m) attempt("panel bootstrap", wp7_c(time, event, m, full_weights)))
panel_paired <- read_table("r4_nulls_panel_paired_bootstrap")
for (k in seq_len(nrow(panel_paired))) {
  arms <- strsplit(panel_paired$contrast[k], " minus ", fixed = TRUE)[[1L]]
  est <- panel_point[[arms[1L]]] - panel_point[[arms[2L]]]
  d <- panel_boot[[arms[1L]]] - panel_boot[[arms[2L]]]
  add_test(paste("r4_nulls_panel_paired", panel_paired$contrast[k], sep = ":"), panel_paired$delta_c[k], est,
           wp7_null_p(est, d), draws_n, wp7_seed("TCGA|full"), d, paired_method)
}

# ---- refit: WP4 saved draws -----------------------------------------------------------------------------
say("WP4 refit contrasts")
refit_draws <- read_table("r4_refit_draws")
refit <- read_table("r4_refit_summary")
full_fit <- refit_draws[refit_draws$draw == 0L, ]
resamples <- refit_draws[refit_draws$draw > 0L & refit_draws$status == "ok", ]
stopifnot(nrow(full_fit) == 1L, nrow(resamples) == 500L)
refit_estimators <- c("harrell_optimism_corrected", "bootstrap_632", "bootstrap_632plus")
for (k in which(refit$estimator %in% refit_estimators)) {
  row <- refit[k, ]
  a <- sub("_minus_clinical", "", row$contrast)
  delta <- function(x, set) x[[paste0(set, "_", a, "_", row$metric)]] - x[[paste0(set, "_clinical_", row$metric)]]
  apparent <- delta(full_fit, "boot")
  d <- delta(resamples, "boot")
  recomputed <- switch(row$estimator,
    harrell_optimism_corrected = apparent - mean(d - delta(resamples, "orig")),
    bootstrap_632 = 0.368 * apparent + 0.632 * mean(delta(resamples, "oob")),
    row$estimate)
  # The stored percentile interval is the resample distribution shifted by (apparent - estimate).
  shifted <- d - (apparent - row$estimate)
  stopifnot(max(abs(stats::quantile(shifted, c(0.025, 0.975), names = FALSE) -
                      c(row$interval_low, row$interval_high))) < 1e-8)
  add_test(paste("r4_refit", row$contrast, row$metric, row$estimator, sep = ":"), row$estimate, recomputed,
           wp7_null_p(row$estimate, d, centre = apparent), length(d), row$seed, NULL,
           "saved refit resamples, null-centred location-shifted distribution, two-sided", tolerance = 1e-8)
}

say("inventory")
source("analysis/r4/inference/inventory.R")

# ---- provenance ----------------------------------------------------------------------------------------
item <- function(section, name, value) data.frame(section = section, item = name, value = as.character(value))
inputs_used <- sort(inputs_used, method = "radix")
code <- sort(c(code_files, "analysis/r4/inference/inventory.R", "analysis/r4/inference/amendment.md"), method = "radix")
# Patient-level inputs live in ignored scratch; only their hashes are recorded.
provenance <- rbind(
  item("input_md5", inputs_used, unname(tools::md5sum(inputs_used))),
  item("code_md5", code, unname(tools::md5sum(code))),
  item("software", c("R", "survival", "rng"),
       c(as.character(getRversion()), as.character(utils::packageVersion("survival")),
         paste(RNGkind(), collapse = " / "))),
  item("seed", paste0("stream:", names(wp7_streams)), vapply(names(wp7_streams), wp7_seed, numeric(1))),
  item("setting", c("bootstrap_draws", "family_wise_level"), c(draws_n, 0.05)),
  item("exclusion", "non-finite bootstrap replicates", sum(do.call(rbind, tests)$nonfinite)))
write_out(provenance, "provenance")
write_out(data.frame(item = c("elapsed_seconds", "recomputed_after_runtime_fault"),
                     value = c(round(proc.time()[["elapsed"]] - started), length(retries))), "runtime")
for (m in retries) message("retried: ", m)
say("finished; ", length(retries), " retries")
