# Round 4 WP2: censoring, discrimination and calibration of saved predictions and locked scores.
#   Rscript analysis/r4/metrics/run.R [--draws N] [--output-dir DIR]
# Rules: docs/R4_SPEC.md (WP2) and docs/R4_METRICS.md section 1. Nothing is refitted except the
# calibration slopes and curves. Only aggregate tables and figures are written.
# Needs the stored benchmark predictions and the Round 3 score files (run_pipeline.ps1 -R3External).
args <- commandArgs(trailingOnly = TRUE)
invisible(compiler::enableJIT(0L))
option <- function(flag, default) {
  i <- match(flag, args)
  if (is.na(i)) default else args[i + 1L]
}
stopifnot(length(args) %% 2L == 0L, all(args[seq_along(args) %% 2L == 1L] %in% c("--draws", "--output-dir")))
n_draws <- as.integer(option("--draws", 2000L))
output_dir <- option("--output-dir", NA_character_)
if (n_draws != 2000L && is.na(output_dir)) stop("A pilot (--draws) needs --output-dir so tracked tables stay unchanged.")
stopifnot(Sys.setlocale("LC_ALL", "C") == "C")
start <- proc.time()[["elapsed"]]
source("analysis/00_config.R")
source("analysis/functions/io.R")
source("analysis/functions/tcga_metadata.R")
source("analysis/functions/patient_samples.R")
source("analysis/functions/r2_transfer.R")
source("analysis/functions/r3_external_core.R")
source("analysis/functions/r3_external_inputs.R")
source("analysis/r4/metrics/functions.R")
suppressPackageStartupMessages(library(survival))
options(matprod = "blas")

table_dir <- if (is.na(output_dir)) DIRS$tables else output_dir
figure_dir <- if (is.na(output_dir)) DIRS$figures else output_dir
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
base_seed <- 2026122302L
label_conditional <- sprintf("95%% percentile interval, %d patient draws, conditional on saved fits", n_draws)

# R on this machine occasionally raises spurious base-R errors (docs/R2_REFIT.md). Every wrapped block
# is deterministic (draws are fixed beforehand), so it is recomputed, never dropped, and logged.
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

checks <- list()
check <- function(name, cohort, got, expected, tolerance) {
  stopifnot(length(got) == length(expected), length(got) > 0L, all(is.finite(got)), all(is.finite(expected)))
  difference <- max(abs(got - expected))
  checks[[length(checks) + 1L]] <<- data.frame(check = name, cohort = cohort, n_compared = length(got),
                                               max_abs_difference = difference, tolerance = tolerance,
                                               pass = difference <= tolerance)
  if (difference > tolerance) stop("Reproduction check failed: ", name, " (", cohort, ") ", difference)
}

# Uno C through survival, as an independent check on the real data.
survival_uno <- function(time, event, x, tau) {
  unname(concordance(Surv(time, event) ~ x, reverse = TRUE, timewt = "n/G2", ymax = tau)$concordance)
}

# ---- TCGA benchmark -------------------------------------------------------------
prediction_path <- file.path(DIRS$tables, "nested_benchmark_predictions.csv")
p <- read.csv(prediction_path, stringsAsFactors = FALSE)
stopifnot(!anyNA(p[, c("patient_barcode", "os_time", "os_event", "lp", "risk3", "repeat_id", "fold", "strategy")]))
patients <- sort(unique(p$patient_barcode), method = "radix")
strategies <- c("clinical", "de_only", "survival_only", "hydra", "matched_control", "ridge_eligible")
repeats <- sort(unique(p$repeat_id))
n <- length(patients)
stopifnot(n == 517L, length(repeats) == 10L, setequal(strategies, p$strategy),
          nrow(p) == n * length(repeats) * length(strategies))
lp <- array(NA_real_, c(n, length(repeats), length(strategies)), list(NULL, NULL, strategies))
risk <- lp
fold <- matrix(NA_integer_, n, length(repeats))
time <- event <- NULL
for (s in strategies) {
  for (r in seq_along(repeats)) {
    q <- p[p$strategy == s & p$repeat_id == repeats[r], ]
    i <- match(patients, q$patient_barcode)
    stopifnot(nrow(q) == n, !anyNA(i))
    q <- q[i, ]
    if (is.null(time)) {
      time <- q$os_time
      event <- q$os_event
    }
    if (s == strategies[1L]) fold[, r] <- q$fold
    stopifnot(identical(q$os_time, time), identical(q$os_event, event), identical(q$fold, fold[, r]))
    lp[, r, s] <- q$lp
    risk[, r, s] <- q$risk3
  }
}
horizons <- m_horizons("days")
support <- list()
tcga_support <- do.call(rbind, lapply(names(horizons), function(h) {
  cbind(cohort = "TCGA-KIRC", cell = "TCGA-KIRC|benchmark", time_unit = "days", horizon = h,
        m_support(time, event, horizons[[h]]))
}))
support$tcga <- tcga_support
available <- tcga_support$horizon[tcga_support$status == "available"]
draws <- m_draws(n, n_draws, base_seed)
ones <- matrix(1, n, 1L)

evaluated <- list()
for (r in seq_along(repeats)) {
  scores <- matrix(lp[, r, ], n, length(strategies), dimnames = list(NULL, strategies))
  evaluated[[r]] <- list(
    point = attempt(paste("point concordance, repeat", r),
                    m_evaluate(time, event, scores, horizons[available], ones, fold[, r])),
    boot = attempt(paste("bootstrap concordance, repeat", r),
                   m_evaluate(time, event, scores, horizons[available], draws$mult, fold[, r])))
  message(sprintf("concordance repeat %d/%d done (%.0f s)", r, length(repeats), proc.time()[["elapsed"]] - start))
}

slope_point <- array(NA_real_, c(length(repeats), length(strategies)), list(NULL, strategies))
slope_boot <- array(NA_real_, c(n_draws, length(repeats), length(strategies)), list(NULL, NULL, strategies))
for (s in strategies) {
  for (r in seq_along(repeats)) {
    x <- lp[, r, s]
    slope_point[r, s] <- m_cox_slope(time, event, x)
    slope_boot[, r, s] <- attempt(paste("bootstrap slope", s, r), vapply(seq_len(n_draws), function(b) {
      i <- draws$index[, b]
      m_cox_slope(time[i], event[i], x[i])
    }, numeric(1)))
  }
  message(sprintf("slopes for %s done (%.0f s)", s, proc.time()[["elapsed"]] - start))
}

# Metric catalogue: which evaluate() column feeds which reported row.
catalogue <- rbind(
  data.frame(metric = "uno_c", horizon = names(horizons), column = paste0("uno_c_", names(horizons))),
  data.frame(metric = "auc", horizon = names(horizons), column = paste0("auc_", names(horizons))),
  data.frame(metric = "within_fold_uno_c", horizon = names(horizons), column = paste0("within_uno_c_", names(horizons))),
  data.frame(metric = c("harrell_c", "within_fold_harrell_c"), horizon = "all",
             column = c("harrell_c", "within_harrell_c")))
horizon_status <- function(table, h) {
  if (h == "all") return(list(status = "available", reason = ""))
  row <- table[table$horizon == h, ]
  list(status = row$status, reason = row$reason)
}
repeat_rows <- list()
summary_rows <- list()
for (k in seq_len(nrow(catalogue))) {
  m <- catalogue[k, ]
  st <- horizon_status(tcga_support, m$horizon)
  values <- function(part, s) {
    sapply(seq_along(repeats), function(r) evaluated[[r]][[part]][[s]][, m$column])
  }
  clinical_point <- if (st$status == "available") values("point", "clinical")
  clinical_boot <- if (st$status == "available") rowMeans(values("boot", "clinical"))
  for (s in strategies) {
    row <- data.frame(cohort = "TCGA-KIRC", strategy = s, metric = m$metric, horizon = m$horizon,
                      estimate = NA_real_, lower = NA_real_, upper = NA_real_, delta_vs_clinical = NA_real_,
                      delta_lower = NA_real_, delta_upper = NA_real_, valid_draws = 0L, draws = n_draws,
                      repeats = length(repeats), status = st$status, reason = st$reason,
                      uncertainty = label_conditional)
    if (st$status == "available") {
      point <- values("point", s)
      boot <- rowMeans(values("boot", s))
      interval <- m_interval(boot)
      row$estimate <- mean(point)
      row[, c("lower", "upper", "valid_draws")] <- interval[, c("lower", "upper", "valid")]
      if (s != "clinical") {
        delta <- m_interval(boot - clinical_boot)
        row$delta_vs_clinical <- mean(point) - mean(clinical_point)
        row$delta_lower <- delta$lower
        row$delta_upper <- delta$upper
      }
      repeat_rows[[length(repeat_rows) + 1L]] <- data.frame(strategy = s, repeat_id = repeats, metric = m$metric,
                                                            horizon = m$horizon, estimate = point)
    } else {
      repeat_rows[[length(repeat_rows) + 1L]] <- data.frame(strategy = s, repeat_id = repeats, metric = m$metric,
                                                            horizon = m$horizon, estimate = NA_real_)
    }
    summary_rows[[length(summary_rows) + 1L]] <- row
  }
}
tcga_summary <- do.call(rbind, summary_rows)
tcga_repeat <- do.call(rbind, repeat_rows)
tcga_repeat <- rbind(tcga_repeat, data.frame(
  strategy = rep(strategies, each = length(repeats)), repeat_id = repeats, metric = "cox_calibration_slope",
  horizon = "all", estimate = as.vector(slope_point)))

slope_rows <- lapply(strategies, function(s) {
  interval <- m_interval(rowMeans(matrix(slope_boot[, , s], n_draws)))
  three <- tcga_support[tcga_support$horizon == "3y", ]
  data.frame(cohort = "TCGA-KIRC", cell = "TCGA-KIRC|benchmark", model = s, slope_type = "cox_calibration_slope",
             estimate = mean(slope_point[, s]), lower = interval$lower, upper = interval$upper,
             valid_draws = interval$valid, draws = n_draws, n = n, events = sum(event),
             absolute_calibration_3y = if (three$status == "available") "available" else "unavailable",
             absolute_calibration_reason = three$reason, uncertainty = label_conditional)
})

# Regression checks against stored results.
stored <- read.csv(file.path(DIRS$tables, "nested_benchmark_repeat_metrics.csv"))
i <- cbind(match(stored$repeat_id, repeats), match(stored$strategy, strategies))
check("Cox calibration slope per repeat", "TCGA-KIRC", slope_point[i], stored$calibration_slope, 1e-8)
stored_summary <- read.csv(file.path(DIRS$tables, "nested_benchmark_summary.csv"))
check("mean Cox calibration slope", "TCGA-KIRC", colMeans(slope_point)[stored_summary$strategy],
      stored_summary$mean_calibration_slope, 1e-8)
check("Harrell C per repeat", "TCGA-KIRC",
      mapply(function(r, s) evaluated[[r]]$point[[s]][1L, "harrell_c"], i[, 1L], stored$strategy),
      stored$c, 1e-10)
# The bootstrap machinery, run with the stage-31 seed and draw count, must give the stored intervals.
stage31 <- m_draws(n, 1000L, RESAMPLING$seed + 31L)
stage31_c <- lapply(seq_along(repeats), function(r) {
  scores <- matrix(lp[, r, ], n, length(strategies), dimnames = list(NULL, strategies))
  attempt(paste("stage-31 bootstrap, repeat", r),
          m_evaluate(time, event, scores, horizons[character()], stage31$mult))
})
stage31_mean <- function(s) rowMeans(sapply(stage31_c, function(x) x[[s]][, "harrell_c"]))
others <- setdiff(stored_summary$strategy, "clinical")
stage31_ci <- sapply(others, function(s) unlist(m_interval(stage31_mean(s) - stage31_mean("clinical"))[, 1:2]))
j <- match(others, stored_summary$strategy)
check("stage-31 bootstrap interval of the change in Harrell C", "TCGA-KIRC", as.vector(stage31_ci),
      as.vector(rbind(stored_summary$patient_bootstrap_ci_low[j], stored_summary$patient_bootstrap_ci_high[j])), 1e-10)
within <- read.csv(file.path(DIRS$tables, "within_fold.csv"))
d <- tcga_summary[tcga_summary$metric == "within_fold_harrell_c", ]
check("within-fold change in C", "TCGA-KIRC", d$delta_vs_clinical[match(within$strategy, d$strategy)],
      within$delta_c, 1e-9)
got <- expected <- numeric()
for (h in available) {
  for (s in strategies) {
    for (r in seq_along(repeats)) {
      got <- c(got, evaluated[[r]]$point[[s]][1L, paste0("uno_c_", h)])
      expected <- c(expected, survival_uno(time, event, lp[, r, s], horizons[[h]]))
    }
  }
}
check("Uno truncated C vs survival::concordance", "TCGA-KIRC", got, expected, 1e-10)

# ---- 3-year calibration curves (TCGA only) --------------------------------------
curve_rows <- list()
distribution_rows <- list()
nonconverged <- 0L
if (tcga_support$status[tcga_support$horizon == "3y"] == "available") {
  t3 <- horizons[["3y"]]
  point_ipcw <- m_ipcw(time, event, t3, m_censor(time, event, ones), ones)
  boot_ipcw <- m_ipcw(time, event, t3, m_censor(time, event, draws$mult), draws$mult)
  observed_km <- 1 - summary(survfit(Surv(time, event) ~ 1), times = t3)$surv
  censored_before <- event == 0 & time <= t3
  breaks <- seq(0, 1, 0.05)
  for (s in strategies) {
    range <- m_supported_range(risk[, , s])
    grid <- seq(range[1L], range[2L], length.out = 101L)
    point <- matrix(NA_real_, 101L, length(repeats))
    total <- matrix(0, 101L, n_draws)
    for (r in seq_along(repeats)) {
      design <- m_calibration_design(risk[, r, s], grid)
      fit <- m_calibration_fit(design, point_ipcw$status, point_ipcw$weight[, 1L])
      stopifnot(fit$converged)
      point[, r] <- fit$observed
      total <- total + attempt(paste("bootstrap calibration", s, r), vapply(seq_len(n_draws), function(b) {
        m_calibration_fit(design, boot_ipcw$status, boot_ipcw$weight[, b], start = fit$coefficients)$observed
      }, numeric(101L)))
    }
    boot <- total / length(repeats)
    valid <- colSums(!is.finite(boot)) == 0L
    nonconverged <- nonconverged + sum(!valid)
    band <- apply(boot[, valid, drop = FALSE], 1L, quantile, probs = c(0.025, 0.975))
    curve_rows[[s]] <- data.frame(strategy = s, horizon_days = t3, predicted_risk = grid,
                                  observed_risk = rowMeans(point), lower = band[1L, ], upper = band[2L, ],
                                  valid_draws = sum(valid))
    bin <- apply(risk[, , s], 2L, function(x) findInterval(x, breaks, rightmost.closed = TRUE))
    count <- function(keep) rowMeans(apply(bin, 2L, function(b) tabulate(b[keep], length(breaks) - 1L)))
    inside <- risk[, , s] >= range[1L] & risk[, , s] <= range[2L]
    distribution_rows[[s]] <- data.frame(
      strategy = s, bin_low = head(breaks, -1L), bin_high = breaks[-1L],
      mean_events_by_3y = count(point_ipcw$status == 1),
      mean_followed_beyond_3y = count(time > t3),
      mean_censored_by_3y = count(censored_before),
      supported_low = range[1L], supported_high = range[2L], fraction_predictions_supported = mean(inside),
      mean_predicted_risk = mean(risk[, , s]), km_observed_risk = observed_km)
    message(sprintf("calibration curve %s done (%.0f s)", s, proc.time()[["elapsed"]] - start))
  }
}

# ---- External locked scores -----------------------------------------------------
score_dir <- "tmp/r3-external/scores"
flow <- read.csv(file.path(DIRS$tables, "r3_external_flow.csv"), stringsAsFactors = FALSE)
r3_metrics <- read.csv(file.path(DIRS$tables, "r3_external_metrics.csv"), stringsAsFactors = FALSE)
stopifnot(nrow(flow) == 14L)
score_file <- function(cell) file.path(score_dir, paste0(gsub("[^A-Za-z0-9]+", "_", cell), "_scores.csv"))
absent <- score_file(flow$cell)[!file.exists(score_file(flow$cell))]
if (length(absent)) stop("Round 3 score files are missing (run run_pipeline.ps1 -R3External): ", absent[1L])
model <- r3_check_model()
stopifnot(!any(grepl("hazard|baseline|basehaz", names(model))))
no_hazard <- "locked model has no training baseline hazard; time origin not verified as transferable"
cptac <- r3_cptac_labels()
labels <- list("GSE29609" = r3_gse29609_labels(), "E-MTAB-1980" = r3_emtab_labels(),
               "CPTAC-3" = data.frame(sample = cptac$patient, os_time = cptac$os_time, os_event = cptac$os_event),
               "Dartmouth" = r3_dartmouth_labels())
units <- c("GSE29609" = "unverified", "E-MTAB-1980" = "months", "CPTAC-3" = "days", "Dartmouth" = "days")
seed_offset <- c("GSE29609" = 1L, "E-MTAB-1980" = 2L, "CPTAC-3" = 3L, "Dartmouth|D1" = 4L, "Dartmouth|D2" = 5L)
external_rows <- list()
for (k in seq_len(nrow(flow))) {
  cell <- flow$cell[k]
  cohort <- flow$cohort[k]
  path <- score_file(cell)
  stopifnot(identical(unname(tools::md5sum(path)), flow$score_md5[k]))
  dat <- transfer_join_labels(read.csv(path, stringsAsFactors = FALSE), labels[[cohort]])
  dat <- dat[order(dat$sample, method = "radix"), ]
  m <- nrow(dat)
  stopifnot(m == flow$n_paired[k], sum(dat$os_event) == flow$n_events_paired[k])
  h_all <- m_horizons(units[[cohort]])
  sup <- do.call(rbind, lapply(names(h_all), function(h) {
    cbind(cohort = cohort, cell = cell, time_unit = units[[cohort]], horizon = h,
          m_support(dat$os_time, dat$os_event, h_all[[h]]))
  }))
  support[[cell]] <- sup
  use <- h_all[sup$horizon[sup$status == "available"]]
  key <- if (cohort == "Dartmouth") paste0("Dartmouth|", sub(".*\\|", "", cell)) else cohort
  seed <- base_seed + seed_offset[[key]]
  boot_draws <- m_draws(m, n_draws, seed)
  x <- cbind(clinical = dat$clinical_lp, augmented = dat$augmented_lp)
  point <- attempt(paste("point", cell), m_evaluate(dat$os_time, dat$os_event, x, use, matrix(1, m, 1L)))
  boot <- attempt(paste("bootstrap", cell), m_evaluate(dat$os_time, dat$os_event, x, use, boot_draws$mult))
  reference <- r3_metrics[r3_metrics$cell == cell, ]
  check("Harrell C vs Round 3", cell, c(point$clinical[1L, "harrell_c"], point$augmented[1L, "harrell_c"]),
        reference$estimate[match(c("clinical_c", "augmented_c"), reference$metric)], 1e-9)
  if (length(use)) {
    check("Uno truncated C vs survival::concordance", cell,
          unlist(lapply(names(use), function(h) point$augmented[1L, paste0("uno_c_", h)])),
          vapply(names(use), function(h) survival_uno(dat$os_time, dat$os_event, dat$augmented_lp, use[[h]]),
                 numeric(1)), 1e-10)
  }
  meta <- data.frame(cohort = cohort, cell = cell, orientation = flow$orientation[k], variant = flow$variant[k],
                     analysis_label = flow$analysis_label[k], time_unit = units[[cohort]], n = m,
                     events = sum(dat$os_event), seed = seed)
  for (row in seq_len(nrow(catalogue))) {
    mt <- catalogue[row, ]
    if (grepl("^within", mt$metric)) next
    st <- horizon_status(sup, mt$horizon)
    out <- cbind(meta, metric = mt$metric, horizon = mt$horizon, clinical = NA_real_, clinical_lower = NA_real_,
                 clinical_upper = NA_real_, augmented = NA_real_, augmented_lower = NA_real_,
                 augmented_upper = NA_real_, delta = NA_real_, delta_lower = NA_real_, delta_upper = NA_real_,
                 valid_draws = 0L, draws = n_draws, status = st$status, reason = st$reason,
                 uncertainty = label_conditional)
    if (st$status == "available") {
      a <- boot$clinical[, mt$column]
      b <- boot$augmented[, mt$column]
      ia <- m_interval(a)
      ib <- m_interval(b)
      id <- m_interval(b - a)
      out$clinical <- point$clinical[1L, mt$column]
      out$clinical_lower <- ia$lower
      out$clinical_upper <- ia$upper
      out$augmented <- point$augmented[1L, mt$column]
      out$augmented_lower <- ib$lower
      out$augmented_upper <- ib$upper
      out$delta <- out$augmented - out$clinical
      out$delta_lower <- id$lower
      out$delta_upper <- id$upper
      out$valid_draws <- id$valid
    }
    external_rows[[length(external_rows) + 1L]] <- out
  }
  for (mod in c("clinical", "augmented")) {
    values <- x[, mod]
    interval <- m_interval(attempt(paste("slope", cell, mod), vapply(seq_len(n_draws), function(b) {
      i <- boot_draws$index[, b]
      if (!any(dat$os_event[i] == 1)) return(NA_real_)
      m_cox_slope(dat$os_time[i], dat$os_event[i], values[i])
    }, numeric(1))))
    slope_rows[[length(slope_rows) + 1L]] <- data.frame(
      cohort = cohort, cell = cell, model = mod, slope_type = "relative_risk_slope",
      estimate = m_cox_slope(dat$os_time, dat$os_event, values), lower = interval$lower, upper = interval$upper,
      valid_draws = interval$valid, draws = n_draws, n = m, events = sum(dat$os_event),
      absolute_calibration_3y = "unavailable", absolute_calibration_reason = no_hazard,
      uncertainty = label_conditional)
  }
  message(sprintf("external %s done (%.0f s)", cell, proc.time()[["elapsed"]] - start))
}
external <- do.call(rbind, external_rows)
slopes <- do.call(rbind, slope_rows)
support <- do.call(rbind, support)
rownames(external) <- rownames(slopes) <- rownames(support) <- NULL

# ---- Write ----------------------------------------------------------------------
tidy <- function(d) {
  for (name in names(d)) if (is.double(d[[name]])) d[[name]] <- signif(d[[name]], 10)
  rownames(d) <- NULL
  d
}
write_table <- function(d, name) {
  write_csv_atomic(tidy(d), file.path(table_dir, paste0("r4_metrics_", name, ".csv")))
}
write_table(support, "support")
write_table(tcga_repeat, "tcga_repeat")
write_table(tcga_summary, "tcga_summary")
write_table(external, "external")
write_table(slopes, "slopes")
curves <- do.call(rbind, curve_rows)
distribution <- do.call(rbind, distribution_rows)
write_table(curves, "calibration_curve")
write_table(distribution, "calibration_distribution")
write_table(do.call(rbind, checks), "reproduction")

source("analysis/r4/metrics/figures.R")
r4_figures(table_dir, figure_dir)

inputs <- c(prediction_path,
            file.path(DIRS$tables, c("nested_benchmark_repeat_metrics.csv", "nested_benchmark_summary.csv",
                                     "within_fold.csv", "r3_external_flow.csv", "r3_external_metrics.csv")),
            "data/processed/gse29609_series_matrix.rds",
            "data/raw/arrayexpress/E-MTAB-1980/supplementary_table_1.xlsx",
            "tmp/r3-external/cptac3/clinical_outcomes.csv", "tmp/r3-external/dartmouth/clinical_outcomes.csv",
            "tmp/r2-transfer/locked_model.rds", score_file(flow$cell))
code <- c("analysis/r4/metrics/functions.R", "analysis/r4/metrics/run.R", "analysis/r4/metrics/figures.R",
          "analysis/tests/r4_metrics.R")
item <- function(section, name, value) data.frame(section = section, item = name, value = as.character(value))
provenance <- rbind(
  item("input_md5", inputs, unname(tools::md5sum(inputs))),
  item("code_md5", code, unname(tools::md5sum(code))),
  item("software", c("R", "survival", "splines", "rng"),
       c(as.character(getRversion()), as.character(packageVersion("survival")),
         as.character(packageVersion("splines")), paste(RNGkind(), collapse = " / "))),
  item("seed", c("tcga_bootstrap", paste0("external_", names(seed_offset))), c(base_seed, base_seed + seed_offset)),
  item("setting", c("draws", "workers", "min_censoring_survival", "min_events", "min_controls"),
       c(n_draws, 1, m_min_g, m_min_events, m_min_controls)),
  item("exclusion", "TCGA-KIRC patients excluded from the saved 517", 0),
  item("exclusion", paste0(flow$cell, " (Round 3 covariate rows not evaluated)"), flow$n_covariate_rows - flow$n_paired),
  item("failure", "retried computations (transient R errors)", length(retries)),
  item("failure", "nonconverged calibration draws", nonconverged),
  item("run", "elapsed_seconds", round(proc.time()[["elapsed"]] - start)))
write_table(provenance, "provenance")
message(sprintf("R4 metrics finished in %.0f seconds; %d retries, %d nonconverged calibration draws.",
                proc.time()[["elapsed"]] - start, length(retries), nonconverged))
