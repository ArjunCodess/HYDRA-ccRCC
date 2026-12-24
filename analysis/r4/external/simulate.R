# WP6 step 4: scenario-based simulation of the CPTAC-3 comparison. For true Harrell delta C of
# 0, 0.01, 0.025 and 0.05 it estimates the coverage of the percentile bootstrap interval and the
# probability that it excludes zero, at 171 patients and at larger sizes. This is a design analysis
# under stated assumptions, not a power statement about the observed estimate.
#   Rscript analysis/r4/external/simulate.R [--workers 2] [--benchmark]
source("analysis/r4/external/setup.R")
source("analysis/r4/external/cptac.R")
args <- commandArgs(trailingOnly = TRUE)
workers <- if ("--workers" %in% args) as.integer(args[match("--workers", args) + 1L]) else 2L
stopifnot(workers %in% 1:2)

data <- r4x_cptac_data()
model <- r4x_score_model(data$clinical_lp, data$augmented_lp)
cens <- r4x_censor_dist(data$os_time, data$os_event)
weibull <- survreg(Surv(os_time, os_event) ~ 1, data = data, dist = "weibull")
shape <- 1 / weibull$scale
clinical_c <- r4x_c(data$os_time, data$os_event, data$clinical_lp)
event_fraction <- mean(data$os_event)

# ---- calibration and an independent check of the achieved truth -------------------------------------
cal_file <- file.path(R4X$scratch, "calibration.rds")
key <- list(model = model, cens = cens, shape = shape, clinical_c = clinical_c, event_fraction = event_fraction,
            deltas = r4x_sim_deltas, size = r4x_population_size,
            functions = unname(tools::md5sum("analysis/r4/external/functions.R")))
if (file.exists(cal_file) && identical(readRDS(cal_file)$key, key)) {
  calibration <- readRDS(cal_file)$calibration
} else {
  pop <- r4x_population(model, cens, r4x_population_size, seed = r4x_seed + 10L)
  cals <- lapply(r4x_sim_deltas, function(delta) {
    cal <- r4x_calibrate(pop, clinical_c, delta, event_fraction, shape)
    message(sprintf("calibrated delta %.3f in %d iterations", delta, cal$iterations))
    cal
  })
  rm(pop)
  invisible(gc())
  pop <- r4x_population(model, cens, r4x_population_size, seed = r4x_seed + 11L)
  checks <- lapply(cals, function(cal) r4x_evaluate(pop, cal$beta1, cal$beta2, cal$scale, shape))
  rm(pop)
  invisible(gc())
  calibration <- list(cals = cals, checks = checks)
  saveRDS(list(key = key, calibration = calibration), cal_file)
}
cals <- calibration$cals
cal_table <- do.call(rbind, lapply(seq_along(cals), function(s) {
  cal <- cals[[s]]
  chk <- calibration$checks[[s]]
  data.frame(scenario_delta_c = r4x_sim_deltas[s], beta_clinical = cal$beta1, beta_added = cal$beta2,
             weibull_shape = shape, weibull_scale_days = cal$scale, score_pearson = model$rho,
             event_fraction = cal$event_fraction, population_clinical_c = cal$clinical_c,
             population_augmented_c = cal$augmented_c, population_delta_c = cal$delta_c,
             independent_clinical_c = chk$clinical_c, independent_delta_c = chk$delta_c,
             independent_event_fraction = chk$event_fraction, population_size = r4x_population_size)
}))
r4x_write(cal_table, "simulation_calibration")

# ---- simulated cohorts, checkpointed in blocks --------------------------------------------------
plan <- do.call(rbind, lapply(seq_along(r4x_sim_deltas), function(s) {
  do.call(rbind, lapply(seq_along(r4x_sim_sizes), function(m) {
    block <- if (r4x_sim_sizes[m] >= 1000L) 25L else 100L
    start <- seq(1L, r4x_sim_cohorts, by = block)
    data.frame(scenario = s, size = m, start = start, end = pmin(start + block - 1L, r4x_sim_cohorts))
  }))
}))
# Small sizes first, so that the main 171-patient results exist early.
plan <- plan[order(plan$size, plan$scenario, plan$start), ]
config <- digest::digest(list(key[names(key) != "functions"], cals, r4x_sim_draws, r4x_sim_cohorts,
                              r4x_sim_sizes, r4x_seed,
                              unname(tools::md5sum("analysis/r4/external/functions.R"))))
dir <- file.path(R4X$scratch, "sim", substr(config, 1L, 12L))
dir.create(dir, recursive = TRUE, showWarnings = FALSE)
plan$file <- file.path(dir, sprintf("s%d_m%d_%04d.rds", plan$scenario, plan$size, plan$start))

run_block <- function(row, model, cens, cals, shape, draws, sizes) {
  cal <- cals[[row$scenario]]
  retries <- 0L
  out <- lapply(row$start:row$end, function(cohort) {
    seed <- r4x_cohort_seed(row$scenario, row$size, cohort)
    # A retry reruns the same seed, so it cannot change a result; it only survives a runtime fault.
    for (attempt in 1:5) {
      v <- tryCatch(r4x_one_cohort(model, cens, cal, shape, sizes[row$size], draws, seed), error = identity)
      if (!inherits(v, "error")) return(v)
      retries <<- retries + 1L
    }
    stop("cohort failed five times: ", conditionMessage(v))
  })
  x <- do.call(rbind, out)
  stopifnot(all(is.finite(x)))
  part <- paste0(row$file, ".part")
  saveRDS(list(x = x, retries = retries), part)
  file.rename(part, row$file)
}

todo <- plan[!file.exists(plan$file), ]
if ("--benchmark" %in% args) {
  for (m in seq_along(r4x_sim_sizes)) {
    t <- system.time(for (i in 1:3) {
      r4x_one_cohort(model, cens, cals[[2L]], shape, r4x_sim_sizes[m], r4x_sim_draws, i)
    })[["elapsed"]] / 3
    message(sprintf("n = %d: %.3f s per cohort; %.1f core-hours for all scenarios", r4x_sim_sizes[m], t,
                    t * r4x_sim_cohorts * length(r4x_sim_deltas) / 3600))
  }
  quit(save = "no")
}
resumed <- nrow(plan) - nrow(todo)
if (nrow(todo)) {
  cluster <- parallel::makeCluster(workers)
  parallel::clusterEvalQ(cluster, {
    invisible(compiler::enableJIT(0L))
    Sys.setlocale("LC_ALL", "C")
    source("analysis/r4/external/functions.R")
    NULL
  })
  rows <- split(todo, seq_len(nrow(todo)))
  batches <- split(rows, ceiling(seq_along(rows) / (workers * 4L)))
  done <- 0L
  for (batch in batches) {
    parallel::clusterApplyLB(cluster, batch, run_block, model = model, cens = cens, cals = cals,
                             shape = shape, draws = r4x_sim_draws, sizes = r4x_sim_sizes)
    done <- done + length(batch)
    message(sprintf("%s blocks %d of %d", format(Sys.time(), "%H:%M:%S"), done, length(rows)))
  }
  parallel::stopCluster(cluster)
}

# ---- summaries ----------------------------------------------------------------------------------------
retries <- 0L
results <- list()
for (s in seq_along(r4x_sim_deltas)) {
  for (m in seq_along(r4x_sim_sizes)) {
    files <- plan$file[plan$scenario == s & plan$size == m]
    files <- files[order(files)]
    parts <- lapply(files, readRDS)
    retries <- retries + sum(vapply(parts, `[[`, integer(1), "retries"))
    x <- do.call(rbind, lapply(parts, `[[`, "x"))
    stopifnot(nrow(x) == r4x_sim_cohorts)
    truth <- r4x_sim_deltas[s]
    row <- cbind(data.frame(scenario_delta_c = truth, n = r4x_sim_sizes[m],
                            size_multiple = r4x_sim_sizes[m] / r4x_sim_sizes[1L],
                            bootstrap_draws = r4x_sim_draws), r4x_summarise(x, truth))
    checked <- calibration$checks[[s]]$delta_c
    row$independent_truth <- checked
    row$coverage_at_independent_truth <- mean(x[, "lower"] <= checked & checked <= x[, "upper"])
    results[[length(results) + 1L]] <- row
  }
}
results <- do.call(rbind, results)
r4x_write(results, "simulation_power")

assumptions <- data.frame(
  assumption = c("scores", "hazard", "true delta C", "clinical C", "events", "censoring", "interval",
                 "conditioning", "cohorts", "interpretation"),
  statement = c(
    sprintf("Clinical and augmented scores: smoothed bootstrap (kernel %.2g) of the 171 observed CPTAC-3 pairs, Pearson %.3f.",
            model$kernel, model$rho),
    sprintf("Proportional hazards, Weibull baseline with shape %.3f (marginal fit to the 171 patients); the log hazard is linear in the clinical score and in the part of the augmented score uncorrelated with it.", shape),
    "Population Harrell C of the augmented minus the clinical score under the simulated censoring distribution; both scoring rules are fixed.",
    sprintf("Population clinical Harrell C held at the observed %.4f in every scenario.", clinical_c),
    sprintf("Expected event fraction held at 30/171 = %.4f, so larger cohorts have proportionally more events.", event_fraction),
    "Independent of scores and event times, drawn from the reverse Kaplan-Meier distribution of CPTAC-3 follow-up; times rounded up to days.",
    "95% percentile interval from 1,000 paired patient-bootstrap draws, as in Round 3.",
    "Conditional on the locked TCGA coefficients; model-fitting uncertainty is not simulated.",
    "2,000 simulated cohorts per scenario and size; Monte Carlo standard errors are in the results table.",
    "Design scenarios fixed before simulation. None is an estimate of the true effect, and no observed power is claimed."))
r4x_write(assumptions, "simulation_assumptions")

r4x_finish("simulate", c("analysis/r4/external/functions.R", "analysis/r4/external/simulate.R",
                         "analysis/r4/external/cptac.R", "tmp/r3-external/cptac3/clinical_outcomes.csv"),
           seeds = c(r4x_seed + 10L, r4x_seed + 11L, r4x_cohort_seed(1L, 1L, 1L),
                     r4x_cohort_seed(length(r4x_sim_deltas), length(r4x_sim_sizes), r4x_sim_cohorts)),
           notes = sprintf("workers %d; blocks resumed from checkpoint %d of %d; runtime retries %d",
                           workers, resumed, nrow(plan), retries))
