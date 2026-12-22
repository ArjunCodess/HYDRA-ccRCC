# Scoring, paired differences and patient bootstrap for the Round 3 baselines.
# Conventions are those of analysis/31_nested_selection_benchmark.R: predictions
# of the five test folds are pooled within a repeat, Harrell C comes from
# survival::concordance(reverse = TRUE), and the 3-year Brier score uses
# Kaplan-Meier censoring weights with the day-minus-one rule and a 0.01 floor
# (score_one in nested_benchmark.R). Repeat scores are averaged with equal weight.

# Arrays of predictions, one entry per repeat. Rows follow the patient order of
# the cohort so every arm shares the same rows.
r3_arrays <- function(patients, predictions, arms, repeats, folds) {
  n <- nrow(patients)
  stopifnot(all(c("patient_index", "arm", "repeat_id", "lp", "risk3") %in% names(predictions)))
  lapply(setNames(repeats, repeats), function(r) {
    lp <- risk <- matrix(NA_real_, n, length(arms), dimnames = list(NULL, arms))
    for (a in arms) {
      x <- predictions[predictions$arm == a & predictions$repeat_id == r, ]
      if (nrow(x) != n || anyDuplicated(x$patient_index) || !setequal(x$patient_index, seq_len(n))) {
        stop("Arm ", a, " does not hold every patient exactly once in repeat ", r, ".")
      }
      lp[x$patient_index, a] <- x$lp
      risk[x$patient_index, a] <- x$risk3
    }
    if (anyNA(lp) || anyNA(risk)) stop("Missing predictions in repeat ", r)
    fold <- folds$fold[folds$repeat_id == r][order(folds$patient_index[folds$repeat_id == r])]
    list(time = patients$os_time, event = patients$os_event, lp = lp, risk = risk, fold = fold)
  })
}

# Stored benchmark predictions, renamed so arms cannot collide with the baselines.
r3_stored_arms <- function(benchmark) {
  p <- benchmark$predictions
  ids <- benchmark$patients$patient_barcode
  data.frame(patient_index = match(p$patient_barcode, ids), arm = paste0("stored_", p$strategy),
             repeat_id = p$repeat_id, fold = p$fold, lp = p$lp, risk3 = p$risk3,
             stringsAsFactors = FALSE)
}

# Same arithmetic as score_one, with the censoring weights shared across arms.
r3_censor_weights <- function(time, event, horizon) {
  cens <- survival::survfit(survival::Surv(time, 1L - event) ~ 1)
  censor_surv <- function(t) {
    i <- findInterval(t, cens$time)
    ifelse(i == 0L, 1, cens$surv[pmax(i, 1L)])
  }
  target <- as.numeric(time <= horizon & event == 1L)
  weight <- ifelse(target == 1, 1 / pmax(censor_surv(pmax(time - 1, 0)), 0.01),
                   ifelse(time > horizon, 1 / pmax(censor_surv(horizon), 0.01), 0))
  list(target = target, weight = weight)
}

r3_score_arrays <- function(time, event, lp, risk, horizon) {
  w <- r3_censor_weights(time, event, horizon)
  outcome <- survival::Surv(time, event)
  c_index <- vapply(seq_len(ncol(lp)), function(j) {
    unname(survival::concordance(outcome ~ lp[, j], reverse = TRUE)$concordance)
  }, numeric(1))
  brier <- vapply(seq_len(ncol(risk)), function(j) mean(w$weight * (w$target - risk[, j])^2), numeric(1))
  cbind(c = c_index, brier3 = brier)
}

# Reference scores through score_one itself, plus a check of the lean scorer.
r3_repeat_metrics <- function(arrays, horizon) {
  out <- do.call(rbind, lapply(names(arrays), function(r) {
    a <- arrays[[r]]
    reference <- t(vapply(seq_len(ncol(a$lp)), function(j) {
      s <- score_one(a$time, a$event, a$lp[, j], a$risk[, j], horizon)
      c(c = s$c, brier3 = s$brier3, calibration_slope = s$calibration_slope)
    }, numeric(3)))
    # Sensitivity: concordance inside each test fold, averaged over folds. It does not
    # depend on the per-fold constant that the pooled linear predictor carries.
    within <- vapply(seq_len(ncol(a$lp)), function(j) {
      mean(vapply(sort(unique(a$fold)), function(f) {
        k <- a$fold == f
        unname(survival::concordance(survival::Surv(a$time[k], a$event[k]) ~ a$lp[k, j], reverse = TRUE)$concordance)
      }, numeric(1)))
    }, numeric(1))
    lean <- r3_score_arrays(a$time, a$event, a$lp, a$risk, horizon)
    if (max(abs(reference[, c("c", "brier3")] - lean)) > 1e-12) stop("The lean scorer differs from score_one.")
    data.frame(repeat_id = as.integer(r), arm = colnames(a$lp), reference, c_within_fold = within,
               row.names = NULL,
               stringsAsFactors = FALSE)
  }))
  out
}

r3_bootstrap_weights <- function(patients, spec, seed_base) {
  ids <- patients$patient_barcode
  n <- length(ids)
  with_random_seed(seed_base + spec$bootstrap_seed_offset, {
    vapply(seq_len(spec$bootstrap_draws), function(d) {
      tabulate(match(sample(ids, n, replace = TRUE), ids), n)
    }, integer(n))
  })
}

# Per-draw, per-arm mean over repeats of C and Brier on the resampled patients.
r3_bootstrap_scores <- function(arrays, weights, draws, horizon) {
  arms <- colnames(arrays[[1]]$lp)
  result <- array(NA_real_, c(length(draws), length(arms), 2L),
                  dimnames = list(NULL, arms, c("c", "brier3")))
  for (i in seq_along(draws)) {
    w <- weights[, draws[i]]
    idx <- rep(seq_along(w), w)
    total <- matrix(0, length(arms), 2L)
    for (a in arrays) {
      total <- total + r3_score_arrays(a$time[idx], a$event[idx], a$lp[idx, , drop = FALSE],
                                       a$risk[idx, , drop = FALSE], horizon)
    }
    result[i, , ] <- total / length(arrays)
  }
  result
}

r3_bootstrap <- function(arrays, weights, horizon, workers = 1L) {
  draws <- seq_len(ncol(weights))
  serial <- function() r3_bootstrap_scores(arrays, weights, draws, horizon)
  if (workers <= 1L) return(serial())
  chunks <- split(draws, rep(seq_len(workers * 4L), length.out = length(draws)))
  parallel_run <- function() {
    cluster <- parallel::makeCluster(workers)
    on.exit(parallel::stopCluster(cluster), add = TRUE)
    parallel::clusterExport(cluster, c("arrays", "weights", "horizon"), envir = parent.env(environment()))
    parallel::clusterEvalQ(cluster, {
      source("analysis/functions/r3_baselines_eval.R")
      NULL
    })
    pieces <- parallel::parLapply(cluster, chunks, function(d) r3_bootstrap_scores(arrays, weights, d, horizon))
    result <- array(NA_real_, c(length(draws), dim(pieces[[1]])[2:3]),
                    dimnames = c(list(NULL), dimnames(pieces[[1]])[2:3]))
    for (k in seq_along(chunks)) result[chunks[[k]], , ] <- pieces[[k]]
    result
  }
  # The multiplicities are fixed in advance, so a rerun gives the same numbers. A
  # worker killed by an environmental fault (see R2_REFIT.md) is retried, then the
  # whole bootstrap is run serially.
  for (attempt in 1:2) {
    result <- tryCatch(parallel_run(), error = function(e) e)
    if (!inherits(result, "error")) return(result)
    message("Bootstrap workers failed (attempt ", attempt, "): ", conditionMessage(result))
  }
  serial()
}

r3_pairs <- function(models) {
  stored <- paste0("stored_", c("clinical", "hydra", "ridge_eligible", "de_only", "survival_only",
                                "matched_control"))
  layer1 <- expand.grid(reference = models$model_id, comparator = stored, stringsAsFactors = FALSE)
  layer1$comparison <- "stored_benchmark_arm_minus_baseline"
  layer2 <- data.frame(reference = paste0("ref_", models$model_id),
                       comparator = paste0("expr_", models$model_id),
                       comparison = "expression_increment_matched_covariates", stringsAsFactors = FALSE)
  rbind(layer1[c("comparison", "comparator", "reference")], layer2[c("comparison", "comparator", "reference")])
}

r3_paired_table <- function(repeat_metrics, boot, pairs, spec) {
  mean_by_arm <- function(metric) tapply(repeat_metrics[[metric]], repeat_metrics$arm, mean)
  mean_c <- mean_by_arm("c")
  mean_b <- mean_by_arm("brier3")
  mean_w <- mean_by_arm("c_within_fold")
  q <- function(x) stats::quantile(x, spec$ci, names = FALSE, type = 7)
  do.call(rbind, lapply(seq_len(nrow(pairs)), function(i) {
    a <- pairs$comparator[i]
    b <- pairs$reference[i]
    rep_c <- repeat_metrics$c[repeat_metrics$arm == a][order(repeat_metrics$repeat_id[repeat_metrics$arm == a])] -
      repeat_metrics$c[repeat_metrics$arm == b][order(repeat_metrics$repeat_id[repeat_metrics$arm == b])]
    dc <- boot[, a, "c"] - boot[, b, "c"]
    db <- boot[, a, "brier3"] - boot[, b, "brier3"]
    data.frame(
      comparison = pairs$comparison[i], comparator = a, reference = b,
      reference_c = unname(mean_c[b]), comparator_c = unname(mean_c[a]),
      delta_c = unname(mean_c[a] - mean_c[b]), delta_c_ci_low = q(dc)[1], delta_c_ci_high = q(dc)[2],
      repeats_delta_c_above_zero = sum(rep_c > 0), repeats = length(rep_c),
      delta_c_within_fold_sensitivity = unname(mean_w[a] - mean_w[b]),
      reference_brier3 = unname(mean_b[b]), comparator_brier3 = unname(mean_b[a]),
      delta_brier3 = unname(mean_b[a] - mean_b[b]),
      delta_brier3_ci_low = q(db)[1], delta_brier3_ci_high = q(db)[2],
      bootstrap_draws = length(dc), stringsAsFactors = FALSE)
  }))
}

r3_arm_table <- function(repeat_metrics, boot, arm_labels, spec) {
  q <- function(x) stats::quantile(x, spec$ci, names = FALSE, type = 7)
  arms <- colnames(boot)
  do.call(rbind, lapply(arms, function(a) {
    x <- repeat_metrics[repeat_metrics$arm == a, ]
    data.frame(arm = a, label = arm_labels[[a]], repeats = nrow(x),
               mean_c = mean(x$c), c_ci_low = q(boot[, a, "c"])[1], c_ci_high = q(boot[, a, "c"])[2],
               mean_brier3 = mean(x$brier3), brier3_ci_low = q(boot[, a, "brier3"])[1],
               brier3_ci_high = q(boot[, a, "brier3"])[2],
               mean_calibration_slope = mean(x$calibration_slope),
               mean_c_within_fold = mean(x$c_within_fold), stringsAsFactors = FALSE)
  }))
}
