# Round 4 WP3: scoring, paired bootstrap and cumulative incidence. Kept apart from
# core.R so that a change here does not invalidate fitted fold checkpoints.
# Needs core.R, nested_benchmark.R, r3_baselines_eval.R and survival.

# ---- scoring -----------------------------------------------------------------

# Harrell concordance credit (i fails before j) and comparability, matching
# survival::concordance(reverse = TRUE) for integer-day times.
r4_pair_matrices <- function(time, event, lp) {
  earlier <- outer(time, time, "<") | (outer(time, time, "==") & outer(event == 1, event == 0, "&"))
  comparable <- earlier & event == 1
  credit <- comparable * (outer(lp, lp, ">") + 0.5 * outer(lp, lp, "=="))
  list(credit = credit, comparable = comparable * 1)
}

# `weights` is patients x draws. Returns C per draw.
r4_weighted_c <- function(time, event, lp, weights) {
  m <- r4_pair_matrices(time, event, lp)
  colSums(weights * (m$credit %*% weights)) / colSums(weights * (m$comparable %*% weights))
}

r4_concordance <- function(time, event, lp) {
  unname(survival::concordance(survival::Surv(time, event) ~ lp, reverse = TRUE)$concordance)
}

r4_bootstrap_weights <- function(n, draws, seed) {
  with_random_seed(seed, vapply(seq_len(draws), function(d) {
    tabulate(sample.int(n, n, replace = TRUE), n)
  }, numeric(n)))
}

# `lp`, `risk3`: patients x repeats matrices of out-of-fold predictions for one
# arm; `fold`: patients x repeats. All arms of a comparison share time, event
# and weights, so differences are paired.
r4_score_arm <- function(time, event, lp, risk3, fold, weights, horizon, survival_scores) {
  repeats <- ncol(lp)
  per_repeat <- data.frame(repeat_id = seq_len(repeats), c = NA_real_, c_within_fold = NA_real_,
                           brier3 = NA_real_, calibration_slope = NA_real_)
  boot_c <- numeric(ncol(weights))
  boot_b <- if (survival_scores) numeric(ncol(weights)) else rep(NA_real_, ncol(weights))
  if (survival_scores) {
    censor <- lapply(seq_len(ncol(weights)), function(d) {
      index <- rep.int(seq_along(time), weights[, d])
      c(list(index = index), r3_censor_weights(time[index], event[index], horizon))
    })
  }
  for (r in seq_len(repeats)) {
    per_repeat$c[r] <- r4_concordance(time, event, lp[, r])
    per_repeat$c_within_fold[r] <- mean(vapply(sort(unique(fold[, r])), function(f) {
      k <- fold[, r] == f
      r4_concordance(time[k], event[k], lp[k, r])
    }, numeric(1)))
    boot_c <- boot_c + r4_weighted_c(time, event, lp[, r], weights) / repeats
    if (survival_scores) {
      score <- score_one(time, event, lp[, r], risk3[, r], horizon)
      per_repeat$brier3[r] <- score$brier3
      per_repeat$calibration_slope[r] <- score$calibration_slope
      boot_b <- boot_b + vapply(censor, function(w) {
        mean(w$weight * (w$target - risk3[w$index, r])^2)
      }, numeric(1)) / repeats
    } else {
      per_repeat$calibration_slope[r] <- unname(stats::coef(
        survival::coxph(survival::Surv(time, event) ~ lp[, r]))[1])
    }
  }
  list(per_repeat = per_repeat, boot_c = boot_c, boot_brier = boot_b)
}

r4_quantiles <- function(x, probs) {
  if (all(is.na(x))) return(c(NA_real_, NA_real_))
  stats::quantile(x, probs, names = FALSE, type = 7)
}

r4_paired_row <- function(a, b, spec) {
  dc <- a$boot_c - b$boot_c
  db <- a$boot_brier - b$boot_brier
  qc <- r4_quantiles(dc, spec$ci)
  qb <- r4_quantiles(db, spec$ci)
  d <- a$per_repeat$c - b$per_repeat$c
  data.frame(
    reference_c = mean(b$per_repeat$c), comparator_c = mean(a$per_repeat$c),
    delta_c = mean(d), delta_c_ci_low = qc[1], delta_c_ci_high = qc[2],
    repeats_delta_c_above_zero = sum(d > 0), repeats = length(d),
    delta_c_within_fold = mean(a$per_repeat$c_within_fold - b$per_repeat$c_within_fold),
    delta_brier3 = mean(a$per_repeat$brier3 - b$per_repeat$brier3),
    delta_brier3_ci_low = qb[1], delta_brier3_ci_high = qb[2],
    bootstrap_draws = length(dc), stringsAsFactors = FALSE)
}

# ---- cumulative incidence ----------------------------------------------------

# Aalen-Johansen. state: 0 censored, 1 event of interest, 2 competing death.
r4_cumulative_incidence <- function(time, state, horizons, min_at_risk) {
  outcome <- factor(state, levels = 0:2, labels = c("censor", "event", "competing"))
  fit <- survival::survfit(survival::Surv(time, outcome) ~ 1)
  column <- function(name) match(name, fit$states)
  out <- do.call(rbind, lapply(horizons, function(h) {
    at_risk <- sum(time >= h)
    i <- findInterval(h, fit$time)
    do.call(rbind, lapply(c("event", "competing"), function(name) {
      j <- column(name)
      supported <- at_risk >= min_at_risk && !is.na(j)
      value <- function(m) if (!supported) NA_real_ else if (i == 0L) 0 else unname(m[i, j])
      data.frame(cause = name, horizon_days = h, n = length(time), events_of_cause = sum(state == match(name, c("event", "competing"))),
                 at_risk = at_risk, cumulative_incidence = value(fit$pstate),
                 ci_low = value(fit$lower), ci_high = value(fit$upper),
                 status = if (supported) "ok" else sprintf("suppressed: fewer than %d at risk", min_at_risk),
                 stringsAsFactors = FALSE)
    }))
  }))
  out
}

r4_cif_curve <- function(time, state) {
  outcome <- factor(state, levels = 0:2, labels = c("censor", "event", "competing"))
  fit <- survival::survfit(survival::Surv(time, outcome) ~ 1)
  j <- match(c("event", "competing"), fit$states)
  data.frame(time = c(0, fit$time, 0, fit$time),
             cumulative_incidence = c(0, fit$pstate[, j[1]], 0, fit$pstate[, j[2]]),
             cause = rep(c("event", "competing"), each = length(fit$time) + 1L),
             at_risk = rep(c(length(time), vapply(fit$time, function(t) sum(time >= t), numeric(1))), 2))
}

r4_round <- function(data) {
  numeric <- vapply(data, is.double, logical(1))
  data[numeric] <- lapply(data[numeric], signif, digits = 10)
  data
}
