# Round 4 WP6 pure functions (no file or network access). Covered by analysis/tests/r4_external.R.
# Uses r2_transfer.R (transfer_concordance) only in tests; survival is called by namespace.

r4x_seed <- 2026122306L          # package seed; sub-streams are offsets from it
r4x_boot_draws <- 10000L         # CPTAC-3 precision and RECA-EU
r4x_sim_draws <- 1000L           # bootstrap draws inside one simulated cohort, as in Round 3
r4x_sim_cohorts <- 2000L
r4x_sim_deltas <- c(0, 0.01, 0.025, 0.05)
r4x_sim_sizes <- c(171L, 342L, 684L, 1368L)
r4x_kernel <- 0.1                # smoothing of the observed score pairs
r4x_population_size <- 1e6

# ---- weighted Harrell concordance -----------------------------------------------------------------
# A pair (i, j) is comparable when i has an event and j is followed longer, or is censored at the same
# time. Only event rows are stored. A bootstrap resample is a vector of multiplicities w, so that
# concordance = w' K w / w' M w with the ties and pair rules of survival::concordance.
r4x_pairs <- function(time, event, scores) {
  stopifnot(length(time) == length(event), all(event %in% 0:1), is.list(scores), !is.null(names(scores)))
  ev <- which(event == 1)
  comparable <- outer(time[ev], time, "<") | (outer(time[ev], time, "==") & rep(event == 0, each = length(ev)))
  storage.mode(comparable) <- "double"
  credit <- lapply(scores, function(s) {
    stopifnot(length(s) == length(time), all(is.finite(s)))
    comparable * (outer(s[ev], s, ">") + 0.5 * outer(s[ev], s, "=="))
  })
  list(events = ev, comparable = comparable, credit = credit)
}

r4x_weighted_c <- function(pm, w) {
  we <- w[pm$events, , drop = FALSE]
  pairs <- colSums(we * (pm$comparable %*% w))
  c <- vapply(pm$credit, function(k) colSums(we * (k %*% w)) / pairs, numeric(ncol(w)))
  list(pairs = pairs, c = matrix(c, ncol(w), length(pm$credit), dimnames = list(NULL, names(pm$credit))))
}

# Multiplicities of `draws` resamples. The random stream equals `draws` calls of
# sample.int(n, replace = TRUE), which is what transfer_metrics() does.
r4x_weights <- function(n, draws) {
  index <- sample.int(n, n * draws, replace = TRUE)
  matrix(as.numeric(tabulate(index + rep((seq_len(draws) - 1L) * n, each = n), n * draws)), n, draws)
}

r4x_paired_bootstrap <- function(data, draws, seed, batch = 1000L) {
  pm <- r4x_pairs(data$os_time, data$os_event,
                  list(clinical = data$clinical_lp, augmented = data$augmented_lp))
  n <- nrow(data)
  stats <- function(w) {
    x <- r4x_weighted_c(pm, w)
    list(pairs = x$pairs, m = cbind(clinical_c = x$c[, "clinical"], augmented_c = x$c[, "augmented"],
                                    delta_c = x$c[, "augmented"] - x$c[, "clinical"]))
  }
  point <- stats(matrix(1, n, 1L))
  set.seed(seed)
  sizes <- diff(unique(c(seq(0L, draws, by = batch), draws)))
  boot <- do.call(rbind, lapply(sizes, function(b) stats(r4x_weights(n, b))$m))
  stopifnot(nrow(boot) == draws, all(is.finite(boot)))
  list(point = point$m[1L, ], pairs = point$pairs, draws = boot, pm = pm)
}

r4x_null_p <- function(estimate, draws) (1 + sum(abs(draws - estimate) >= abs(estimate))) / (length(draws) + 1)

# Four 95% intervals for the paired difference. BCa uses a delete-one jackknife.
r4x_intervals <- function(data, boot, level = 0.95) {
  est <- unname(boot$point["delta_c"])
  d <- boot$draws[, "delta_c"]
  a <- (1 - level) / 2
  q <- unname(stats::quantile(d, c(a, 1 - a)))
  n <- nrow(data)
  jack <- r4x_weighted_c(boot$pm, matrix(1, n, n) - diag(n))
  jd <- jack$c[, "augmented"] - jack$c[, "clinical"]
  u <- mean(jd) - jd
  accel <- sum(u^3) / (6 * sum(u^2)^1.5)
  z0 <- stats::qnorm(mean(d < est) + 0.5 * mean(d == est))
  z <- stats::qnorm(c(a, 1 - a))
  bca <- unname(stats::quantile(d, stats::pnorm(z0 + (z0 + z) / (1 - accel * (z0 + z)))))
  lower <- c(q[1L], 2 * est - q[2L], est + z[1L] * stats::sd(d), bca[1L])
  upper <- c(q[2L], 2 * est - q[1L], est + z[2L] * stats::sd(d), bca[2L])
  data.frame(method = c("percentile", "basic", "normal", "bca"), lower = lower, upper = upper,
             width = upper - lower)
}

# ---- simulation model -------------------------------------------------------------------------------
# Scores: smoothed bootstrap of the observed (clinical, augmented) pairs, preserving mean and
# covariance. u is the part of the augmented score uncorrelated with the clinical score.
r4x_score_model <- function(clinical, augmented, kernel = r4x_kernel) {
  x <- cbind(clinical, augmented)
  stopifnot(all(is.finite(x)))
  mu <- colMeans(x)
  sigma <- stats::cov(x) * (nrow(x) - 1) / nrow(x)
  sd <- sqrt(diag(sigma))
  list(x = unname(x), mu = unname(mu), sd = unname(sd), rho = sigma[1L, 2L] / prod(sd),
       root = t(chol(sigma)), kernel = kernel)
}

r4x_draw_scores <- function(model, n) {
  i <- sample.int(nrow(model$x), n, replace = TRUE)
  noise <- model$kernel * (model$root %*% matrix(stats::rnorm(2 * n), 2L))
  shrink <- sqrt(1 + model$kernel^2)
  clinical <- model$mu[1L] + (model$x[i, 1L] - model$mu[1L] + noise[1L, ]) / shrink
  augmented <- model$mu[2L] + (model$x[i, 2L] - model$mu[2L] + noise[2L, ]) / shrink
  z <- (clinical - model$mu[1L]) / model$sd[1L]
  za <- (augmented - model$mu[2L]) / model$sd[2L]
  list(clinical = clinical, augmented = augmented, z_clinical = z,
       u = (za - model$rho * z) / sqrt(1 - model$rho^2))
}

# Censoring distribution by reverse Kaplan-Meier; mass left beyond the last censoring time is placed
# at the longest observed time.
r4x_censor_dist <- function(time, event) {
  fit <- survival::survfit(survival::Surv(time, 1 - event) ~ 1)
  jump <- -diff(c(1, fit$surv))
  t <- fit$time[jump > 0]
  p <- jump[jump > 0]
  left <- 1 - sum(p)
  if (left > 1e-12) {
    last <- max(time)
    if (last %in% t) p[t == last] <- p[t == last] + left else {
      t <- c(t, last)
      p <- c(p, left)
    }
  }
  list(time = as.numeric(t), prob = as.numeric(p / sum(p)))
}

r4x_draw_censoring <- function(cens, n) cens$time[sample.int(length(cens$time), n, replace = TRUE, prob = cens$prob)]

# Common random numbers for calibration: scores, unit exponential event variates, censoring times.
r4x_population <- function(model, cens, size, seed) {
  set.seed(seed)
  s <- r4x_draw_scores(model, size)
  c(s, list(exp1 = stats::rexp(size), censor = r4x_draw_censoring(cens, size)))
}

# Proportional hazards, Weibull baseline: eta = beta1 z_clinical + beta2 u,
# T = scale * (E exp(-eta))^(1/shape).
r4x_outcome <- function(s, exp1, censor, beta1, beta2, scale, shape) {
  t <- scale * (exp1 * exp(-(beta1 * s$z_clinical + beta2 * s$u)))^(1 / shape)
  list(time = ceiling(pmin(t, censor)), event = as.integer(t <= censor))
}

r4x_c <- function(time, event, score) {
  unname(survival::concordance(survival::Surv(time, event) ~ score, reverse = TRUE)$concordance)
}

r4x_evaluate <- function(pop, beta1, beta2, scale, shape) {
  y <- r4x_outcome(pop, pop$exp1, pop$censor, beta1, beta2, scale, shape)
  a <- r4x_c(y$time, y$event, pop$clinical)
  b <- r4x_c(y$time, y$event, pop$augmented)
  list(clinical_c = a, augmented_c = b, delta_c = b - a, event_fraction = mean(y$event))
}

# Solve beta1 and beta2 by Newton iteration for the target population clinical C and delta C. For any
# betas, the scale giving the target event fraction has a closed form: an event occurs when
# scale <= censor / (E exp(-eta))^(1/shape).
r4x_calibrate <- function(pop, clinical_c, delta, event_fraction, shape, tolerance = 5e-5,
                          max_iterations = 30L) {
  at <- function(beta) {
    eta <- beta[1L] * pop$z_clinical + beta[2L] * pop$u
    ratio <- pop$censor / (pop$exp1 * exp(-eta))^(1 / shape)
    scale <- unname(stats::quantile(ratio, 1 - event_fraction, type = 1))
    v <- r4x_evaluate(pop, beta[1L], beta[2L], scale, shape)
    c(v, list(scale = scale, error = c(v$clinical_c - clinical_c, v$delta_c - delta)))
  }
  beta <- c(0.8, 0.3)
  now <- at(beta)
  h <- 0.02
  for (iteration in seq_len(max_iterations)) {
    if (max(abs(now$error)) < tolerance) break
    jacobian <- cbind((at(beta + c(h, 0))$error - now$error) / h, (at(beta + c(0, h))$error - now$error) / h)
    step <- solve(jacobian, -now$error)
    step <- step * min(1, 0.6 / max(abs(step)))
    beta <- beta + step
    now <- at(beta)
  }
  if (max(abs(now$error)) >= 4 * tolerance) stop("Calibration did not converge for delta ", delta)
  list(beta1 = beta[1L], beta2 = beta[2L], scale = now$scale, clinical_c = now$clinical_c,
       augmented_c = now$augmented_c, delta_c = now$delta_c, event_fraction = now$event_fraction,
       iterations = iteration)
}

# Seeds are unique per (scenario, size, cohort) and do not depend on the worker layout.
r4x_cohort_seed <- function(scenario, size, cohort) {
  as.integer(r4x_seed + 1000L + ((scenario - 1L) * 10L + (size - 1L)) * 10000L + cohort)
}

# One simulated cohort: paired difference and its percentile bootstrap interval, as in Round 3.
r4x_one_cohort <- function(model, cens, cal, shape, n, draws, seed) {
  set.seed(seed)
  s <- r4x_draw_scores(model, n)
  y <- r4x_outcome(s, stats::rexp(n), r4x_draw_censoring(cens, n), cal$beta1, cal$beta2, cal$scale, shape)
  pm <- r4x_pairs(y$time, y$event, list(clinical = s$clinical, augmented = s$augmented))
  diff_k <- pm$credit$augmented - pm$credit$clinical
  w <- cbind(1, r4x_weights(n, draws))
  we <- w[pm$events, , drop = FALSE]
  d <- colSums(we * (diff_k %*% w)) / colSums(we * (pm$comparable %*% w))
  q <- stats::quantile(d[-1L], c(0.025, 0.975), names = FALSE)
  c(estimate = d[1L], lower = q[1L], upper = q[2L], events = sum(y$event))
}

r4x_summarise <- function(x, truth) {
  m <- nrow(x)
  p <- function(ind) c(mean(ind), sqrt(mean(ind) * (1 - mean(ind)) / m))
  cover <- p(x[, "lower"] <= truth & truth <= x[, "upper"])
  zero <- p(x[, "lower"] > 0 | x[, "upper"] < 0)
  positive <- p(x[, "lower"] > 0)
  data.frame(cohorts = m, mean_events = mean(x[, "events"]), mean_estimate = mean(x[, "estimate"]),
             bias = mean(x[, "estimate"]) - truth, sd_estimate = stats::sd(x[, "estimate"]),
             mean_width = mean(x[, "upper"] - x[, "lower"]),
             coverage = cover[1L], coverage_mc_se = cover[2L],
             prob_excludes_zero = zero[1L], prob_excludes_zero_mc_se = zero[2L],
             prob_excludes_zero_positive = positive[1L], prob_excludes_zero_positive_mc_se = positive[2L])
}

# ---- GSE29609 orientation ---------------------------------------------------------------------------
# Cox models of each gene (standardized within the cohort) in both orientations. Nothing here chooses
# an orientation.
r4x_gene_models <- function(expr, clinical, symbols) {
  formulas <- list(unadjusted = survival::Surv(os_time, os_event) ~ x,
                   age_grade = survival::Surv(os_time, os_event) ~ x + age + grade_high,
                   age_grade_t = survival::Surv(os_time, os_event) ~ x + age + grade_high + t_high)
  orientations <- c(as_deposited = 1, sign_reversed = -1)
  rows <- list()
  for (o in names(orientations)) for (model in names(formulas)) for (symbol in symbols) {
    present <- symbol %in% rownames(expr)
    beta <- se <- p <- NA_real_
    n <- events <- NA_integer_
    if (present) {
      dat <- clinical
      dat$x <- as.numeric(scale(orientations[[o]] * expr[symbol, dat$sample]))
      fit <- survival::coxph(formulas[[model]], data = dat)
      beta <- unname(stats::coef(fit)["x"])
      se <- sqrt(stats::vcov(fit)["x", "x"])
      p <- 2 * stats::pnorm(-abs(beta / se))
      n <- fit$n
      events <- fit$nevent
    }
    rows[[length(rows) + 1L]] <- data.frame(orientation = o, model = model, symbol = symbol, present = present,
                                            n = n, events = events, log_hr = beta, se = se, p_value = p)
  }
  do.call(rbind, rows)
}

# Direction counts of one gene list against its reference (TCGA) signs.
r4x_direction_counts <- function(x) {
  ok <- x$present & is.finite(x$log_hr)
  fdr <- rep(NA_real_, nrow(x))
  fdr[ok] <- stats::p.adjust(x$p_value[ok], "BH")
  same <- ok & sign(x$log_hr) == sign(x$reference)
  opposite <- ok & sign(x$log_hr) != sign(x$reference)
  data.frame(tested = nrow(x), present = sum(ok), same_direction = sum(same), opposite_direction = sum(opposite),
             same_nominal = sum(same & x$p_value < 0.05, na.rm = TRUE),
             opposite_nominal = sum(opposite & x$p_value < 0.05, na.rm = TRUE),
             same_bh = sum(same & fdr < 0.05, na.rm = TRUE),
             opposite_bh = sum(opposite & fdr < 0.05, na.rm = TRUE),
             directional_rate = sum(same) / sum(ok))
}

# ---- RECA-EU mapping (analysis/r4/external/recaeu_contract.md) --------------------------------------
r4x_t_high <- function(stage) {
  digit <- ifelse(grepl("^T[1-4]", stage), substr(stage, 2L, 2L), NA_character_)
  as.numeric(as.integer(digit) >= 3L)
}

r4x_recaeu_covariates <- function(covariates, specimen, samples) {
  stopifnot(!anyDuplicated(samples$donor), !anyDuplicated(specimen$icgc_specimen_id),
            setequal(samples$donor, covariates$icgc_donor_id))
  i <- match(covariates$icgc_donor_id, samples$donor)
  s <- specimen[match(samples$specimen[i], specimen$icgc_specimen_id), ]
  stopifnot(!anyNA(s$icgc_specimen_id), all(grepl("^Primary tumour", s$specimen_type)))
  grade <- s$tumour_grade
  pathologic <- r4x_t_high(s$tumour_stage)
  donor <- r4x_t_high(covariates$donor_tumour_stage_at_diagnosis)
  data.frame(sample = covariates$icgc_donor_id, age = suppressWarnings(as.numeric(covariates$donor_age_at_diagnosis)),
             grade_high = ifelse(grade %in% c("1", "2"), 0, ifelse(grade %in% c("3", "4"), 1, NA)),
             t_high = ifelse(is.na(pathologic), donor, pathologic), t_high_donor = donor,
             t_source = ifelse(is.na(pathologic), "donor_stage", "specimen_stage"), stringsAsFactors = FALSE)
}

r4x_recaeu_labels <- function(outcomes) {
  status <- tolower(outcomes$donor_vital_status)
  event <- ifelse(status %in% c("deceased", "2"), 1L, ifelse(status %in% c("alive", "1"), 0L, NA_integer_))
  survival <- suppressWarnings(as.numeric(outcomes$donor_survival_time))
  last <- suppressWarnings(as.numeric(outcomes$donor_interval_of_last_followup))
  time <- ifelse(event == 1L, ifelse(is.na(survival), last, survival), ifelse(is.na(last), survival, last))
  data.frame(sample = outcomes$icgc_donor_id, os_time = as.numeric(time), os_event = event,
             stringsAsFactors = FALSE)
}
