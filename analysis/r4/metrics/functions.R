# Round 4 WP2: censoring-aware discrimination and calibration. Pure functions, no file access.
# Rules are fixed in docs/R4_METRICS.md section 1. Requires survival and splines.

m_min_g <- 0.10
m_min_events <- 10L
m_min_controls <- 10L
m_horizon_names <- c("1y", "3y", "5y")

m_horizons <- function(unit) {
  values <- switch(unit, days = c(365, 1095, 1825), months = c(12, 36, 60),
                   unverified = rep(NA_real_, 3L), stop("Unknown time unit: ", unit))
  setNames(values, m_horizon_names)
}

# Patient draws with replacement. mult[i, b] counts patient i in draw b.
m_draws <- function(n, draws, seed) {
  set.seed(seed)
  index <- matrix(sample.int(n, n * draws, replace = TRUE), n, draws)
  mult <- matrix(as.numeric(apply(index, 2L, tabulate, nbins = n)), n, draws)
  list(index = index, mult = mult, seed = seed)
}

# Reverse Kaplan-Meier censoring survival under each column of multiplicities. Deaths precede
# censorings at tied times (the survival::concordance n/G2 convention).
# left[i, b] = G(T_i-); after[k, b] = G(u_k) for the k-th distinct time.
m_censor <- function(time, event, mult) {
  stopifnot(length(time) == nrow(mult), length(event) == length(time), all(event %in% 0:1))
  u <- sort(unique(time))
  k <- match(time, u)
  deaths <- matrix(0, length(u), ncol(mult))
  censored <- deaths
  d <- rowsum(mult * event, k, reorder = TRUE)
  c0 <- rowsum(mult * (1 - event), k, reorder = TRUE)
  deaths[] <- d
  censored[] <- c0
  total <- deaths + censored
  at_risk <- total
  if (length(u) > 1L) {
    for (j in (length(u) - 1L):1L) at_risk[j, ] <- at_risk[j, ] + at_risk[j + 1L, ]
  }
  denom <- at_risk - deaths
  factor <- 1 - ifelse(censored > 0, censored / denom, 0)
  after <- factor
  if (length(u) > 1L) {
    for (j in 2L:length(u)) after[j, ] <- after[j - 1L, ] * factor[j, ]
  }
  before <- rbind(1, after[-length(u), , drop = FALSE])
  list(times = u, after = after, left = before[k, , drop = FALSE])
}

# G(t), right-continuous (censorings at t included).
m_g_at <- function(censor, t) {
  j <- findInterval(t, censor$times)
  if (j == 0L) rep(1, ncol(censor$after)) else censor$after[j, ]
}

# Discrimination for several score columns on the same patients, one row per draw.
# Columns: harrell_c, uno_c_all, uno_c_<h>, auc_<h>, and within_* when fold is given.
# mult is n x B; a column of ones gives the point estimate.
m_evaluate <- function(time, event, scores, horizons, mult, fold = NULL) {
  stopifnot(is.matrix(scores), !is.null(colnames(scores)), nrow(scores) == length(time),
            all(is.finite(scores)), all(is.finite(time)), !is.null(names(horizons)))
  censor <- m_censor(time, event, mult)
  ev <- which(event == 1)
  left <- censor$left[ev, , drop = FALSE]
  counts <- mult[ev, , drop = FALSE]
  # A death with positive multiplicity always has G(T-) > 0; absent patients get weight 0.
  stopifnot(all(left[counts > 0] > 0))
  ipcw <- ifelse(counts > 0, counts / left, 0)
  uno <- ifelse(counts > 0, counts / left^2, 0)
  # comparable[i, j]: death i precedes patient j (a censoring tied with a death comes after it).
  comparable <- outer(time[ev], time, "<") | (outer(time[ev], time, "==") & rep(event == 0, each = length(ev)))
  storage.mode(comparable) <- "double"
  sets <- list(list(prefix = "", keep = comparable))
  if (!is.null(fold)) {
    stopifnot(length(fold) == length(time))
    sets[[2L]] <- list(prefix = "within_", keep = comparable * outer(fold[ev], fold, "=="))
  }
  taus <- c(all = Inf, horizons)
  event_time <- time[ev]
  for (s in seq_along(sets)) sets[[s]]$pairs <- sets[[s]]$keep %*% mult
  out <- list()
  for (name in colnames(scores)) {
    x <- scores[, name]
    credit <- outer(x[ev], x, ">") + 0.5 * outer(x[ev], x, "==")
    cols <- list()
    for (s in sets) {
      won <- (s$keep * credit) %*% mult
      cols[[paste0(s$prefix, "harrell_c")]] <- colSums(counts * won) / colSums(counts * s$pairs)
      for (h in names(taus)) {
        if (is.na(taus[[h]])) next
        w <- uno * (event_time <= taus[[h]])
        cols[[paste0(s$prefix, "uno_c_", h)]] <- colSums(w * won) / colSums(w * s$pairs)
      }
    }
    for (h in names(horizons)) {
      t <- horizons[[h]]
      if (is.na(t)) next
      control <- time > t
      cases <- ipcw * (event_time <= t)
      controls <- mult[control, , drop = FALSE]
      cols[[paste0("auc_", h)]] <- colSums(cases * (credit[, control, drop = FALSE] %*% controls)) /
        (colSums(cases) * colSums(controls))
    }
    out[[name]] <- do.call(cbind, cols)
  }
  out
}

# Risk set, effective weights and suppression decision for one horizon.
m_support <- function(time, event, t) {
  n <- length(time)
  blank <- data.frame(n = n, horizon_time = t, events = NA_integer_, censored_by_horizon = NA_integer_,
                      controls = NA_integer_, g_at_horizon = NA_real_, control_weight = NA_real_,
                      max_case_weight = NA_real_, sum_case_weight = NA_real_, case_weight_ess = NA_real_,
                      max_uno_weight = NA_real_, uno_weight_ess = NA_real_,
                      status = "unavailable", reason = "survival time unit unverified")
  if (is.na(t)) return(blank)
  censor <- m_censor(time, event, matrix(1, n, 1L))
  case <- event == 1 & time <= t
  w <- 1 / censor$left[case, 1L]
  g <- m_g_at(censor, t)[1L]
  ess <- function(v) if (length(v)) sum(v)^2 / sum(v^2) else 0
  reason <- c(if (g < m_min_g) "censoring survival below 0.10",
              if (sum(case) < m_min_events) "fewer than 10 events",
              if (sum(time > t) < m_min_controls) "fewer than 10 controls")
  data.frame(n = n, horizon_time = t, events = sum(case), censored_by_horizon = sum(event == 0 & time <= t),
             controls = sum(time > t), g_at_horizon = g, control_weight = if (g > 0) 1 / g else NA_real_,
             max_case_weight = if (length(w)) max(w) else NA_real_, sum_case_weight = sum(w),
             case_weight_ess = ess(w), max_uno_weight = if (length(w)) max(w^2) else NA_real_,
             uno_weight_ess = ess(w^2), status = if (length(reason)) "unavailable" else "available",
             reason = paste(reason, collapse = "; "))
}

# Binary status at t with IPCW weights (times the draw multiplicity). Censored before t: weight 0.
m_ipcw <- function(time, event, t, censor, mult) {
  status <- as.numeric(event == 1 & time <= t)
  g <- m_g_at(censor, t)
  weight <- matrix(0, length(time), ncol(mult))
  case <- which(status == 1)
  known <- which(time > t)
  left <- censor$left[case, , drop = FALSE]
  weight[case, ] <- ifelse(mult[case, , drop = FALSE] > 0, mult[case, , drop = FALSE] / left, 0)
  weight[known, ] <- sweep(mult[known, , drop = FALSE], 2L, ifelse(g > 0, g, 1), "/")
  list(status = status, weight = weight)
}

m_cloglog <- function(p) log(-log1p(-pmin(pmax(p, 1e-10), 1 - 1e-10)))

# Natural spline (3 df) of cloglog(predicted risk); knots come from the supplied predictions.
m_calibration_design <- function(risk, grid) {
  basis <- splines::ns(m_cloglog(risk), df = 3L)
  list(x = cbind(1, unclass(basis)), grid = cbind(1, unclass(stats::predict(basis, m_cloglog(grid)))))
}

m_calibration_fit <- function(design, status, weight, start = NULL) {
  use <- weight > 0
  fit <- suppressWarnings(stats::glm.fit(design$x[use, , drop = FALSE], status[use], weights = weight[use],
                                         family = stats::quasibinomial(link = "cloglog"), start = start,
                                         control = stats::glm.control(maxit = 100L)))
  ok <- isTRUE(fit$converged) && all(is.finite(fit$coefficients))
  observed <- if (ok) -expm1(-exp(drop(design$grid %*% fit$coefficients))) else rep(NA_real_, nrow(design$grid))
  list(observed = observed, coefficients = fit$coefficients, converged = ok)
}

m_calibration_curve <- function(risk, status, weight, grid) {
  fit <- m_calibration_fit(m_calibration_design(risk, grid), status, weight)
  data.frame(predicted = grid, observed = fit$observed, converged = fit$converged)
}

# Columns are repeats. Intersection of the 5th to 95th percentile ranges.
m_supported_range <- function(risk) {
  q <- apply(as.matrix(risk), 2L, stats::quantile, probs = c(0.05, 0.95))
  c(max(q[1L, ]), min(q[2L, ]))
}

# Efron Cox slope of one linear predictor; same fitter as coxph().
m_cox_slope <- function(time, event, lp) {
  fit <- survival::coxph.fit(matrix(lp, ncol = 1L), survival::Surv(time, event), strata = NULL,
                             offset = NULL, init = NULL, control = survival::coxph.control(),
                             weights = NULL, method = "efron", rownames = as.character(seq_along(lp)),
                             resid = FALSE, nocenter = c(-1, 0, 1))
  unname(fit$coefficients[1L])
}

m_interval <- function(values) {
  ok <- values[is.finite(values)]
  q <- if (length(ok)) unname(stats::quantile(ok, c(0.025, 0.975))) else c(NA_real_, NA_real_)
  data.frame(lower = q[1L], upper = q[2L], valid = length(ok))
}
