# Tests for Round 4 WP2 (censoring, discrimination, calibration).
#   Rscript analysis/tests/r4_metrics.R
# Synthetic checks run anywhere. The last section reads tracked aggregate tables and the stored
# benchmark predictions; set R4_SKIP_LOCAL=1 to skip it.
# timeROC and survAUC are not installed in the project library. The established implementation used
# as the reference here is the survival package; AUC is also checked against hand-computed values.
local_lib <- file.path("environment", "R-library")
if (dir.exists(local_lib)) .libPaths(c(normalizePath(local_lib, winslash = "/"), .libPaths()))
suppressPackageStartupMessages(library(survival))
source("analysis/r4/metrics/functions.R")

near <- function(a, b, tolerance = 1e-10) {
  a <- unname(as.numeric(a))
  b <- unname(as.numeric(b))
  length(a) == length(b) && all(is.finite(a), is.finite(b)) && max(abs(a - b)) < tolerance
}
passed <- function(name) message("ok: ", name)
one <- function(n) matrix(1, n, 1L)

# ---- hand-computed censoring and tie fixture ------------------------------------
# A death(2), B censored(3), C death(3), D censored(4), E death(5), F censored(6).
# Deaths precede censorings at t = 3, so G = 1 through t = 3, 3/4 after it, 1/2 after t = 4.
time <- c(2, 3, 3, 4, 5, 6)
event <- c(1, 0, 1, 0, 1, 0)
score <- c(6, 5, 3, 3, 1, 2)
cens <- m_censor(time, event, one(6))
stopifnot(near(cens$left[, 1], c(1, 1, 1, 0.75, 0.5, 0.5)),
          near(m_g_at(cens, 2), 1), near(m_g_at(cens, 3), 0.75), near(m_g_at(cens, 4), 0.5),
          near(m_g_at(cens, 5.5), 0.5), near(m_g_at(cens, 6), 0))
passed("reverse Kaplan-Meier with deaths before censorings")
res <- m_evaluate(time, event, cbind(s = score), horizons = c(a = 3, b = 4, c = 5), mult = one(6))$s
# Uno: weights 1, 1, 4; comparable pairs 5, 4, 1; concordant credit 5, 2.5, 0.
stopifnot(near(res[, "harrell_c"], 7.5 / 10), near(res[, "uno_c_all"], 7.5 / 13),
          near(res[, "uno_c_a"], 7.5 / 9), near(res[, "uno_c_b"], 7.5 / 9), near(res[, "uno_c_c"], 7.5 / 13),
          near(res[, "auc_a"], 5.5 / 6), near(res[, "auc_b"], 1), near(res[, "auc_c"], 2 / 4))
passed("hand-computed Uno C and cumulative/dynamic AUC with tied times and scores")

# ---- agreement with survival on tied, censored synthetic data -------------------
synthetic <- function(seed, n = 80L) {
  set.seed(seed)
  x <- round(rnorm(n), 1)
  t_event <- ceiling(rexp(n, exp(0.8 * x) / 20))
  t_cens <- ceiling(rexp(n, 1 / 30))
  data.frame(time = pmin(t_event, t_cens), event = as.integer(t_event <= t_cens), x = x,
             fold = sample(rep_len(1:5, n)))
}
sc <- function(d, weight = "n", ymax = NULL) {
  args <- list(Surv(time, event) ~ x, data = d, reverse = TRUE, timewt = weight)
  if (!is.null(ymax)) args$ymax <- ymax
  unname(do.call(concordance, args)$concordance)
}
# Events-first censoring survival by an independent route: push censorings just past tied deaths.
g_reference <- function(d) {
  fit <- survfit(Surv(d$time + 0.5 * (d$event == 0), 1 - d$event) ~ 1)
  step <- stepfun(fit$time, c(1, fit$surv), right = FALSE)
  list(left = stepfun(fit$time, c(1, fit$surv), right = TRUE)(d$time), step = step)
}
# AUC(t) is a case-weighted concordance with one death time (cases) and later censored controls.
auc_reference <- function(d, t) {
  g <- g_reference(d)
  case <- d$event == 1 & d$time <= t
  control <- d$time > t
  z <- data.frame(time = c(rep(1, sum(case)), rep(2, sum(control))),
                  event = c(rep(1, sum(case)), rep(0, sum(control))),
                  x = c(d$x[case], d$x[control]), w = c(1 / g$left[case], rep(1, sum(control))))
  unname(concordance(Surv(time, event) ~ x, data = z, weights = w, reverse = TRUE)$concordance)
}
horizons <- c(a = 5, b = 12, c = 25)
for (seed in 1:5) {
  d <- synthetic(seed)
  stopifnot(anyDuplicated(d$time[d$event == 1]) > 0L, anyDuplicated(d$x) > 0L,
            any(d$time[d$event == 0] %in% d$time[d$event == 1]))
  got <- m_evaluate(d$time, d$event, cbind(x = d$x), horizons = horizons, mult = one(nrow(d)))$x
  stopifnot(near(got[, "harrell_c"], sc(d)), near(got[, "uno_c_all"], sc(d, "n/G2")),
            near(m_censor(d$time, d$event, one(nrow(d)))$left[, 1], g_reference(d)$left))
  for (h in names(horizons)) {
    stopifnot(near(got[, paste0("uno_c_", h)], sc(d, "n/G2", horizons[[h]])),
              near(got[, paste0("auc_", h)], auc_reference(d, horizons[[h]])))
  }
}
passed("Harrell C, Uno C and AUC agree with survival")

# ---- bootstrap multiplicities equal explicit resampling -------------------------
d <- synthetic(11)
draws <- m_draws(nrow(d), 25L, seed = 7)
stopifnot(identical(draws, m_draws(nrow(d), 25L, seed = 7)), all(colSums(draws$mult) == nrow(d)),
          identical(tabulate(draws$index[, 3], nrow(d)), as.integer(draws$mult[, 3])))
got <- m_evaluate(d$time, d$event, cbind(x = d$x), horizons = horizons, mult = draws$mult)$x
for (b in c(1L, 9L, 25L)) {
  r <- d[draws$index[, b], ]
  stopifnot(near(got[b, "harrell_c"], sc(r)), near(got[b, "uno_c_all"], sc(r, "n/G2")))
  for (h in names(horizons)) {
    stopifnot(near(got[b, paste0("uno_c_", h)], sc(r, "n/G2", horizons[[h]])),
              near(got[b, paste0("auc_", h)], auc_reference(r, horizons[[h]])))
  }
}
passed("draw multiplicities reproduce explicit resamples, censoring re-estimated")

# ---- within-fold concordance ----------------------------------------------------
within_reference <- function(d, tau = Inf) {
  g <- g_reference(d)
  num <- den <- 0
  for (i in which(d$event == 1 & d$time <= tau)) {
    later <- d$fold == d$fold[i] & (d$time > d$time[i] | (d$time == d$time[i] & d$event == 0))
    w <- if (is.null(g)) 1 else 1 / g$left[i]^2
    num <- num + w * sum((d$x[i] > d$x[later]) + 0.5 * (d$x[i] == d$x[later]))
    den <- den + w * sum(later)
  }
  num / den
}
got <- m_evaluate(d$time, d$event, cbind(x = d$x), horizons = horizons, mult = one(nrow(d)), fold = d$fold)$x
stopifnot(near(got[, "within_uno_c_all"], within_reference(d)), near(got[, "within_uno_c_b"], within_reference(d, 12)),
          near(got[, "within_harrell_c"],
               { f <- concordance(Surv(time, event) ~ x + strata(fold), data = d, reverse = TRUE)
                 unname(f$concordance) }))
passed("within-fold concordance")

# ---- suppression rules and effective weights ------------------------------------
s <- m_support(time = c(rep(1:12, 1), rep(20, 12)), event = c(rep(1, 12), rep(0, 12)), t = 15)
stopifnot(s$status == "available", s$events == 12L, s$controls == 12L, near(s$g_at_horizon, 1),
          near(s$case_weight_ess, 12), near(s$max_case_weight, 1))
s <- m_support(time = c(1:9, rep(20, 15)), event = c(rep(1, 9), rep(0, 15)), t = 15)
stopifnot(s$status == "unavailable", grepl("fewer than 10 events", s$reason))
s <- m_support(time = c(1:12, rep(20, 9)), event = c(rep(1, 12), rep(0, 9)), t = 15)
stopifnot(s$status == "unavailable", grepl("fewer than 10 controls", s$reason))
# 100 censored before the horizon leaves G(t) below 0.10.
s <- m_support(time = c(1:12, rep(13, 200), rep(20, 11)), event = c(rep(1, 12), rep(0, 211)), t = 15)
stopifnot(s$status == "unavailable", grepl("censoring survival below 0.10", s$reason), s$g_at_horizon < 0.1)
s <- m_support(time = 1:40, event = rep(1, 40), t = NA_real_)
stopifnot(s$status == "unavailable", grepl("time unit unverified", s$reason), is.na(s$events))
passed("suppression reasons")

# ---- IPCW identity and calibration curve ----------------------------------------
d <- synthetic(3, 300L)
g <- m_censor(d$time, d$event, one(nrow(d)))
km <- survfit(Surv(time, event) ~ 1, data = d)
ip <- m_ipcw(d$time, d$event, 12, g, one(nrow(d)))
stopifnot(near(sum(ip$weight[, 1] * ip$status) / nrow(d), 1 - summary(km, times = 12)$surv))
passed("IPCW event fraction equals one minus Kaplan-Meier")

set.seed(99)
n <- 20000L
x <- rnorm(n)
rate <- exp(x - 1.2) / 3
t_event <- rexp(n, rate)
t_cens <- rexp(n, 1 / 6)
obs <- pmin(t_event, t_cens)
ev <- as.integer(t_event <= t_cens)
truth <- 1 - exp(-rate * 3)
grid <- seq(quantile(truth, 0.05), quantile(truth, 0.95), length.out = 101)
g <- m_censor(obs, ev, one(n))
ip <- m_ipcw(obs, ev, 3, g, one(n))
curve <- m_calibration_curve(truth, ip$status, ip$weight[, 1], grid)
stopifnot(all(curve$converged), max(abs(curve$observed - grid)) < 0.04)
half <- m_calibration_curve(truth / 2, ip$status, ip$weight[, 1], grid / 2)
stopifnot(mean(half$observed - grid / 2) > 0.05)
passed("calibration curve recovers the diagonal and detects under-prediction")
range <- m_supported_range(cbind(c(0, 0.1, 0.2, 0.9), c(0.05, 0.15, 0.3, 0.6)))
stopifnot(near(range[1], max(quantile(c(0, 0.1, 0.2, 0.9), 0.05), quantile(c(0.05, 0.15, 0.3, 0.6), 0.05))),
          near(range[2], min(quantile(c(0, 0.1, 0.2, 0.9), 0.95), quantile(c(0.05, 0.15, 0.3, 0.6), 0.95))))
passed("supported prediction range")

# ---- Cox slope ------------------------------------------------------------------
d <- synthetic(5)
stopifnot(near(m_cox_slope(d$time, d$event, d$x),
               coef(coxph(Surv(time, event) ~ x, data = d)), 1e-8))
r <- d[draws$index[, 2], ]
stopifnot(near(m_cox_slope(r$time, r$event, r$x), coef(coxph(Surv(time, event) ~ x, data = r)), 1e-8))
passed("Cox slope matches coxph, with resampled ties")

iv <- m_interval(c(1:100, NA, Inf))
stopifnot(iv$valid == 100L, near(iv$lower, quantile(1:100, 0.025)), near(iv$upper, quantile(1:100, 0.975)))
stopifnot(identical(unname(m_horizons("days")), c(365, 1095, 1825)),
          identical(unname(m_horizons("months")), c(12, 36, 60)), all(is.na(m_horizons("unverified"))))
passed("intervals and horizon units")

# ---- reproduction of stored results ---------------------------------------------
if (identical(Sys.getenv("R4_SKIP_LOCAL"), "1")) {
  message("skipped: stored-benchmark checks (R4_SKIP_LOCAL=1)")
} else {
  p <- read.csv("results/tables/nested_benchmark_predictions.csv")
  stored <- read.csv("results/tables/nested_benchmark_repeat_metrics.csv")
  for (i in seq_len(nrow(stored))) {
    q <- p[p$repeat_id == stored$repeat_id[i] & p$strategy == stored$strategy[i], ]
    got <- m_evaluate(q$os_time, q$os_event, cbind(lp = q$lp), horizons = c(a = 1095), mult = one(nrow(q)))$lp
    stopifnot(near(m_cox_slope(q$os_time, q$os_event, q$lp), stored$calibration_slope[i], 1e-8),
              near(got[, "harrell_c"], stored$c[i], 1e-10))
  }
  passed("all stored Cox slopes and Harrell C values reproduce")
}
message("R4 metrics tests passed")
