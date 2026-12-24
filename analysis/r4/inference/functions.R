# Round 4 WP7: pure functions (no file access). Covered by analysis/tests/r4_inference.R.
# Rules: analysis/r4/inference/amendment.md. Uses r4x_pairs/r4x_weighted_c from
# analysis/r4/external/functions.R for weighted concordance.

wp7_base_seed <- 2026122307L
wp7_seed_offset <- 7000000L
wp7_draws <- 10000L
wp7_streams <- c("GSE29609" = 1L, "E-MTAB-1980" = 2L, "CPTAC-3" = 3L, "Dartmouth|D1" = 4L,
                 "Dartmouth|D2" = 5L, "TCGA|full" = 8L, "TCGA|m0" = 9L, "TCGA|dss" = 10L, "TCGA|pfi" = 11L)

wp7_seed <- function(key) {
  stopifnot(length(key) == 1L, key %in% names(wp7_streams))
  wp7_base_seed + wp7_seed_offset + wp7_streams[[key]]
}

# Two-sided null-centred bootstrap p-value: the replicates are shifted to have their centre at the
# null by subtracting the point estimate, and compared with the observed distance from zero.
# `centre` is the value the replicates are centred on (the estimate unless stated).
wp7_null_p <- function(estimate, draws, centre = estimate, max_nonfinite = 0.01) {
  stopifnot(length(estimate) == 1L, is.finite(estimate), length(centre) == 1L, is.finite(centre))
  ok <- is.finite(draws)
  if (!any(ok) || mean(!ok) > max_nonfinite) stop("Too many non-finite bootstrap replicates.")
  d <- draws[ok]
  (1 + sum(abs(d - centre) >= abs(estimate))) / (length(d) + 1)
}

# Holm within each family. Rows without a family or a p-value are left NA.
wp7_holm <- function(p, family) {
  stopifnot(length(p) == length(family))
  out <- rep(NA_real_, length(p))
  use <- !is.na(p) & !is.na(family) & nzchar(family)
  for (f in unique(family[use])) {
    k <- use & family == f
    out[k] <- stats::p.adjust(p[k], "holm")
  }
  out
}

# Average over repeats of the concordance credit of one arm. All repeats and arms of one evaluation set
# share the comparable pairs, so a mean-over-repeats C is one weighted concordance of this kernel.
wp7_kernel <- function(time, event, lp) {
  lp <- as.matrix(lp)
  pm <- r4x_pairs(time, event, stats::setNames(lapply(seq_len(ncol(lp)), function(r) lp[, r]),
                                                 paste0("r", seq_len(ncol(lp)))))
  list(events = pm$events, comparable = pm$comparable, credit = list(c = Reduce(`+`, pm$credit) / ncol(lp)))
}

# Mean-over-repeats C of one arm: the point value and one value per column of multiplicities w.
wp7_c <- function(time, event, lp, w) {
  r4x_weighted_c(wp7_kernel(time, event, lp), w)$c[, 1L]
}

# IPCW Brier at the horizon: per-patient censoring weights under each column of multiplicities.
# `weights_fun` is r3_censor_weights (analysis/functions/r3_baselines_eval.R).
wp7_censor_matrix <- function(time, event, horizon, mult, weights_fun) {
  n <- length(time)
  vapply(seq_len(ncol(mult)), function(b) {
    index <- rep.int(seq_len(n), mult[, b])
    out <- numeric(n)
    out[index] <- weights_fun(time[index], event[index], horizon)$weight
    out
  }, numeric(n))
}

# Mean-over-repeats Brier of one arm: one value per column. `weighted` is censor weight x multiplicity.
wp7_brier <- function(time, event, horizon, risk, weighted) {
  target <- as.numeric(time <= horizon & event == 1L)
  squared <- rowMeans((target - as.matrix(risk))^2)
  as.vector(crossprod(weighted, squared)) / length(time)
}
