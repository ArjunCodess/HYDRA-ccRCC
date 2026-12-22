# Round 3-B external transfer: pure functions (no file or network access).
# Everything here is deterministic and is covered by analysis/tests/test_r3_external.R.

r3_model_md5 <- "391e1186c0e5859d15d887bc22b40e87"
r3_boot_seed <- 2026122102L      # same seed as Round 2, so bootstrap index sets pair across variants
r3_orient_seed <- 2026122201L
r3_variants <- c("H0", "H1", "H2")
r3_marker_panel <- c("MKI67", "TOP2A", "CDK1", "CCNB1", "CCNB2", "BUB1", "AURKA", "PLK1", "MCM2",
                     "PCNA", "CENPF", "UBE2C")

# Arithmetic mean of the rows sharing a symbol, in universe order. Absent symbols stay NA.
r3_collapse <- function(expr, symbol, universe) {
  stopifnot(length(symbol) == nrow(expr), !anyDuplicated(universe))
  keep <- !is.na(symbol) & symbol %in% universe
  full <- matrix(NA_real_, length(universe), ncol(expr), dimnames = list(universe, colnames(expr)))
  if (!any(keep)) return(full)
  s <- symbol[keep]
  sums <- rowsum(expr[keep, , drop = FALSE], s, reorder = TRUE)
  n <- as.numeric(table(factor(s, levels = rownames(sums))))
  full[rownames(sums), ] <- sums / n
  full
}

# Orientation is applied once, on the collapsed expression, before any ranking.
r3_orient <- function(collapsed, sign) {
  stopifnot(length(sign) == 1L, sign %in% c(-1, 1))
  collapsed * sign
}

# Within-sample percentile ranks over the rows that exist for the cohort. With a complete universe
# this is exactly the Round 2 rule, (average rank - 0.5) / universe size.
r3_rank_cols <- function(collapsed) {
  rows <- which(rowSums(!is.na(collapsed)) > 0L)
  m <- collapsed[rows, , drop = FALSE]
  valid <- colSums(!is.finite(m)) == 0L
  ranked <- matrix(NA_real_, nrow(collapsed), ncol(collapsed), dimnames = dimnames(collapsed))
  for (i in which(valid)) {
    ranked[rows, i] <- (rank(m[, i], ties.method = "average") - 0.5) / length(rows)
  }
  list(values = ranked, valid = valid, n_rows = length(rows))
}

# Panel feature matrix (panel genes x samples) on the locked standardized scale. Panel genes that are
# absent from the cohort get 0 (the locked centre) and are counted.
#   H0: within-sample percentile ranks (Round 2), then locked centre and SD.
#   H1: within-gene cross-sample percentile mapped to the TCGA training quantile of that gene.
#   H2: within-gene cohort z-score (location-scale).
r3_features <- function(variant, model, collapsed, ranks = NULL, train_panel_ranks = NULL) {
  stopifnot(variant %in% r3_variants)
  panel <- model$panel
  samples <- colnames(collapsed)
  x <- matrix(0, length(panel), length(samples), dimnames = list(panel, samples))
  in_rows <- panel %in% rownames(collapsed)
  has_data <- in_rows
  has_data[in_rows] <- rowSums(!is.na(collapsed[panel[in_rows], , drop = FALSE])) > 0L
  genes <- panel[has_data]
  if (variant == "H0") {
    stopifnot(!is.null(ranks))
    x[genes, ] <- (ranks$values[genes, , drop = FALSE] - model$center[genes]) / model$scale[genes]
  } else if (variant == "H1") {
    stopifnot(!is.null(train_panel_ranks), all(genes %in% rownames(train_panel_ranks)))
    n <- length(samples)
    for (g in genes) {
      u <- (rank(collapsed[g, ], ties.method = "average") - 0.5) / n
      mapped <- stats::quantile(train_panel_ranks[g, ], probs = u, type = 7, names = FALSE)
      x[g, ] <- (mapped - model$center[g]) / model$scale[g]
    }
  } else {
    for (g in genes) {
      v <- collapsed[g, ]
      s <- stats::sd(v)
      x[g, ] <- if (is.finite(s) && s > 0) (v - mean(v)) / s else 0
    }
  }
  attr(x, "n_panel_present") <- length(genes)
  x
}

# Linear predictors from the locked coefficients. `terms` may omit the T term for cohorts without T.
r3_scores <- function(model, covariates, x, terms = model$terms) {
  stopifnot(identical(covariates$sample, colnames(x)), all(terms %in% model$terms),
            identical(rownames(x), model$panel))
  xc <- as.matrix(covariates[, terms, drop = FALSE])
  rank_part <- unname(drop(crossprod(x, model$augmented[paste0("rank:", model$panel)])))
  data.frame(sample = covariates$sample,
             clinical_lp = unname(drop(xc %*% model$clinical[terms])),
             augmented_lp = unname(drop(xc %*% model$augmented[terms])) + rank_part,
             rank_lp = rank_part)
}

# Outcome-free diagnostics of how well a feature matrix matches the locked training scale and the
# TCGA training correlation structure of the panel.
r3_feature_diagnostics <- function(x, train_x) {
  stopifnot(identical(rownames(x), rownames(train_x)))
  keep <- apply(x, 1L, stats::sd) > 0
  off <- function(m) {
    cm <- stats::cor(t(m[keep, , drop = FALSE]), method = "spearman")
    cm[upper.tri(cm)]
  }
  data.frame(n_samples = ncol(x), n_panel_genes = nrow(x), n_panel_constant = sum(!keep),
             mean_abs_feature_mean = mean(abs(rowMeans(x))),
             mean_abs_sd_minus_one = mean(abs(apply(x, 1L, stats::sd) - 1)),
             panel_correlation_agreement = stats::cor(off(x), off(train_x), method = "spearman"))
}

# Gene-wise Spearman correlation of every row of `e` with `y` (rows with no variation give NA).
r3_spearman_rows <- function(e, y) {
  ok <- is.finite(y) & colSums(!is.finite(e)) == 0L
  stopifnot(sum(ok) >= 5L)
  ranked <- t(apply(e[, ok, drop = FALSE], 1L, rank))
  suppressWarnings(drop(stats::cor(t(ranked), rank(y[ok]))))
}

r3_assoc_agreement <- function(a, b) {
  stats::cor(a, b, method = "spearman", use = "pairwise.complete.obs")
}

# Patient-bootstrap percentile interval for the across-gene agreement of one cohort's association
# vector with fixed reference vectors. A draw that raises an error is recomputed on the same
# resampled indices up to `max_attempts` times (the sampling stream is not advanced by a retry, so a
# retried draw equals the draw that would have succeeded first time). A draw that still fails, or
# that yields a non-finite agreement, stops the run: a draw is never dropped silently. R on the
# development machine occasionally raised spurious base-R errors (see docs/R3_EXTERNAL.md section 11),
# which under the former drop-on-error rule moved the interval bounds in the fourth decimal.
r3_assoc_bootstrap <- function(e, y, references, draws = 1000L, seed = r3_orient_seed, max_attempts = 5L) {
  set.seed(seed)
  n <- ncol(e)
  est <- vapply(references, function(ref) r3_assoc_agreement(r3_spearman_rows(e, y), ref), numeric(1))
  boot <- matrix(NA_real_, draws, length(references), dimnames = list(NULL, names(references)))
  one_draw <- function(i) {
    a <- r3_spearman_rows(e[, i, drop = FALSE], y[i])
    vapply(references, function(ref) r3_assoc_agreement(a, ref), numeric(1))
  }
  for (b in seq_len(draws)) {
    i <- sample.int(n, replace = TRUE)
    out <- NULL
    for (attempt in seq_len(max_attempts)) {
      out <- tryCatch(one_draw(i), error = function(err) err)
      if (!inherits(out, "error")) break
      message("Bootstrap draw ", b, " failed (attempt ", attempt, " of ", max_attempts, "): ", conditionMessage(out))
    }
    if (inherits(out, "error")) {
      stop("Association bootstrap draw ", b, " failed after ", max_attempts, " attempts: ", conditionMessage(out))
    }
    if (!all(is.finite(out))) stop("Association bootstrap draw ", b, " produced a non-finite agreement.")
    boot[b, ] <- out
  }
  data.frame(reference = names(references), estimate = unname(est),
             lower = apply(boot, 2L, stats::quantile, probs = 0.025, names = FALSE),
             upper = apply(boot, 2L, stats::quantile, probs = 0.975, names = FALSE),
             valid_draws = colSums(!is.na(boot)), row.names = NULL)
}

# Pre-registered decision rule (docs/R3_EXTERNAL.md section 1.7). Inputs are -1, 0 or +1.
r3_orientation_decision <- function(s_o2, s_o3) {
  stopifnot(s_o2 %in% c(-1, 0, 1), s_o3 %in% c(-1, 0, 1))
  if (s_o2 != 0 && s_o3 != 0) {
    if (s_o2 == s_o3) return(list(sign = s_o2, status = "decided_two_lines"))
    return(list(sign = NA_real_, status = "unresolved_conflict"))
  }
  if (s_o2 != 0) return(list(sign = s_o2, status = "decided_single_line_O2"))
  if (s_o3 != 0) return(list(sign = s_o3, status = "decided_single_line_O3"))
  list(sign = NA_real_, status = "unresolved_no_evidence")
}

# s_O3 from the pre-registered thresholds. `grade` and `tstage` are data frames with columns
# reference, estimate, lower, upper for the references "E-MTAB-1980" and "TCGA-KIRC".
r3_s_o3 <- function(grade, tstage, control_rho) {
  if (!is.finite(control_rho) || control_rho <= 0.20) return(0)
  if (all(grade$lower > 0.10) && all(tstage$estimate > 0)) return(1)
  if (all(grade$upper < -0.10) && all(tstage$estimate < 0)) return(-1)
  0
}
