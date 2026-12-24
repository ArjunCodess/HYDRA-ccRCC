# Round 4 WP1 `nulls`: pure functions (no file or network access).
# Frozen rules: docs/R4_SPEC.md and the WP1 amendment in analysis/r4/nulls/amendment.md.
# Callers source analysis/functions/nested_benchmark.R and frozen_normalization.R first.

r4n_seed <- 2026122301L
r4n_bins <- list(abundance = 4L, variability = 4L, statistic = 20L)
r4n_min_cell <- 25L
r4n_nearest_candidates <- 50L
r4n_lists_per_scheme <- 10000L
r4n_alpha <- 0.05
r4n_panel_draws <- 100L
r4n_cpu_cap_seconds <- 24 * 3600

# Deterministic sub-stream seeds, all derived from the package seed.
r4n_stream_seed <- function(stream) r4n_seed + as.integer(stream)
r4n_panel_seed <- function(repeat_id, fold, draw) {
  stopifnot(repeat_id %in% 1:99, fold %in% 1:9, draw %in% 1:999)
  r4n_seed + 1000000L + (as.integer(repeat_id) * 10L + as.integer(fold)) * 1000L + as.integer(draw)
}

# ---- Matching (TCGA covariates and mapping flags only) ----

# Equal-count quantile bins by rank; ties keep one bin.
r4n_quantile_bin <- function(x, bins) {
  stopifnot(all(is.finite(x)), bins >= 1L)
  pmin(bins, pmax(1L, as.integer(ceiling(bins * rank(x, ties.method = "average") / length(x)))))
}

# `pool` has one row per gene: abundance, variability, abs_stat, mapped_emtab, mapped_gse.
r4n_add_strata <- function(pool, bins = r4n_bins) {
  stopifnot(is.logical(pool$mapped_emtab), is.logical(pool$mapped_gse),
            !anyNA(pool$mapped_emtab), !anyNA(pool$mapped_gse))
  pool$bin_abundance <- r4n_quantile_bin(pool$abundance, bins$abundance)
  pool$bin_variability <- r4n_quantile_bin(pool$variability, bins$variability)
  pool$bin_statistic <- r4n_quantile_bin(pool$abs_stat, bins$statistic)
  pool$mapping <- paste0(as.integer(pool$mapped_emtab), as.integer(pool$mapped_gse))
  pool
}

# Candidate set for one observed gene. Mapping pattern is never relaxed. Order:
#   level 0: mapping x abundance x variability x statistic
#   level 1: variability dropped
#   level 2: abundance also dropped
#   level 2 + w: statistic bin widened to +/- w bins
r4n_candidates <- function(pool, row, min_cell = r4n_min_cell, banned = integer(0)) {
  allowed <- !seq_len(nrow(pool)) %in% banned
  same_map <- pool$mapping == pool$mapping[row] & allowed
  dz <- abs(pool$bin_statistic - pool$bin_statistic[row])
  a <- pool$bin_abundance == pool$bin_abundance[row]
  v <- pool$bin_variability == pool$bin_variability[row]
  tries <- list(same_map & dz == 0L & a & v, same_map & dz == 0L & a, same_map & dz == 0L)
  for (level in seq_along(tries)) {
    if (sum(tries[[level]]) >= min_cell) {
      return(list(rows = which(tries[[level]]), level = level - 1L))
    }
  }
  for (width in seq_len(max(pool$bin_statistic))) {
    rows <- which(same_map & dz <= width)
    if (length(rows) >= min_cell) return(list(rows = rows, level = 2L + width))
  }
  stop("A mapping pattern has fewer than ", min_cell, " pool genes.")
}

# Descriptive sensitivity: the `n` pool genes of the same mapping pattern closest in |statistic|.
r4n_nearest <- function(pool, row, n = r4n_nearest_candidates) {
  rows <- which(pool$mapping == pool$mapping[row])
  d <- abs(pool$abs_stat[rows] - pool$abs_stat[row])
  list(rows = rows[order(d, rows)][seq_len(min(n, length(rows)))], level = NA_integer_)
}

# Uniform equal-sized lists, without replacement within a list. `eligible` restricts the pool rows.
r4n_draw_uniform <- function(eligible, size, n_lists, seed) {
  stopifnot(length(eligible) >= size, size >= 1L)
  set.seed(seed)
  out <- matrix(0L, n_lists, size)
  for (i in seq_len(n_lists)) out[i, ] <- eligible[sample.int(length(eligible), size)]
  out
}

# Matched lists: column j is drawn from the candidate set of observed gene j, uniformly among
# genes not already in that list (rejection sampling). The most constrained genes go first.
r4n_draw_matched <- function(candidates, n_lists, seed) {
  k <- length(candidates)
  sizes <- vapply(candidates, length, integer(1))
  if (any(sizes < k)) stop("A candidate set is smaller than the list.")
  order_j <- order(sizes, seq_len(k))
  set.seed(seed)
  out <- matrix(0L, n_lists, k)
  done <- integer(0)
  for (j in order_j) {
    cand <- candidates[[j]]
    pick <- cand[sample.int(length(cand), n_lists, replace = TRUE)]
    repeat {
      clash <- if (length(done)) rowSums(out[, done, drop = FALSE] == pick) > 0L else logical(n_lists)
      if (!any(clash)) break
      pick[clash] <- cand[sample.int(length(cand), sum(clash), replace = TRUE)]
    }
    out[, j] <- pick
    done <- c(done, j)
  }
  out
}

# ---- List statistics ----

# `assoc` columns: present (logical), log_hr, p_value; aligned to the pool rows.
# Same rules as analysis/24_funnel_ablations.R: unmapped genes leave the denominator, a mapped
# gene without a finite coefficient does not count as same direction, BH is within the mapped list.
r4n_list_stats <- function(lists, assoc, tcga_sign, orientation = 1, alpha = r4n_alpha) {
  stopifnot(orientation %in% c(-1, 1), nrow(assoc) == length(tcga_sign))
  present <- assoc$present
  p <- assoc$p_value
  p[!present] <- NA_real_
  same <- present & is.finite(assoc$log_hr) & sign(orientation * assoc$log_hr) == tcga_sign
  take <- function(v) matrix(v[as.vector(lists)], nrow(lists))
  m_present <- take(present)
  m_same <- take(same)
  m_p <- take(p)
  nominal <- m_same & !is.na(m_p) & m_p < alpha
  bh <- integer(nrow(lists))
  for (i in seq_len(nrow(lists))) {
    q <- stats::p.adjust(m_p[i, ], method = "BH")
    bh[i] <- sum(m_same[i, ] & !is.na(q) & q < alpha)
  }
  n_mapped <- rowSums(m_present)
  data.frame(n_mapped = n_mapped, n_same = rowSums(m_same), n_nominal = rowSums(nominal), n_bh = bh)
}

# Empirical reference distribution with plus-one tail probabilities.
r4n_reference <- function(observed, null) {
  stopifnot(length(observed) == 1L, is.finite(observed), length(null) >= 1L, all(is.finite(null)))
  b <- length(null)
  n_ge <- sum(null >= observed - 1e-12)
  n_le <- sum(null <= observed + 1e-12)
  p_upper <- (1 + n_ge) / (1 + b)
  p_lower <- (1 + n_le) / (1 + b)
  q <- stats::quantile(null, c(0.025, 0.5, 0.975), names = FALSE, type = 7)
  data.frame(observed = observed, null_draws = b, null_mean = mean(null),
             null_sd = if (b > 1L) stats::sd(null) else NA_real_,
             null_q025 = q[1], null_median = q[2], null_q975 = q[3],
             null_min = min(null), null_max = max(null),
             n_null_ge = n_ge, n_null_le = n_le,
             p_upper = p_upper, p_upper_mcse = sqrt(p_upper * (1 - p_upper) / b),
             p_lower = p_lower, p_lower_mcse = sqrt(p_lower * (1 - p_lower) / b),
             mean_mcse = if (b > 1L) stats::sd(null) / sqrt(b) else NA_real_,
             percentile = 100 * mean(null < observed - 1e-12) + 50 * mean(abs(null - observed) <= 1e-12))
}

# Correlation structure of one list: mean absolute pairwise Pearson correlation and the
# participation ratio of the correlation eigenvalues (an effective number of genes).
r4n_correlation_summary <- function(expr_rows) {
  cm <- stats::cor(t(expr_rows))
  ev <- eigen(cm, symmetric = TRUE, only.values = TRUE)$values
  c(mean_abs_cor = mean(abs(cm[upper.tri(cm)])), effective_genes = sum(ev)^2 / sum(ev^2))
}

# ---- Training-only random-panel ridge ----

# Count-QC universe, training size factors and frozen held-out size factors exactly as in
# analysis/31_nested_selection_benchmark.R. No outcome is an argument.
r4n_fold_expression <- function(counts, patient_samples, normal_samples, train_idx, test_idx,
                                min_count = 10, min_samples = 10) {
  train_cols <- c(patient_samples[train_idx], normal_samples)
  train_raw <- counts[, train_cols, drop = FALSE]
  keep <- rowSums(train_raw >= min_count) >= min_samples
  train_raw <- train_raw[keep, , drop = FALSE]
  train_sf <- DESeq2::estimateSizeFactorsForMatrix(train_raw)
  geo_mean <- exp(rowMeans(log(train_raw)))
  test_sf <- frozen_size_factors(counts[rownames(train_raw), patient_samples[test_idx], drop = FALSE],
                                 geo_mean)
  all_sf <- c(stats::setNames(train_sf, train_cols), test_sf)
  expr <- log2(sweep(counts[rownames(train_raw), patient_samples, drop = FALSE], 2,
                     all_sf[patient_samples], "/") + 1)
  stopifnot(all(is.finite(expr)))
  expr
}

# Genes that may enter a random panel: count-QC genes with nonzero training variation.
r4n_panel_universe <- function(expr, train_idx) {
  x <- expr[, train_idx, drop = FALSE]
  ss <- rowSums((x - rowMeans(x))^2)
  rownames(expr)[is.finite(ss) & ss > 0 & apply(x, 1L, max) > apply(x, 1L, min)]
}

r4n_panel <- function(universe, size, repeat_id, fold, draw) {
  stopifnot(size >= 1L, size <= length(universe))
  with_random_seed(r4n_panel_seed(repeat_id, fold, draw), sample(universe, size))
}

# Ridge Cox with the stage-31 design: unpenalized clinical columns first, the same inner folds,
# glmnet's default lambda path and lambda.min on deviance (fit_ridge_cox is unchanged).
r4n_ridge <- function(expr, ids, clinical_mm, time, event, train_idx, test_idx, foldid) {
  x_train <- cbind(clinical_mm[train_idx, , drop = FALSE], t(expr[ids, train_idx, drop = FALSE]))
  x_test <- cbind(clinical_mm[test_idx, , drop = FALSE], t(expr[ids, test_idx, drop = FALSE]))
  colnames(x_train) <- colnames(x_test) <- c(paste0("c", seq_len(ncol(clinical_mm))),
                                             paste0("g", seq_along(ids)))
  fit_ridge_cox(x_train = x_train, x_test = x_test, time = time[train_idx], event = event[train_idx],
                foldid = foldid, n_unpenalized = ncol(clinical_mm))
}

# Within-fold concordance: comparable pairs only inside a fold (higher lp = earlier death).
r4n_within_fold_c <- function(time, event, lp, fold) {
  unname(survival::concordance(survival::Surv(time, event) ~ lp + survival::strata(fold),
                               reverse = TRUE)$concordance)
}

# Largest draw index b such that draws 1..b are complete in every one of `folds` outer folds.
r4n_balanced_count <- function(completed, folds) {
  if (!length(completed) || length(completed) < folds) return(0L)
  min(vapply(completed, function(d) {
    d <- sort(unique(d))
    sum(cumprod(d == seq_along(d)))
  }, numeric(1)))
}
