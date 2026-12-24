# Round 4 WP1 tests on synthetic data. Run from the repository root:
#   Rscript analysis/r4/nulls/test.R
# Set R3_SKIP_LOCAL=1 to skip the checks that need local result files.

invisible(Sys.setlocale("LC_ALL", "C"))
source("analysis/00_config.R")
source("analysis/functions/frozen_normalization.R")
source("analysis/functions/nested_benchmark.R")
source("analysis/r4/nulls/functions.R")
suppressPackageStartupMessages({
  library(survival)
  library(glmnet)
})

fails <- function(expr) inherits(tryCatch(expr, error = function(e) e), "error")

## Quantile bins
stopifnot(identical(as.vector(table(r4n_quantile_bin(c(5, 1, 4, 2, 3, 8, 7, 6), 4))), rep(2L, 4)),
          length(unique(r4n_quantile_bin(c(1, 1, 1, 1), 4))) == 1L)

## A synthetic pool
set.seed(1)
n <- 2000L
pool <- data.frame(abundance = rnorm(n), variability = rexp(n), abs_stat = rexp(n),
                   mapped_emtab = runif(n) < 0.9, mapped_gse = runif(n) < 0.85)
pool <- r4n_add_strata(pool)
obs <- order(-pool$abs_stat)[1:10]

## Candidate sets: mapping is exact, the minimum size holds, removed genes never return
cand <- lapply(obs, r4n_candidates, pool = pool)
for (i in seq_along(obs)) {
  stopifnot(length(cand[[i]]$rows) >= r4n_min_cell, obs[i] %in% cand[[i]]$rows,
            all(pool$mapping[cand[[i]]$rows] == pool$mapping[obs[i]]))
}
without <- lapply(obs, r4n_candidates, pool = pool, banned = obs)
stopifnot(!any(unlist(lapply(without, `[[`, "rows")) %in% obs),
          all(vapply(without, function(x) length(x$rows), integer(1)) >= r4n_min_cell))
# A dense cell is used unrelaxed; a sparse one relaxes variability, then abundance, then the statistic.
toy <- data.frame(bin_abundance = c(rep(1L, 30), rep(2L, 30)), bin_variability = rep(c(1L, 2L), 30),
                  bin_statistic = c(rep(1L, 45), rep(2L, 15)), mapping = "11")
stopifnot(r4n_candidates(toy, 1, min_cell = 15)$level == 0L,
          r4n_candidates(toy, 1, min_cell = 25)$level == 1L,
          r4n_candidates(toy, 1, min_cell = 40)$level == 2L,
          r4n_candidates(toy, 1, min_cell = 50)$level == 3L,
          fails(r4n_candidates(toy, 1, min_cell = 61)))

## Draws: equal size, no repeats within a list, inside the candidate sets, deterministic
m <- r4n_draw_matched(lapply(cand, `[[`, "rows"), 500L, 11L)
stopifnot(identical(dim(m), c(500L, 10L)), all(apply(m, 1L, anyDuplicated) == 0L))
for (j in seq_along(obs)) stopifnot(all(m[, j] %in% cand[[j]]$rows))
stopifnot(identical(m, r4n_draw_matched(lapply(cand, `[[`, "rows"), 500L, 11L)),
          !identical(m, r4n_draw_matched(lapply(cand, `[[`, "rows"), 500L, 12L)),
          all(rowSums(matrix(pool$mapped_emtab[m], 500L)) == sum(pool$mapped_emtab[obs])))
# Shared tight candidate set: still distinct, and each member is picked about equally often.
tight <- r4n_draw_matched(rep(list(1:25), 20), 2000L, 3L)
stopifnot(all(apply(tight, 1L, anyDuplicated) == 0L),
          max(abs(tabulate(tight, 25) / 2000 - 20 / 25)) < 0.04)
u <- r4n_draw_uniform(seq_len(n), 10L, 500L, 5L)
stopifnot(all(apply(u, 1L, anyDuplicated) == 0L), identical(u, r4n_draw_uniform(seq_len(n), 10L, 500L, 5L)))
stopifnot(length(r4n_nearest(pool, obs[1])$rows) == r4n_nearest_candidates,
          all(pool$mapping[r4n_nearest(pool, obs[1])$rows] == pool$mapping[obs[1]]))

## List statistics against a direct per-list implementation of the stage-24 rules
assoc <- data.frame(present = pool$mapped_emtab, log_hr = rnorm(n), p_value = runif(n)^3)
assoc$log_hr[!assoc$present] <- NA
assoc$p_value[!assoc$present] <- NA
sign_t <- sample(c(-1, 1), n, replace = TRUE)
lists <- r4n_draw_uniform(seq_len(n), 22L, 50L, 7L)
for (orientation in c(1, -1)) {
  got <- r4n_list_stats(lists, assoc, sign_t, orientation)
  for (i in seq_len(nrow(lists))) {
    rows <- lists[i, ]
    keep <- assoc$present[rows]
    same <- sign(orientation * assoc$log_hr[rows][keep]) == sign_t[rows][keep]
    fdr <- p.adjust(assoc$p_value[rows][keep], "BH")
    stopifnot(got$n_mapped[i] == sum(keep), got$n_same[i] == sum(same),
              got$n_nominal[i] == sum(same & assoc$p_value[rows][keep] < 0.05),
              got$n_bh[i] == sum(same & fdr < 0.05))
  }
}
both <- r4n_list_stats(lists, assoc, sign_t, 1)$n_same + r4n_list_stats(lists, assoc, sign_t, -1)$n_same
stopifnot(identical(both, r4n_list_stats(lists, assoc, sign_t, 1)$n_mapped))

## Plus-one tail probabilities
ref <- r4n_reference(1, rep(0, 99))
stopifnot(ref$p_upper == 1 / 100, ref$p_lower == 1, ref$percentile == 100)
ref <- r4n_reference(0, rep(0, 99))
stopifnot(ref$p_upper == 1, ref$p_lower == 1, ref$percentile == 50)

## Matching cannot see external outcomes
# The matching functions take TCGA covariates and mapping flags only, and the preparation step
# names no external outcome field.
stopifnot(identical(names(formals(r4n_candidates)), c("pool", "row", "min_cell", "banned")),
          identical(names(formals(r4n_draw_matched)), c("candidates", "n_lists", "seed")))
prepare_text <- local({
  env <- new.env()
  exprs <- parse("analysis/r4/nulls/associations.R")
  for (e in exprs) if (is.call(e) && identical(e[[1]], as.name("<-")) &&
                       identical(e[[2]], as.name("r4n_prepare"))) eval(e, env)
  paste(deparse(env$r4n_prepare), collapse = " ")
})
for (word in c("survival time", "observation period", "outcome", "death", "log_hr_external", "p_value",
               "pData", "supplementary_table", "r4n_associations", "external_gene")) {
  stopifnot(!grepl(word, prepare_text, fixed = TRUE))
}
# Changing every external result changes no draw.
before <- r4n_draw_matched(lapply(obs, function(i) r4n_candidates(pool, i)$rows), 100L, 21L)
pool_changed <- cbind(pool, external_log_hr = rnorm(n, 10), external_p = 0)
after <- r4n_draw_matched(lapply(obs, function(i) r4n_candidates(pool_changed, i)$rows), 100L, 21L)
stopifnot(identical(before, after))

## Training-only random-panel selection and ridge fit (leakage fixture)
set.seed(2)
n_gene <- 120L; n_pat <- 60L; n_norm <- 12L
samples <- c(sprintf("P%02d", seq_len(n_pat)), sprintf("N%02d", seq_len(n_norm)))
counts <- matrix(rnbinom(n_gene * length(samples), mu = 200, size = 2), n_gene,
                 dimnames = list(sprintf("G%03d", seq_len(n_gene)), samples))
patients <- samples[seq_len(n_pat)]
normals <- samples[-seq_len(n_pat)]
test_idx <- 1:15; train_idx <- 16:60
# A gene expressed only in held-out patients must never enter the training universe.
counts["G001", ] <- 0
counts["G001", patients[test_idx]] <- 5000
# A gene with no training variation is excluded from the panel universe.
counts["G002", ] <- 0
# A real expression signal, so the chosen penalty leaves nonzero gene coefficients.
signal <- as.numeric(scale(rowSums(t(log(counts[3:8, patients] + 1)))))
time <- rexp(n_pat, exp(2.5 * signal) / 1000) + 1
event <- rbinom(n_pat, 1, 0.8)
clinical_mm <- cbind(age = rnorm(n_pat), male = rbinom(n_pat, 1, 0.5))
run <- function(counts, time, event) {
  expr <- r4n_fold_expression(counts, patients, normals, train_idx, test_idx)
  universe <- r4n_panel_universe(expr, train_idx)
  ids <- union(sprintf("G%03d", 3:8), r4n_panel(universe, 30L, 1L, 1L, 1L))
  foldid <- with_random_seed(99L, event_stratified_folds(event[train_idx], 5L))
  fit <- suppressWarnings(r4n_ridge(expr, ids, clinical_mm, time, event, train_idx, test_idx, foldid))
  list(train = expr[, train_idx], universe = universe, ids = ids, lambda = fit$lambda,
       lp = fit$lp_test, risk = fit$risk_test)
}
base <- run(counts, time, event)
stopifnot(!"G001" %in% rownames(base$train), !"G002" %in% base$universe, !anyDuplicated(base$ids),
          # genes contribute beyond the clinical columns
          sd(residuals(lm(base$lp ~ clinical_mm[test_idx, ]))) > 1e-3,
          identical(r4n_panel(base$universe, 30L, 1L, 1L, 1L), r4n_panel(base$universe, 30L, 1L, 1L, 1L)),
          !identical(r4n_panel(base$universe, 30L, 1L, 1L, 1L), r4n_panel(base$universe, 30L, 1L, 1L, 2L)))
# Held-out outcomes: nothing changes.
time2 <- time; event2 <- event
time2[test_idx] <- rev(time2[test_idx]) * 7
event2[test_idx] <- 1 - event2[test_idx]
stopifnot(identical(run(counts, time2, event2), base))
# Held-out counts of one patient: training objects and every other held-out score are unchanged.
counts2 <- counts
counts2[, patients[test_idx[1]]] <- rev(counts2[, patients[test_idx[1]]]) * 50L
moved <- run(counts2, time, event)
stopifnot(identical(moved$train, base$train), identical(moved$universe, base$universe),
          identical(moved$ids, base$ids), identical(moved$lambda, base$lambda),
          identical(moved$lp[-1], base$lp[-1]), !identical(moved$lp[1], base$lp[1]))
# Positive control: a training change is visible.
counts3 <- counts
counts3[, patients[train_idx[1:5]]] <- counts3[, patients[train_idx[1:5]]] * 10L + 3L
stopifnot(!identical(run(counts3, time, event)$train, base$train))

## Seeds, balanced count, within-fold concordance
grid <- expand.grid(r = 1:10, f = 1:5, d = 1:100)
seeds <- mapply(r4n_panel_seed, grid$r, grid$f, grid$d)
stopifnot(!anyDuplicated(seeds), !any(seeds %in% r4n_stream_seed(1:1000)))
stopifnot(r4n_balanced_count(list(1:5, c(1:3, 7:9), 1:4), 3L) == 3L,
          r4n_balanced_count(list(1:5, 1:5), 3L) == 0L,
          r4n_balanced_count(list(2:5, 1:5), 2L) == 0L)
t_ <- c(1, 2, 3, 4, 5, 6); e_ <- c(1, 1, 0, 1, 1, 0); lp_ <- c(6, 1, 4, 3, 2, 5); f_ <- c(1, 1, 1, 2, 2, 2)
pairs <- concordant <- 0
for (i in 1:6) for (j in 1:6) if (f_[i] == f_[j] && e_[i] == 1 && t_[i] < t_[j]) {
  pairs <- pairs + 1
  concordant <- concordant + (lp_[i] > lp_[j])
}
stopifnot(abs(r4n_within_fold_c(t_, e_, lp_, f_) - concordant / pairs) < 1e-12)

## Local aggregate checks (only when the run's tables exist)
if (Sys.getenv("R3_SKIP_LOCAL") != "1" && file.exists("results/tables/r4_nulls_reference_summary.csv")) {
  s <- read.csv("results/tables/r4_nulls_reference_summary.csv")
  stopifnot(all(s$null_draws == r4n_lists_per_scheme),
            all(abs(s$p_upper - (1 + s$n_null_ge) / (1 + s$null_draws)) < 1e-12),
            all(s$observed_mapped <= s$list_size),
            all(read.csv("results/tables/r4_nulls_reproduction_checks.csv")$passed))
  matched <- s[s$scheme != "uniform", ]
  stopifnot(all(matched$null_mapped_min == matched$observed_mapped),
            all(matched$null_mapped_max == matched$observed_mapped))
}

message("r4_nulls tests passed.")
