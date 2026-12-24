# Tests for Round 4 WP7 (multiplicity and inference audit).
#   Rscript analysis/tests/r4_inference.R
# Synthetic fixtures, then consistency of the committed aggregate tables. No raw or scratch data.
local_lib <- file.path("environment", "R-library")
if (dir.exists(local_lib)) .libPaths(c(normalizePath(local_lib, winslash = "/"), .libPaths()))
suppressPackageStartupMessages(library(survival))
source("analysis/functions/r3_baselines_eval.R")
source("analysis/r4/external/functions.R")
source("analysis/r4/inference/functions.R")

near <- function(a, b, tolerance = 1e-10) {
  a <- unname(as.numeric(a))
  b <- unname(as.numeric(b))
  length(a) == length(b) && all(is.finite(a), is.finite(b)) && max(abs(a - b)) < tolerance
}
passed <- function(name) message("ok: ", name)
fails <- function(expr) inherits(try(expr, silent = TRUE), "try-error")

# ---- Holm ----------------------------------------------------------------------------------------------
by_hand <- function(p) {
  o <- order(p)
  m <- length(p)
  out <- numeric(m)
  running <- 0
  for (k in seq_len(m)) {
    running <- max(running, (m - k + 1) * p[o[k]])
    out[o[k]] <- min(1, running)
  }
  out
}
p <- c(0.01, 0.04, 0.03, 0.005)
stopifnot(near(wp7_holm(p, rep("a", 4)), c(0.03, 0.06, 0.06, 0.02)), near(by_hand(p), p.adjust(p, "holm")))
set.seed(1)
for (i in 1:200) {
  q <- round(runif(sample(1:30, 1))^2, 3)                                  # includes ties
  stopifnot(near(wp7_holm(q, rep("x", length(q))), p.adjust(q, "holm")), near(by_hand(q), p.adjust(q, "holm")))
}
passed("Holm equals p.adjust and a hand-written step-down")
family <- c("a", "b", "a", "", "b", "a", NA)
value <- c(0.01, 0.02, 0.03, 0.001, NA, 0.5, 0.2)
got <- wp7_holm(value, family)
stopifnot(near(got[c(1, 3, 6)], p.adjust(value[c(1, 3, 6)], "holm")), near(got[2], 0.02), all(is.na(got[c(4, 5, 7)])))
passed("families are adjusted separately; rows without a family or a p-value stay empty")

# ---- null-centred bootstrap p-value --------------------------------------------------------------------
draws <- c(0.5, 0.9, 1.0, 1.1, 1.5, 2.5)
# |d - 1| >= 1: only 2.5. So (1 + 1) / 7.
stopifnot(near(wp7_null_p(1, draws), 2 / 7), near(wp7_null_p(-1, -draws), 2 / 7))
stopifnot(near(wp7_null_p(0, rnorm(99)), 1), near(wp7_null_p(0.2, rep(0.2, 99)), 0.01))
passed("hand-computed p, sign symmetry, plus-one floor, zero estimate gives 1")
x <- rnorm(500, 3, 1)
stopifnot(near(wp7_null_p(3, x), wp7_null_p(3, x + 10, centre = 13)), near(wp7_null_p(3, x), r4x_null_p(3, x)))
passed("replicates are centred on the null: shifting replicates and centre changes nothing; matches WP6")
stopifnot(near(wp7_null_p(1, c(draws, rep(NA, 0))), 2 / 7), near(wp7_null_p(1, c(rep(1, 199), NA)), 1 / 200))
stopifnot(fails(wp7_null_p(1, c(1, NA))), fails(wp7_null_p(NA_real_, draws)))
passed("non-finite replicates are dropped within 1% and stop the run beyond it")
set.seed(2)
size <- function(shift) mean(replicate(1500, {
  y <- rnorm(60, shift)
  boot <- colMeans(matrix(sample(y, 60 * 999, replace = TRUE), 60))
  wp7_null_p(mean(y), boot) < 0.05
}))
null_rate <- size(0)
stopifnot(null_rate > 0.035, null_rate < 0.08, size(0.5) > 0.9)
passed(sprintf("rejection rate under the null %.3f, high under a clear effect", null_rate))

# ---- weighted concordance and Brier --------------------------------------------------------------------
set.seed(3)
n <- 60
time <- sample(1:40, n, replace = TRUE) * 50
event <- rbinom(n, 1, 0.6)
lp <- cbind(round(rnorm(n), 1), round(rnorm(n), 1), rnorm(n))
w <- cbind(1, r4x_weights(n, 5))
cindex <- function(i, r) concordance(Surv(time[i], event[i]) ~ lp[i, r], reverse = TRUE)$concordance
expected <- vapply(seq_len(ncol(w)), function(b) {
  i <- rep(seq_len(n), w[, b])
  mean(vapply(1:3, function(r) cindex(i, r), numeric(1)))
}, numeric(1))
stopifnot(near(wp7_c(time, event, lp, w), expected))
passed("mean-over-repeats weighted C equals survival::concordance on expanded resamples")
risk <- matrix(runif(n * 3), n, 3)
censor <- wp7_censor_matrix(time, event, 1095, w, r3_censor_weights)
got <- wp7_brier(time, event, 1095, risk, censor * w)
expected <- vapply(seq_len(ncol(w)), function(b) {
  i <- rep(seq_len(n), w[, b])
  cw <- r3_censor_weights(time[i], event[i], 1095)
  mean(vapply(1:3, function(r) mean(cw$weight * (cw$target - risk[i, r])^2), numeric(1)))
}, numeric(1))
stopifnot(near(got, expected))
passed("Brier with per-draw censoring weights equals direct computation on expanded resamples")

# ---- seeds and determinism -----------------------------------------------------------------------------
seeds <- vapply(names(wp7_streams), wp7_seed, numeric(1))
stopifnot(!anyDuplicated(seeds), all(seeds > 2026122306 + 1000 + 4e5), all(seeds < .Machine$integer.max))
passed("stream seeds are unique and clear of package and WP6 cohort seeds")
boot_once <- function() {
  set.seed(wp7_seed("CPTAC-3"))
  wp7_c(time, event, lp, r4x_weights(n, 50))
}
stopifnot(identical(boot_once(), boot_once()))
passed("seeded bootstrap is identical on rerun")

# ---- committed tables ----------------------------------------------------------------------------------
read <- function(name) utils::read.csv(file.path("results", "tables", paste0(name, ".csv")),
                                       stringsAsFactors = FALSE)
inventory <- read("r4_inference_inventory")
inventory$family[is.na(inventory$family)] <- ""
tested <- !is.na(inventory$raw_p)
stopifnot(!anyDuplicated(inventory$id), all(nzchar(inventory$no_test_reason[!tested])),
          all(tested[nzchar(inventory$family)]), all(is.na(inventory$holm_p) == !nzchar(inventory$family)),
          all(nzchar(inventory$inspection_history)))
stopifnot(near(inventory$holm_p[nzchar(inventory$family)],
               wp7_holm(inventory$raw_p, inventory$family)[nzchar(inventory$family)], 1e-8))
stopifnot(sum(inventory$family == "external14") == 14L, !any(inventory$family == "external14" & inventory$cohort == "RECA-EU"))
passed("inventory: every entry has a p-value or a reason; Holm values recompute; 14 external cells")
coverage <- read("r4_inference_coverage")
files <- list.files(file.path("results", "tables"), "^r[34]_.*\\.csv$")
files <- files[!startsWith(files, "r4_inference_")]
stopifnot(setequal(coverage$source_table, files), sum(coverage$inventory_entries) == nrow(inventory))
rows <- vapply(coverage$source_table, function(f) nrow(utils::read.csv(file.path("results", "tables", f))), numeric(1))
stopifnot(all(rows == coverage$source_rows))
passed("coverage: every Round 3 and 4 result table has a decision and unchanged row counts")
results <- read("r4_inference_tests")
stopifnot(all(results$abs_difference < 5e-9), all(results$nonfinite == 0), all(results$id %in% inventory$id))
r3 <- read("r3_external_metrics")
r3 <- r3[r3$metric == "delta_c", ]
i <- match(paste("r3_external", r3$cell, "delta_c", sep = ":"), results$id)
stopifnot(!anyNA(i), near(results$recomputed[i], r3$estimate, 1e-12))
passed("recomputed points agree with their sources; the 14 Round 3 values are exact at stored precision")
message("All WP7 tests passed.")
