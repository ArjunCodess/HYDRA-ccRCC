# Round 4 WP6 tests:  Rscript analysis/r4/external/test.R
# Synthetic inputs only. R3_SKIP_LOCAL=1 is accepted for CI; no check here needs local data.
invisible(compiler::enableJIT(0L))
source("analysis/functions/r2_transfer.R")
source("analysis/functions/r3_external_core.R")
source("analysis/r4/external/functions.R")
stopifnot(Sys.setlocale("LC_ALL", "C") == "C")
fails <- function(expr) inherits(try(expr, silent = TRUE), "try-error")

# ---- pair matrices agree with survival::concordance, including tied times and tied scores --------
set.seed(61)
n <- 60L
time <- sample(1:20, n, replace = TRUE)
event <- rbinom(n, 1L, 0.5)
s1 <- round(rnorm(n), 1)
s2 <- round(s1 + rnorm(n), 1)
pm <- r4x_pairs(time, event, list(clinical = s1, augmented = s2))
one <- matrix(1, n, 1L)
point <- r4x_weighted_c(pm, one)
ref1 <- transfer_concordance(time, event, s1)
ref2 <- transfer_concordance(time, event, s2)
stopifnot(all.equal(point$pairs, unname(ref1["pairs"])),
          all.equal(unname(point$c[1, "clinical"]), unname(ref1["credit"] / ref1["pairs"])),
          all.equal(unname(point$c[1, "augmented"]), unname(ref2["credit"] / ref2["pairs"])))
# Every bootstrap draw equals the reference computed on the resampled rows.
set.seed(62)
index <- lapply(1:25, function(b) sample.int(n, replace = TRUE))
set.seed(62)
w <- r4x_weights(n, 25L)
stopifnot(identical(dim(w), c(n, 25L)), all(colSums(w) == n),
          all(vapply(1:25, function(b) identical(as.integer(w[, b]), tabulate(index[[b]], n)), logical(1))))
boot <- r4x_weighted_c(pm, w)
for (b in 1:25) {
  i <- index[[b]]
  r <- transfer_concordance(time[i], event[i], s2[i])
  stopifnot(abs(boot$c[b, "augmented"] - r["credit"] / r["pairs"]) < 1e-12, boot$pairs[b] == r["pairs"])
}

# ---- the fast paired bootstrap reproduces the Round 2 transfer_metrics interval exactly ----------
d <- data.frame(os_time = time, os_event = event, clinical_lp = s1, augmented_lp = s2)
reference <- transfer_metrics(d, draws = 200L)
fast <- r4x_paired_bootstrap(d, draws = 200L, seed = transfer_seed)
stopifnot(all.equal(unname(fast$point[c("clinical_c", "augmented_c", "delta_c")]), reference$estimate),
          all.equal(unname(apply(fast$draws, 2L, quantile, 0.025)), reference$lower),
          all.equal(unname(apply(fast$draws, 2L, quantile, 0.975)), reference$upper))
# Batching does not change the draws.
stopifnot(identical(fast$draws, r4x_paired_bootstrap(d, draws = 200L, seed = transfer_seed, batch = 7L)$draws))

# ---- interval summaries ---------------------------------------------------------------------------
ci <- r4x_intervals(d, fast)
stopifnot(identical(ci$method, c("percentile", "basic", "normal", "bca")), all(ci$lower < ci$upper))
est <- unname(fast$point["delta_c"])
stopifnot(all.equal(ci$lower[2], 2 * est - ci$upper[1]), all.equal(ci$upper[2], 2 * est - ci$lower[1]))
stopifnot(r4x_null_p(0, c(-1, 1, 0)) == 1, r4x_null_p(10, c(10, 11, 9)) == 1 / 4)

# ---- score model and censoring distribution ---------------------------------------------------------
set.seed(63)
cl <- rnorm(150, 2, 0.7)
au <- 1 + 0.9 * cl + rnorm(150, 0, 0.3)
sm <- r4x_score_model(cl, au)
x <- r4x_draw_scores(sm, 2e5)
stopifnot(abs(mean(x$clinical) - mean(cl)) < 0.01, abs(sd(x$clinical) - sd(cl)) < 0.01,
          abs(cor(x$clinical, x$augmented) - cor(cl, au)) < 0.005,
          abs(cor(x$z_clinical, x$u)) < 0.01, abs(sd(x$u) - 1) < 0.01)
cens <- r4x_censor_dist(c(2, 3, 5, 7), c(0, 1, 0, 0))
stopifnot(identical(cens$time, c(2, 5, 7)), abs(sum(cens$prob) - 1) < 1e-12, abs(cens$prob[1] - 0.25) < 1e-12)

# ---- calibration hits the requested discrimination and event fraction; null is a true null ----------
pop <- r4x_population(sm, cens, size = 1e5, seed = 64L)
for (delta in c(0, 0.025)) {
  cal <- r4x_calibrate(pop, clinical_c = 0.69, delta = delta, event_fraction = 0.2, shape = 1.2)
  stopifnot(abs(cal$clinical_c - 0.69) < 2e-4, abs(cal$delta_c - delta) < 2e-4,
            abs(cal$event_fraction - 0.2) < 1e-4)
}
# Same seed, same population; an independent population gives nearly the same truth.
stopifnot(identical(pop, r4x_population(sm, cens, size = 1e5, seed = 64L)))
check <- r4x_evaluate(r4x_population(sm, cens, size = 1e5, seed = 65L), cal$beta1, cal$beta2, cal$scale, 1.2)
stopifnot(abs(check$delta_c - cal$delta_c) < 0.01)

# ---- one simulated cohort is deterministic and independent of the caller's RNG state ----------------
a <- r4x_one_cohort(sm, cens, cal, shape = 1.2, n = 120L, draws = 100L, seed = 7L)
set.seed(999)
b <- r4x_one_cohort(sm, cens, cal, shape = 1.2, n = 120L, draws = 100L, seed = 7L)
stopifnot(identical(a, b), a["lower"] <= a["upper"], a["events"] > 0)
s <- r4x_summarise(rbind(c(estimate = 0.02, lower = 0.01, upper = 0.03, events = 30),
                         c(estimate = -0.02, lower = -0.03, upper = -0.01, events = 40),
                         c(estimate = 0.00, lower = -0.01, upper = 0.01, events = 50)), truth = 0.02)
stopifnot(all.equal(s$coverage, 1 / 3), all.equal(s$prob_excludes_zero, 2 / 3),
          all.equal(s$prob_excludes_zero_positive, 1 / 3), all.equal(s$mean_events, 40))
stopifnot(anyDuplicated(r4x_cohort_seed(rep(1:4, each = 8000), rep(rep(1:4, each = 2000), 4),
                                        rep(1:2000, 16))) == 0L,
          max(r4x_cohort_seed(4L, 4L, 2000L)) < .Machine$integer.max)

# ---- orientation: reversal negates gene coefficients and keeps p; no choice by survival -------------
set.seed(66)
e <- matrix(rnorm(3 * 40), 3, dimnames = list(c("A", "B", "C"), paste0("s", 1:40)))
clin <- data.frame(sample = colnames(e), os_time = rexp(40), os_event = rbinom(40, 1L, 0.6),
                   age = rnorm(40, 60, 8), grade_high = rbinom(40, 1L, 0.5), t_high = rbinom(40, 1L, 0.4))
g <- r4x_gene_models(e, clin, c("A", "B", "C", "Z"))
stopifnot(nrow(g) == 4L * 2L * 3L, sum(!g$present) == 6L)
dep <- g[g$orientation == "as_deposited" & g$present, ]
rev <- g[g$orientation == "sign_reversed" & g$present, ]
stopifnot(identical(dep$symbol, rev$symbol), identical(dep$model, rev$model),
          all(abs(dep$log_hr + rev$log_hr) < 1e-8), all(abs(dep$p_value - rev$p_value) < 1e-8))
counts <- r4x_direction_counts(data.frame(symbol = c("A", "B"), present = TRUE, log_hr = c(1, 2),
                                          p_value = c(0.001, 0.9), reference = c(1, -1)))
stopifnot(counts$same_direction == 1L, counts$opposite_direction == 1L, counts$same_nominal == 1L,
          counts$same_bh == 1L, counts$opposite_nominal == 0L, counts$present == 2L, counts$tested == 2L)

# ---- RECA-EU mapping rules -------------------------------------------------------------------------
cov <- data.frame(icgc_donor_id = c("d1", "d2", "d3", "d4"), donor_age_at_diagnosis = c("50", "60", "70", "40"),
                  donor_tumour_stage_at_diagnosis = c("T1N0M0", "T3N0M0", "T4N0M1", "T2NXM0"))
spec <- data.frame(icgc_specimen_id = c("p1", "p2", "p3", "p4"), tumour_grade = c("2", "3", "", "4"),
                   tumour_stage = c("T3aNXMX", "", "T1aN0M0", "T1bN0M0"),
                   specimen_type = "Primary tumour - solid tissue")
samples <- data.frame(donor = cov$icgc_donor_id, specimen = spec$icgc_specimen_id)
m <- r4x_recaeu_covariates(cov, spec, samples)
stopifnot(identical(m$sample, cov$icgc_donor_id), identical(m$grade_high, c(0, 1, NA, 1)),
          identical(m$t_high, c(1, 1, 0, 0)), identical(m$t_high_donor, c(0, 1, 1, 0)),
          identical(m$age, c(50, 60, 70, 40)))
out <- data.frame(icgc_donor_id = paste0("d", 1:5),
                  donor_vital_status = c("deceased", "alive", "2", "1", ""),
                  donor_survival_time = c("100", "200", "", "", "5"),
                  donor_interval_of_last_followup = c("90", "300", "400", "0", "6"))
y <- r4x_recaeu_labels(out)
stopifnot(identical(y$os_event, c(1L, 0L, 1L, 0L, NA)), identical(y$os_time, c(100, 300, 400, 0, NA)))
stopifnot(fails(r4x_recaeu_covariates(cov, spec, rbind(samples, samples[1, ]))))

message("WP6 external tests passed.")
