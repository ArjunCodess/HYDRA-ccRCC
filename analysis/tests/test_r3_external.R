# Unit tests for the Round 3-B external harmonization functions. Synthetic inputs only.
#   Rscript analysis/tests/test_r3_external.R
source("analysis/00_config.R")
source("analysis/functions/r2_transfer.R")
source("analysis/functions/r3_external_core.R")
source("analysis/functions/r3_external_inputs.R")
stopifnot(Sys.setlocale("LC_ALL", "C") == "C")
set.seed(703)

# ---- collapse: arithmetic mean over shared symbols, universe order, absent symbol NA -------------
expr <- matrix(c(1, 3, 10, 5, 2, 4, 20, 6), nrow = 4, dimnames = list(paste0("p", 1:4), c("a", "b")))
symbol <- c("A", "A", "B", NA)
col <- r3_collapse(expr, symbol, c("C", "A", "B"))
stopifnot(identical(rownames(col), c("C", "A", "B")), all(is.na(col["C", ])),
          identical(unname(col["A", ]), c(2, 3)), identical(unname(col["B", ]), c(10, 20)))

# ---- ranks: identical to the Round 2 rule on a complete universe; subset universe rescales -------
full <- matrix(c(5, 1, 3, 2, 8, 8, 4, 1), nrow = 4, dimnames = list(letters[1:4], c("s1", "s2")))
r <- r3_rank_cols(full)
r2 <- transfer_rank(full, data.frame(measurement = letters[1:4], symbol = letters[1:4]), letters[1:4])
stopifnot(all.equal(r$values, r2$values), identical(r$valid, r2$valid), r$n_rows == 4L)
part <- full
part["d", ] <- NA_real_
rp <- r3_rank_cols(part)
stopifnot(rp$n_rows == 3L, all(is.na(rp$values["d", ])), all.equal(unname(rp$values[, "s1"][1:3]), c(5 / 6, 1 / 6, 0.5)))
bad <- full
bad["a", "s2"] <- NA_real_
stopifnot(identical(unname(r3_rank_cols(bad)$valid), c(TRUE, FALSE)))

# ---- orientation: sign flip reverses within-sample ranks (no ties) and negates H2 ----------------
stopifnot(all.equal(r3_rank_cols(r3_orient(full[, "s1", drop = FALSE], -1))$values,
                    1 - r3_rank_cols(full[, "s1", drop = FALSE])$values))
stopifnot(inherits(try(r3_orient(full, 0), silent = TRUE), "try-error"))

# ---- features on a toy model --------------------------------------------------------------------
panel <- c("G1", "G2", "G3")
universe <- c(panel, "G4", "G5")
model <- list(terms = transfer_clinical_terms, panel = panel, universe = universe,
              center = c(G1 = 0.5, G2 = 0.4, G3 = 0.6), scale = c(G1 = 0.2, G2 = 0.25, G3 = 0.3),
              clinical = c(age = 0.02, grade_high = 0.7, t_high = 0.9),
              augmented = c(age = 0.01, grade_high = 0.5, t_high = 0.8, "rank:G1" = 0.3, "rank:G2" = -0.2,
                            "rank:G3" = 0.1))
e <- matrix(rnorm(5 * 8), 5, 8, dimnames = list(universe, paste0("t", 1:8)))
rk <- r3_rank_cols(e)
x0 <- r3_features("H0", model, e, ranks = rk)
stopifnot(all.equal(x0["G2", ], (rk$values["G2", ] - 0.4) / 0.25, check.attributes = FALSE),
          identical(attr(x0, "n_panel_present"), 3L))
train <- matrix(runif(3 * 50), 3, 50, dimnames = list(panel, NULL))
x1 <- r3_features("H1", model, e, train_panel_ranks = train)
u <- (rank(e["G1", ]) - 0.5) / 8
stopifnot(all.equal(x1["G1", ], (quantile(train["G1", ], u, type = 7, names = FALSE) - 0.5) / 0.2,
                    check.attributes = FALSE))
x2 <- r3_features("H2", model, e)
stopifnot(all.equal(unname(rowMeans(x2)), c(0, 0, 0)), all.equal(unname(apply(x2, 1L, sd)), c(1, 1, 1)))
# H1 and H2 depend on the other patients in the cohort; H0 does not.
x0_one <- r3_features("H0", model, e[, 1, drop = FALSE], ranks = r3_rank_cols(e[, 1, drop = FALSE]))
stopifnot(all.equal(x0_one[, 1], x0[, 1]))
x1_two <- r3_features("H1", model, e[, 1:2], train_panel_ranks = train)
stopifnot(!isTRUE(all.equal(x1_two[, 1], x1[, 1])))
# Mean-expression monotone transforms leave H1 unchanged; reversing the sign reverses its percentiles.
x1_exp <- r3_features("H1", model, exp(e), train_panel_ranks = train)
stopifnot(all.equal(x1, x1_exp))
x1_flip <- r3_features("H1", model, r3_orient(e, -1), train_panel_ranks = train)
stopifnot(all(abs(x1_flip["G1", ] - ((quantile(train["G1", ], 1 - u, type = 7, names = FALSE) - 0.5) / 0.2)) < 1e-12))
# Panel genes absent from a cohort contribute the locked centre (feature 0).
e_miss <- e
e_miss["G3", ] <- NA_real_
x_miss <- r3_features("H0", model, e_miss, ranks = r3_rank_cols(e_miss))
stopifnot(all(x_miss["G3", ] == 0), identical(attr(x_miss, "n_panel_present"), 2L))

# ---- scores: full model, T omitted (D1) -----------------------------------------------------------
cov <- data.frame(sample = colnames(e), age = 40 + 1:8, grade_high = rep(0:1, 4), t_high = rep(c(0, 0, 1, 1), 2))
sc <- r3_scores(model, cov, x0)
expected <- unname(drop(as.matrix(cov[, c("age", "grade_high", "t_high")]) %*% model$augmented[1:3]) +
  drop(t(x0) %*% model$augmented[4:6]))
stopifnot(all.equal(sc$augmented_lp, expected), all.equal(sc$rank_lp, unname(drop(t(x0) %*% model$augmented[4:6]))))
sc1 <- r3_scores(model, cov, x0, terms = c("age", "grade_high"))
stopifnot(all.equal(sc1$clinical_lp, 0.02 * cov$age + 0.7 * cov$grade_high),
          all.equal(sc1$augmented_lp, 0.01 * cov$age + 0.5 * cov$grade_high + sc$rank_lp))
stopifnot(inherits(try(r3_scores(model, cov[8:1, ], x0), silent = TRUE), "try-error"))

# ---- diagnostics ----------------------------------------------------------------------------------
train_x <- (train - model$center) / model$scale
d <- r3_feature_diagnostics(x2, train_x)
stopifnot(d$n_panel_genes == 3L, d$mean_abs_feature_mean < 1e-12, d$mean_abs_sd_minus_one < 1e-12)

# ---- association and agreement ---------------------------------------------------------------------
y <- c(1, 2, 3, 4, 5, 6, 7, 8)
g <- rbind(up = y + rnorm(8, sd = 0.1), down = -y + rnorm(8, sd = 0.1), flat = rep(1, 8) + c(0, rnorm(7, sd = 1)))
a <- r3_spearman_rows(g, y)
stopifnot(a["up"] > 0.95, a["down"] < -0.95)
a2 <- r3_spearman_rows(-g, y)
stopifnot(all.equal(unname(a2), -unname(a)))
big <- matrix(rnorm(200 * 30), 200, 30, dimnames = list(paste0("g", 1:200), NULL))
yy <- rep(1:3, 10)
big[1:100, ] <- big[1:100, ] + rep(yy, each = 100)
refs <- list(ref = r3_spearman_rows(big, yy))
bs <- r3_assoc_bootstrap(big, yy, refs, draws = 50L, seed = 5L)
stopifnot(bs$estimate > 0.99, bs$lower <= bs$estimate + 1e-12, bs$valid_draws == 50L)
bs2 <- r3_assoc_bootstrap(big, yy, refs, draws = 50L, seed = 5L)
stopifnot(identical(bs, bs2))
bsn <- r3_assoc_bootstrap(-big, yy, refs, draws = 50L, seed = 5L)
stopifnot(bsn$estimate < -0.99)
# A transient error is retried on the same resampled indices and leaves the result unchanged; a draw
# that keeps failing stops the run instead of being dropped.
real_rows <- r3_spearman_rows
calls <- 0L
r3_spearman_rows <- function(e, y) {
  calls <<- calls + 1L
  if (calls %in% c(4L, 5L)) stop("injected transient fault")
  real_rows(e, y)
}
bs_retry <- suppressMessages(r3_assoc_bootstrap(big, yy, refs, draws = 50L, seed = 5L))
stopifnot(identical(bs, bs_retry), calls == 53L)
calls <- 0L
r3_spearman_rows <- function(e, y) {
  calls <<- calls + 1L
  if (calls > 3L) stop("injected persistent fault")
  real_rows(e, y)
}
persistent <- try(suppressMessages(r3_assoc_bootstrap(big, yy, refs, draws = 50L, seed = 5L, max_attempts = 3L)),
                  silent = TRUE)
stopifnot(inherits(persistent, "try-error"), grepl("draw 3 failed after 3 attempts", conditionMessage(attr(persistent, "condition"))))
r3_spearman_rows <- real_rows

# ---- decision rule truth table ---------------------------------------------------------------------
stopifnot(identical(r3_orientation_decision(1, 1)$sign, 1), identical(r3_orientation_decision(-1, -1)$sign, -1),
          is.na(r3_orientation_decision(1, -1)$sign), r3_orientation_decision(1, -1)$status == "unresolved_conflict",
          identical(r3_orientation_decision(0, -1)$sign, -1), r3_orientation_decision(0, -1)$status == "decided_single_line_O3",
          identical(r3_orientation_decision(1, 0)$sign, 1), is.na(r3_orientation_decision(0, 0)$sign))
gr_neg <- data.frame(reference = c("E", "T"), estimate = c(-0.5, -0.4), lower = c(-0.55, -0.45), upper = c(-0.45, -0.35))
gr_pos <- data.frame(reference = c("E", "T"), estimate = c(0.5, 0.4), lower = c(0.45, 0.35), upper = c(0.55, 0.45))
t_neg <- data.frame(reference = c("E", "T"), estimate = c(-0.2, -0.1), lower = NA_real_, upper = NA_real_)
t_pos <- data.frame(reference = c("E", "T"), estimate = c(0.2, 0.1), lower = NA_real_, upper = NA_real_)
stopifnot(r3_s_o3(gr_neg, t_neg, 0.4) == -1, r3_s_o3(gr_pos, t_pos, 0.4) == 1, r3_s_o3(gr_neg, t_neg, 0.1) == 0,
          r3_s_o3(gr_neg, t_pos, 0.4) == 0)

# ---- CPTAC patient selection: largest library, ties by sample barcode ------------------------------
counts <- cbind(a1 = c(5, 5), a2 = c(9, 9), b1 = c(4, 4), b2 = c(4, 4))
keep <- r3_cptac_select(counts, c("S-a1", "S-a2", "S-b2", "S-b1"), c("A", "A", "B", "B"))
stopifnot(identical(keep, c(2L, 4L)))

# ---- Round 2 model gate: wrong checksum must stop --------------------------------------------------
tmp <- tempfile(fileext = ".rds")
saveRDS(list(a = 1), tmp)
stopifnot(inherits(try(r3_check_model(tmp), silent = TRUE), "try-error"))

# ---- Metrics reuse the Round 2 bootstrap: same data give identical paired draws ---------------------
dat <- data.frame(sample = paste0("p", 1:30), clinical_lp = rnorm(30), augmented_lp = rnorm(30),
                  os_time = rexp(30), os_event = rbinom(30, 1, 0.5))
m1 <- transfer_metrics(dat, draws = 40L)
m2 <- transfer_metrics(dat, draws = 40L)
stopifnot(identical(m1, m2), identical(m1$metric, c("clinical_c", "augmented_c", "delta_c")))
cat("test_r3_external.R: all checks passed\n")
