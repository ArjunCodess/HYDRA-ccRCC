# Tests for Round 4 WP4 (extended selection-aware refit).
#   Rscript --no-init-file analysis/r4/refit/test.R
# The synthetic checks need no local data. The last section compares whatever
# draw records exist under tmp/r4/refit with the stored Round 3 records; set
# R3_SKIP_LOCAL=1 to skip it.
source("analysis/r4/refit/setup.R")
source("analysis/r4/refit/summarize.R")
suppressPackageStartupMessages(library(DESeq2))

near <- function(a, b, tolerance = 1e-8) {
  length(a) == length(b) && all(is.finite(a), is.finite(b)) && max(abs(a - b)) < tolerance
}
passed <- function(name) message("ok: ", name)
spec <- r3_spec()
r4 <- r4_spec()

# ---- frozen parameters and streams -----------------------------------------------
stopifnot(r4$draws == 500L, r4$prefix_draws == spec$planned_draws, r4$seed_new == 2026122304L,
          r4$rerun_draws == 20L, identical(r4$convergence, c(60L, 100L, 250L, 500L)),
          r4$fit_spec_version == spec$version, spec$seed == 2026122201L)
all_streams <- r4_streams(spec, r4)
stopifnot(length(all_streams) == 501L, identical(all_streams[1:61], r2_draw_streams(spec$seed, 61L)),
          !anyDuplicated(all_streams))
set.seed(9)
before <- .Random.seed
ids <- r4_rerun_ids(r4)
stopifnot(identical(before, .Random.seed), identical(ids, r4_rerun_ids(r4)), length(unique(ids)) == 20L,
          all(ids >= 1L & ids <= 500L))
passed("Round 3 streams are preserved for draws 0..60; rerun draws are deterministic")

# ---- synthetic cohort -------------------------------------------------------------
synthetic <- function(n, n_normal, n_genes, seed) {
  set.seed(seed)
  signal <- rnorm(n)
  patients <- data.frame(
    patient_barcode = sprintf("P%03d", seq_len(n)), sample_barcode = sprintf("P%03d-01A", seq_len(n)),
    age = runif(n, 35, 85),
    sex = factor(sample(spec$levels$sex, n, TRUE), spec$levels$sex),
    stage = factor(sample(spec$levels$stage, n, TRUE, prob = c(0.4, 0.15, 0.25, 0.2)), spec$levels$stage),
    grade = factor(sample(spec$levels$grade, n, TRUE), spec$levels$grade),
    stringsAsFactors = FALSE)
  death <- rexp(n, exp(1.0 * signal + 0.03 * (patients$age - 60) +
                         0.5 * (as.integer(patients$stage) - 1))) * 1200
  censor <- runif(n, 300, 4000)
  patients$os_time <- pmax(10, ceiling(pmin(death, censor) / 10) * 10)
  patients$os_event <- as.integer(death <= censor)
  genes <- sprintf("ENSG%011d.1", seq_len(n_genes))
  base <- runif(n_genes, 2, 7)
  up <- c(rep(2, 30), rep(-2, 10), rep(0, n_genes - 40))
  prognostic <- c(rep(0.8, 8), rep(0, n_genes - 8))
  tumor <- matrix(rnbinom(n * n_genes, mu = exp(base + up + outer(prognostic, signal)), size = 8), n_genes,
                  dimnames = list(genes, patients$sample_barcode))
  normals <- data.frame(patient_barcode = c(patients$patient_barcode[seq_len(n_normal - 5)],
                                            sprintf("X%03d", seq_len(5))), stringsAsFactors = FALSE)
  normals$sample_barcode <- paste0(normals$patient_barcode, "-11A")
  normal <- matrix(rnbinom(n_normal * n_genes, mu = exp(base), size = 8), n_genes,
                   dimnames = list(genes, normals$sample_barcode))
  symbols <- data.frame(ENSEMBL = sub("\\..*$", "", genes), SYMBOL = sprintf("G%03d", seq_len(n_genes)))
  geo <- dplyr::tibble(tcga_gene_id = genes, ensembl = symbols$ENSEMBL, symbol = symbols$SYMBOL,
                       gse40435_log2fc = ifelse(up != 0, up / 2, 0.1), gse40435_pvalue = ifelse(up != 0, 1e-4, 0.5),
                       gse53757_log2fc = ifelse(up != 0, up / 2, 0.1), gse53757_pvalue = ifelse(up != 0, 1e-4, 0.5))
  r3_make_cohort(patients, tumor, normals, normal, geo, symbols, spec)
}
cohort <- synthetic(160L, 25L, 300L, 11L)

# ---- the instrumented fit is the Round 3 fit --------------------------------------
original_select <- select_hydra_gene
a <- r3_draw_sample(all_streams[[2]], cohort$patients$os_event, 5L)
keep <- r3_normal_keep(cohort, a$oob)
reference <- r3_fit_pipeline(cohort, a$rows, keep, a$folds, spec)
fit <- r4_fit_pipeline(cohort, a$rows, keep, a$folds, spec)
stopifnot(identical(fit[names(reference)], reference), identical(select_hydra_gene, original_select),
          length(fit$shortlist) == reference$hydra_n_pass, reference$hydra_n_pass > 0,
          fit$shortlist[1] == reference$hydra_gene, !anyDuplicated(fit$shortlist),
          identical(fit$repro_ids, r3_fit_de(cohort, a$rows, keep, spec)$de$gene_id),
          all(fit$shortlist %in% fit$repro_ids))
strict <- spec
strict$thresholds$high_confidence_abs_log_hr <- 50
empty <- r4_fit_pipeline(cohort, a$rows, keep, a$folds, strict)
stopifnot(length(empty$shortlist) == 0L, empty$hydra_fallback, is.na(empty$hydra_gene),
          length(empty$repro_ids) == empty$repro_degs)
passed("instrumented fit returns the Round 3 fit plus the gate-passing and reproducible-DEG sets")

# ---- interrupted runs resume identically ------------------------------------------
fresh <- function(name) {
  directory <- file.path(tempdir(), name)
  unlink(directory, recursive = TRUE)
  dir.create(directory)
  directory
}
key <- list(tag = "test")
do <- function(directory, d, fun = r4_fit_pipeline, k = key) {
  r4_do_draw(cohort, d, all_streams[[d + 1L]], spec, r4, k, directory, fun, pause = 0)
}
read <- function(directory, d) readRDS(r3_draw_path(directory, d))
core <- function(record) record[c("key", "row", "predictions", "selection")]
once <- fresh("r4-once")
for (d in 0:3) invisible(do(once, d))
twice <- fresh("r4-twice")
for (d in 0:1) invisible(do(twice, d))
set.seed(123)  # an unrelated state at resume
again <- lapply(3:0, function(d) do(twice, d))
stopifnot(identical(vapply(again, `[[`, logical(1), "reused"), c(FALSE, FALSE, TRUE, TRUE)),
          all(vapply(0:3, function(d) identical(core(read(once, d)), core(read(twice, d))), logical(1))),
          read(once, 0L)$row$oob_n == 0L, identical(read(once, 1L)$selection$shortlist, fit$shortlist),
          identical(read(once, 1L)$predictions$lp, reference$lp))
passed("a resumed run equals an uninterrupted one in rows, predictions and gene sets")

# ---- failures, faults and stale keys ----------------------------------------------
directory <- fresh("r4-faults")
calls <- 0L
counted <- function(message) function(...) {
  calls <<- calls + 1L
  stop(message)
}
stat <- "level_without_death in the final fit: stage=Stage II (3 distinct patients)"
stopifnot(do(directory, 1L, counted(stat))$status == "failed", do(directory, 1L, counted(stat))$reused,
          calls == 1L)
calls <- 0L
x <- do(directory, 2L, counted("cannot allocate vector of size 1 Gb"))
stopifnot(x$status == "failed", x$faults == spec$runtime_retries + 1L, calls == spec$runtime_retries + 1L)
x <- do(directory, 2L)  # a later pass re-executes the same stream
stopifnot(!x$reused, x$status == "ok", identical(core(read(directory, 2L))[-1], core(read(once, 2L))[-1]),
          r4_set_aside_count(directory, 2L) == 1L)
calls <- 0L
for (i in 1:6) x <- do(directory, 3L, counted("an unexplained error"))
stopifnot(x$reused, calls == r4$max_reexecutions + 1L, r4_set_aside_count(directory, 3L) == 3L)
x <- do(directory, 1L, k = list(tag = "other"))
stopifnot(!x$reused, x$status == "ok", r4_set_aside_count(directory, 1L, "stale") == 1L)
passed("statistical failures are kept; machine faults and other errors re-execute the same draw")

# ---- key freezing --------------------------------------------------------------------
root <- fresh("r4-key")
r4_freeze_key(list(a = 1, b = 2), root)
r4_freeze_key(list(a = 1, b = 2), root)
stopifnot(grepl("differs .* in: b", tryCatch(r4_freeze_key(list(a = 1, b = 3), root),
                                             error = conditionMessage)))
passed("a changed key stops the run")

# ---- stability diagnostics ---------------------------------------------------------
sets <- list(c("a", "b"), c("b", "c"), character(), c("a", "b"), character())
j <- r4_jaccard(sets)
stopifnot(near(j[1, 2], 1 / 3), near(j[1, 4], 1), j[1, 3] == 0, is.na(j[3, 5]), all(is.na(diag(j))))
brute <- function(m, keep) {
  sub <- m[keep, keep]
  mean(sub[upper.tri(sub)], na.rm = TRUE)
}
pm <- r4_pair_mean(j)
loo <- vapply(1:5, function(i) brute(j, -i), numeric(1))
stopifnot(near(pm[["mean"]], brute(j, 1:5)), near(pm[["se"]], sqrt(4 / 5 * sum((loo - mean(loo))^2))))
stopifnot(near(r4_entropy_bits(c("a", "a", "b", "b")), 1), r4_entropy_bits(rep("a", 4)) == 0)
rows <- do.call(rbind, lapply(0:5, function(d) r3_empty_row(spec)))
rows$draw <- 0:5
rows$status <- c("ok", "ok", "ok", "ok", "ok", "failed")
rows$hydra_gene <- c("a", "a", "b", NA, "a", NA)
rows$hydra_fallback <- c(FALSE, FALSE, FALSE, TRUE, FALSE, NA)
rows$ridge_reason <- ""
rows$replacement_fallback <- FALSE
selections <- list(list(shortlist = c("a", "b"), repro = c("a", "b", "c")),
                   list(shortlist = "b", repro = c("b", "c")),
                   list(shortlist = character(), repro = "c"),
                   list(shortlist = c("a", "c"), repro = c("a", "c")), NULL)
full <- list(shortlist = c("a", "b"), repro = c("a", "b", "c"))
st <- r4_stability(rows, selections, full, r4, 5L)
value <- function(name) st$value[st$diagnostic == name]
stopifnot(all(st$fitted_draws == 4L), value("fallback_frequency") == 0.25,
          value("distinct_selected_genes") == 2, value("most_frequent_gene_frequency") == 0.5,
          near(value("selection_entropy_bits"), 1.5), near(value("effective_number_of_genes"), 2^1.5),
          near(value("same_selected_gene_pair_probability"), 1 / 6),
          near(value("shortlist_jaccard_mean"), mean(c(1 / 2, 0, 1 / 3, 0, 0, 0))),
          value("genes_ever_in_shortlist") == 3, value("genes_inclusion_at_least_0.5") == 2,
          near(value("full_cohort_shortlist_mean_inclusion_probability"), 0.5))
symbols <- data.frame(ENSEMBL = c("a", "b", "c"), SYMBOL = c("A", "B", "C"))
sel <- r4_selection_table(rows, selections, full, symbols, c(2L, 5L))
stopifnot(identical(sel$gene_id, c("a", "b", "c")), identical(unname(sel$draws_selected), c(2L, 1L, 0L)),
          identical(unname(sel$draws_in_shortlist), c(2L, 2L, 1L)),
          identical(unname(sel$draws_in_reproducible_degs), c(2L, 2L, 4L)),
          near(sel$selection_frequency_2, c(0.5, 0.5, 0)), near(sel$inclusion_probability_2, c(0.5, 1, 0)),
          identical(sel$in_full_cohort_shortlist, c(TRUE, TRUE, FALSE)))
passed("Jaccard, jackknife, entropy, inclusion probabilities and selection counts")

# ---- estimators and Monte Carlo errors --------------------------------------------------
make_rows <- function(n) {
  rows <- do.call(rbind, lapply(0:n, function(d) r3_empty_row(spec)))
  rows$draw <- 0:n
  rows$status <- "ok"
  set.seed(5)
  for (set in c("boot", "orig", "oob")) for (arm in spec$arms) for (m in c("c", "brier3")) {
    rows[[paste0(set, "_", arm, "_", m)]] <- if (m == "c") runif(n + 1, 0.6, 0.8) else runif(n + 1, 0.1, 0.2)
  }
  rows
}
rows <- make_rows(120L)
gamma <- list(clinical = 0.25, hydra = 0.25, ridge = 0.25)
e <- r4_estimates(rows, gamma, spec, r4, 100L)
r3 <- r3_summarize(rows[1:101, ], gamma, spec)
at <- function(t, est) t[t$contrast == "hydra_minus_clinical" & t$metric == "c" & t$estimator == est, ]
for (est in unique(r3$estimator)) {
  stopifnot(identical(at(e, est)[c("estimate", "interval_low", "interval_high")],
                      structure(at(r3, est)[c("estimate", "interval_low", "interval_high")],
                                row.names = attr(at(e, est), "row.names"))))
}
boot <- rows[2:101, ]
d_oob <- boot$oob_hydra_c - boot$oob_clinical_c
d_opt <- (boot$boot_hydra_c - boot$boot_clinical_c) - (boot$orig_hydra_c - boot$orig_clinical_c)
plus <- function(i) {
  one <- function(arm) 1 - r3_632plus_loss(1 - rows[[paste0("orig_", arm, "_c")]][1],
                                           1 - mean(boot[[paste0("oob_", arm, "_c")]][i]), 0.5)
  one("hydra") - one("clinical")
}
loo <- vapply(1:100, function(i) plus(-i), numeric(1))
stopifnot(near(at(e, "harrell_optimism_corrected")$estimate_mc_se, sd(d_opt) / 10),
          near(at(e, "oob_mean")$estimate_mc_se, sd(d_oob) / 10),
          near(at(e, "bootstrap_632")$estimate_mc_se, 0.632 * sd(d_oob) / 10),
          near(at(e, "bootstrap_632plus")$estimate_mc_se, sqrt(99 / 100 * sum((loo - mean(loo))^2))),
          all(e$interval_low_mc_se[e$estimator != "apparent"] > 0),
          identical(e, r4_estimates(rows, gamma, spec, r4, 100L)), all(e$draws == 100L),
          all(r4_validity(rows, spec, c(60L, 100L))$meets_min_valid))
rows$status[2:8] <- "failed"
stopifnot(all(r4_estimates(rows, gamma, spec, r4, 100L)$estimator == "not_reported"),
          !any(r4_validity(rows, spec, 100L)$meets_min_valid))
passed("estimates equal Round 3's on each prefix; Monte Carlo errors; 95% rule")

# The committed Round 3 draw table must give the committed Round 3 estimates.
old_rows <- read.csv(file.path(DIRS$tables, "r3_full_refit_draws.csv"), stringsAsFactors = FALSE)
old <- read.csv(file.path(DIRS$tables, "r3_full_refit_summary.csv"), stringsAsFactors = FALSE)
redone <- r4_estimates(old_rows, list(clinical = NA_real_, hydra = NA_real_, ridge = NA_real_), spec, r4, 60L)
m <- match(paste(redone$contrast, redone$metric, redone$estimator), paste(old$contrast, old$metric, old$estimator))
usable <- !(redone$metric == "brier3" & redone$estimator == "bootstrap_632plus")  # needs the full-fit risks
stopifnot(!anyNA(m), sum(usable) == 18L,
          near(redone$estimate[usable], old$estimate[m][usable], 1e-9),
          near(redone$interval_low[usable & redone$estimator != "apparent"],
               old$interval_low[m][usable & redone$estimator != "apparent"], 1e-9))
passed("committed Round 3 estimates and intervals are recovered from its draw table")

# ---- record comparison and WP5 predictions ------------------------------------------
records <- lapply(0:3, function(d) read(once, d))
same <- r4_compare_records(records[[2]], read(twice, 1L))
stopifnot(same$row_identical, same$predictions_identical, same$gene_sets_identical,
          r4_comparison_passes(same, 0))
other <- records[[2]]
other$predictions$lp[3, 2] <- other$predictions$lp[3, 2] + 1e-6
stopifnot(!r4_comparison_passes(r4_compare_records(records[[2]], other), r4$prefix_tolerance),
          !r4_comparison_passes(r4_compare_records(records[[2]], records[[3]]), r4$prefix_tolerance))
predictions <- r4_oob_predictions(records, cohort$patients, cohort$symbols)
first <- predictions[predictions$draw == 1L, ]
stopifnot(all(predictions$draw %in% 1:3), nrow(first) == records[[2]]$row$oob_n,
          identical(first$patient_id, cohort$patients$patient_barcode[a$oob]),
          identical(first$hydra_lp, unname(reference$lp[a$oob, "hydra"])),
          !anyDuplicated(predictions[c("draw", "patient_id")]))
passed("record comparison detects changes; WP5 predictions hold out-of-bag patients only")

# ---- end to end: 500 draws of a fake fit through finalize ----------------------------
# The fake fit takes its randomness from the draw stream, so it is deterministic.
# Set R4_DRY_DIR to keep the output (analysis/tests/r4_refit.py can then check it
# with R4_REFIT_TABLES=<that directory>/tables).
fake_fit <- function(cohort, rows, normal_keep, folds, spec) {
  n <- nrow(cohort$patients)
  signal <- -cohort$patients$os_time / 1000
  lp <- cbind(clinical = 0.3 * signal + rnorm(n), hydra = 0.5 * signal + rnorm(n), ridge = signal + rnorm(n))
  genes <- rownames(cohort$tumor_counts)
  short <- sample(genes[1:30], sample(0:8, 1L))
  repro <- unique(c(short, sample(genes, 100L)))
  list(lp = lp, risk3 = plogis(lp - 2), hydra_gene = if (length(short)) short[1] else NA_character_,
       hydra_n_pass = length(short), hydra_fallback = !length(short), ridge_lambda = 1,
       ridge_genes = length(repro), ridge_reason = "", repro_degs = length(repro), train_universe = 300L,
       n_tumor_columns = length(rows), n_normals = length(normal_keep), replacement_fallback = FALSE,
       shortlist = short, repro_ids = repro)
}
dry <- Sys.getenv("R4_DRY_DIR")
if (!nzchar(dry)) dry <- file.path(tempdir(), "r4-dry")
unlink(dry, recursive = TRUE)
for (part in c("root/draws", "root/rerun/draws", "r3", "tables", "figures")) {
  dir.create(file.path(dry, part), recursive = TRUE)
}
local({
  source("analysis/r4/refit/finalize.R", local = TRUE)
  quick <- r4
  quick$mc_resamples <- 200L
  DIRS <- list(tables = file.path(dry, "tables"), figures = file.path(dry, "figures"))
  R3_DRAWS <- file.path(dry, "r3")
  test_key <- list(spec = spec, r4_version = quick$version, inputs = c(x = "1"),
                   sources = tools::md5sum(r4_sources), versions = c(R = "test"), cohort = "synthetic")
  root <- file.path(dry, "root")
  for (d in 0:500) {
    invisible(r4_do_draw(cohort, d, all_streams[[d + 1L]], spec, quick, test_key, file.path(root, "draws"),
                         fake_fit))
  }
  for (d in r4_rerun_ids(quick)) {
    invisible(r4_do_draw(cohort, d, all_streams[[d + 1L]], spec, quick, test_key,
                         file.path(root, "rerun", "draws"), fake_fit))
  }
  for (d in 0:60) {
    invisible(r3_do_draw(cohort, d, all_streams[[d + 1L]], spec, test_key, R3_DRAWS, fake_fit))
  }
  # Stand-ins for the committed Round 3 tables, computed as r3_full_refit.R does.
  old <- r4_rows(lapply(0:60, function(d) readRDS(r3_draw_path(R3_DRAWS, d))))
  risk <- readRDS(r3_draw_path(R3_DRAWS, 0L))$predictions$risk3
  gamma <- lapply(stats::setNames(spec$arms, spec$arms), function(arm) {
    r3_no_information_brier(cohort$patients$os_time, cohort$patients$os_event, risk[, arm], spec$horizon)
  })
  out <- function(data, name) write_csv_atomic(data, file.path(DIRS$tables, paste0("r3_full_refit_", name, ".csv")))
  out(r3_round(old), "draws")
  out(r3_round(r3_summarize(old, gamma, spec)), "summary")
  out(r3_round(r3_arm_summary(old, spec)), "arms")
  out(r3_selection_table(old, cohort$symbols), "selection")
  utils::write.csv(data.frame(started = "2000-01-01T00:00:00", finished = "2000-01-01T01:00:00",
                              phase = "dry", wall_seconds = 3600, peak_worker_working_set_mib = 1),
                   file.path(root, "launches.csv"), row.names = FALSE)
  r4_load <- function(spec, r4) list(cohort = cohort, key = test_key)
  environment(r4_finalize) <- environment()
  r4_finalize(spec, quick, all_streams, root = root)

  table <- function(name) utils::read.csv(file.path(DIRS$tables, paste0("r4_refit_", name, ".csv")),
                                          stringsAsFactors = FALSE)
  predictions <- readr::read_csv(file.path(root, "oob_predictions.csv.gz"), show_col_types = FALSE)
  rerun <- table("rerun_check")
  stopifnot(nrow(table("draws")) == 501L, all(table("prefix_tables")$bytes_identical),
            all(table("prefix_check")$predictions_identical), nrow(rerun) == 20L,
            all(rerun$row_identical, rerun$predictions_identical, rerun$gene_sets_identical),
            nrow(table("summary")) == 20L, nrow(table("convergence")) == 80L,
            nrow(predictions) == sum(table("draws")$oob_n[-1]),
            identical(names(predictions)[1:3], c("draw", "patient_id", "selected_gene")),
            all(file.exists(file.path(DIRS$figures, c("r4_refit_convergence.png", "r4_refit_selection.png")))),
            !any(grepl("P[0-9]{3}", unlist(lapply(list.files(DIRS$tables, full.names = TRUE), readLines)))))
})
passed("500 fake draws give the tables, figures, prefix and rerun checks and the WP5 file")

# ---- local records against Round 3 --------------------------------------------------
done <- (0:r4$prefix_draws)[file.exists(r3_draw_path(file.path(R4_ROOT, "draws"), 0:r4$prefix_draws)) &
                              file.exists(r3_draw_path(R3_DRAWS, 0:r4$prefix_draws))]
if (identical(Sys.getenv("R3_SKIP_LOCAL"), "1") || !length(done) || !file.exists(file.path(R4_ROOT, "key.rds"))) {
  message("skipped: comparison with stored Round 3 records (none available or R3_SKIP_LOCAL=1)")
} else {
  frozen <- readRDS(file.path(R4_ROOT, "key.rds"))
  mine <- r4_read_records(file.path(R4_ROOT, "draws"), done, frozen, all_streams)
  check <- r4_prefix_check(mine, done, frozen, R3_DRAWS)
  stopifnot(r4_comparison_passes(check, r4$prefix_tolerance), all(check$same_rng_stream, check$same_inputs),
            identical(frozen$sources, tools::md5sum(r4_sources)))
  message(sprintf("%d local draws compared with Round 3: largest |diff| lp %.3g, metrics %.3g",
                  nrow(check), max(check$lp_max_abs_diff), max(check$metrics_max_abs_diff)))
  passed("local records reproduce Round 3")
}
message("All r4 refit tests passed.")
