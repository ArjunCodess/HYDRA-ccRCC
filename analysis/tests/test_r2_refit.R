# Tests for the reduced refit. The last section needs the local TCGA inputs and
# uses the stored benchmark only to check cohort identity and outcomes.
source("analysis/00_config.R")
source("analysis/functions/io.R")
source("analysis/functions/tcga_metadata.R")
source("analysis/functions/patient_samples.R")
source("analysis/functions/r2_refit.R")
suppressPackageStartupMessages({
  library(survival)
  library(glmnet)
})

near <- function(a, b, tolerance = 1e-8) {
  length(a) == length(b) && all(is.finite(a), is.finite(b)) && max(abs(a - b)) < tolerance
}
fails <- function(expression, pattern) {
  message <- tryCatch({
    force(expression)
    NA_character_
  }, error = conditionMessage)
  !is.na(message) && grepl(pattern, message)
}
passed <- function(name) message("ok: ", name)

spec <- r2_spec()
stopifnot(length(spec$lambda) == 12L, near(range(spec$lambda), c(0.001, 10)),
          !is.unsorted(rev(spec$lambda)), spec$seed == 2026122101L)
small <- spec
small$max_genes <- 40L
small$lambda <- 10^seq(1, -1, length.out = 4L)

synthetic <- function(n, n_genes, seed) {
  set.seed(seed)
  signal <- rnorm(n)
  patients <- data.frame(
    patient_barcode = sprintf("P%03d", seq_len(n)),
    age = runif(n, 35, 85),
    sex = factor(sample(spec$levels$sex, n, TRUE), spec$levels$sex),
    stage = factor(sample(spec$levels$stage, n, TRUE), spec$levels$stage),
    grade = factor(sample(spec$levels$grade, n, TRUE), spec$levels$grade)
  )
  death <- rexp(n, exp(0.6 * signal + 0.03 * (patients$age - 60))) * 1500
  censor <- runif(n, 400, 3000)
  # Coarse times force ties between different patients as well as copies.
  patients$os_time <- pmax(50, ceiling(pmin(death, censor) / 50) * 50)
  patients$os_event <- as.integer(death <= censor)
  loading <- c(rep(1, 10), rep(0, n_genes - 10))
  mean_count <- exp(rep(runif(n_genes, 1, 6), n) + rep(loading, n) * rep(signal, each = n_genes) * 0.5)
  counts <- matrix(rnbinom(n * n_genes, mu = mean_count, size = 5), n_genes,
                   dimnames = list(sprintf("ENSG%05d.1", seq_len(n_genes)), patients$patient_barcode))
  list(patients = patients, counts = counts)
}
raw <- synthetic(120L, 150L, 7L)
cohort <- r2_make_cohort(raw$patients, raw$counts, small)
time <- raw$patients$os_time
event <- raw$patients$os_event

# Streams and patient containment -------------------------------------------------
streams <- r2_draw_streams(spec$seed, 5L)
stopifnot(identical(streams[1:3], r2_draw_streams(spec$seed, 3L)),
          !anyDuplicated(vapply(streams, paste, character(1), collapse = " ")))
set.seed(3)
before <- .Random.seed
invisible(r2_draw_streams(1L, 2L))
stopifnot(identical(before, .Random.seed), identical(RNGkind()[1], "Mersenne-Twister"))
for (stream in streams) {
  sampled <- r2_draw_sample(stream, event, 3L)
  rows <- sampled$rows
  stopifnot(length(rows) == 120L, anyDuplicated(rows) > 0L,
            all(tapply(sampled$folds, rows, function(f) length(unique(f))) == 1L),
            setequal(unique(sampled$folds), 1:3),
            !any(sampled$oob %in% rows), !anyDuplicated(sampled$oob),
            setequal(c(rows, sampled$oob), 1:120))
  spread <- tapply(event[rows], sampled$folds, sum)
  largest <- max(table(rows[event[rows] == 1]))
  stopifnot(max(spread) - min(spread) <= largest)
}
RNGkind("Mersenne-Twister")
touched <- cohort
touched$log_cpm[3, 4] <- touched$log_cpm[3, 4] + 1e-12
stopifnot(identical(r2_cohort_digest(cohort), r2_cohort_digest(r2_make_cohort(raw$patients, raw$counts, small))),
          sum(r2_cohort_digest(cohort) != r2_cohort_digest(touched)) == 1L)
passed("streams, duplicate containment, OOB partition, event balance")

# Training-only gene filter, ranking and scaling -----------------------------------
rows <- sort(c(1:70, 1:30, 5L, 5L))
prep <- r2_fit_preprocess(cohort, rows, small)
log_cpm <- log2(1 + sweep(raw$counts, 2, colSums(raw$counts), "/") * 1e6)
pass <- rowMeans(raw$counts[, rows] >= 10) >= 0.10
variance <- apply(log_cpm[, rows], 1, var)
expected <- names(sort(-variance[pass], method = "radix"))[1:40]
design <- r2_apply_preprocess(prep, cohort, rows)
stopifnot(identical(prep$genes, expected), prep$genes_passing == sum(pass),
          near(colMeans(design$genes), rep(0, 40)), near(apply(design$genes, 2, sd), rep(1, 40)),
          near(design$genes, scale(t(log_cpm[expected, rows]))))

changed <- raw
held <- setdiff(1:120, rows)
changed$counts[, held] <- changed$counts[, held] * 50L + 1000L
changed$patients$age[held] <- 20
changed_cohort <- r2_make_cohort(changed$patients, changed$counts, small)
stopifnot(identical(prep, r2_fit_preprocess(changed_cohort, rows, small)))

edge <- matrix(500L, 6, 20, dimnames = list(paste0("G", 6:1), raw$patients$patient_barcode[1:20]))
edge["G6", ] <- 0L
edge["G6", 1:2] <- c(10L, 10L)   # exactly 10% of the training rows
edge["G5", ] <- 0L
edge["G5", 1] <- 10L             # below 10%
edge["G4", 15:20] <- 9000L       # varies in held-out patients only
edge["G3", ] <- edge["G2", ] <- rep(c(100L, 900L), 10)  # identical, so tied variance
edge_cohort <- r2_make_cohort(raw$patients[1:20, ], edge, small)
edge_spec <- small
edge_spec$max_genes <- 2L
edge_prep <- r2_fit_preprocess(edge_cohort, 1:20, edge_spec)
stopifnot(edge_prep$genes_passing == 5L)
flat <- edge
flat["G1", ] <- 100000L - colSums(flat[-6, ])  # equal libraries, so tied genes stay tied
flat_prep <- r2_fit_preprocess(r2_make_cohort(raw$patients[1:20, ], flat, small), 1:14, small)
stopifnot(!"G5" %in% flat_prep$genes, !"G4" %in% flat_prep$genes,
          which(flat_prep$genes == "G2") + 1L == which(flat_prep$genes == "G3"))
passed("training-only gene filter, ranking, tie break and scaling")

# Clinical design --------------------------------------------------------------------
no_stage2 <- which(raw$patients$stage != "Stage II")
no_reference <- which(raw$patients$stage != "Stage I")
a <- r2_fit_preprocess(cohort, no_stage2, small)
b <- r2_fit_preprocess(cohort, no_reference, small)
stopifnot(identical(a$absent_levels, "stage=Stage II"), identical(a$dropped_columns, "stageStage II"),
          identical(b$absent_levels, "stage=Stage I"), identical(b$dropped_columns, "stageStage IV"),
          identical(r2_fit_preprocess(cohort, 1:120, small)$clinical_columns,
                    c("age", "sexmale", "stageStage II", "stageStage III", "stageStage IV", "gradeLow grade")))
applied <- r2_apply_preprocess(a, cohort, 1:120)$clinical
stopifnot(identical(colnames(applied), a$clinical_columns),
          all(applied[raw$patients$stage == "Stage II", c("stageStage III", "stageStage IV")] == 0),
          near(applied[no_stage2, "age"], as.numeric(scale(raw$patients$age[no_stage2]))))
table_in <- data.frame(submitter_id = c("A", "B", "C"), os_time = 1:3, os_event = 0:2,
                       age_at_diagnosis = c("3652.5", "x", "7305"), gender = c("male", "female", NA),
                       ajcc_pathologic_stage = c("Stage IIIA", "Stage I", NA), tumor_grade = c("G2", "G4", "GX"))
coded <- suppressWarnings(r2_clinical(table_in, spec$levels))
stopifnot(identical(coded$age, c(10, NA, 20)), identical(as.character(coded$stage), c("Stage III", "Stage I", NA)),
          identical(as.character(coded$grade), c("Low grade", "High grade", NA)))
table_in$gender[1] <- "MALE"
stopifnot(fails(suppressWarnings(r2_clinical(table_in, spec$levels)), "Unexpected level in sex"))
passed("clinical design with absent, reference and aliased levels")

# Levels without a training death fail by name, before any solver runs ----------------
stage2 <- which(raw$patients$stage == "Stage II")
quiet <- raw$patients
quiet$os_event[stage2] <- 0L
stopifnot(isTRUE(r2_check_levels(raw$patients, 1:120, spec$levels, "final fit")),
          fails(r2_check_levels(quiet, 1:120, spec$levels, "final fit"),
                sprintf("^level_without_death in the final fit: stage=Stage II \\(%d distinct patients\\)$",
                        length(stage2))),
          fails(r2_check_levels(raw$patients, no_stage2, spec$levels, "final fit"),
                "stage=Stage II \\(0 distinct patients\\)$"))
# The reference level is checked like any other, and every problem is named.
reference_quiet <- quiet
reference_quiet$os_event[raw$patients$stage == "Stage I" | raw$patients$sex == "female"] <- 0L
stopifnot(fails(r2_check_levels(reference_quiet, 1:120, spec$levels, "final fit"),
                "sex=female \\([0-9]+ distinct patients\\); stage=Stage I \\(.*; stage=Stage II \\("))
# Copies count once: one dead patient drawn three times keeps the level estimable,
# and four copies of one censored patient are reported as one patient.
revived <- quiet
revived$os_event[stage2[1]] <- 1L
others <- setdiff(1:120, stage2)
stopifnot(isTRUE(r2_check_levels(revived, c(others, rep(stage2[1], 3)), spec$levels, "final fit")),
          fails(r2_check_levels(quiet, c(others, rep(stage2[2], 4)), spec$levels, "final fit"),
                "stage=Stage II \\(1 distinct patients\\)$"))

# One inner training set without a Stage II death, as in draw 109 of the full run.
sampled <- r2_draw_sample(r2_draw_streams(spec$seed, 2L)[[2]], event, 3L)
fold_of <- sampled$folds[match(seq_len(120), sampled$rows)]
held_two <- raw$patients
held_two$os_event[raw$patients$stage == "Stage II" & !fold_of %in% 2L] <- 0L
stopifnot(sum(held_two$os_event[intersect(stage2, sampled$rows)]) > 0L)
held_two_cohort <- cohort
held_two_cohort$patients <- held_two
stopifnot(fails(r2_fit_draw(held_two_cohort, sampled$rows, sampled$folds, small),
                "^level_without_death in the inner fit holding out fold 2: stage=Stage II \\("))
# Without the check the solver would accept this fit: the gradient vanishes as the
# Stage II coefficient runs off, so divergence cannot be relied on to flag it.
train <- sampled$rows[sampled$folds != 2]
unchecked <- r2_fit_ridge(r2_apply_preprocess(r2_fit_preprocess(held_two_cohort, train, small),
                                              held_two_cohort, train),
                          time[train], held_two$os_event[train], small$lambda, small)
stopifnot(unchecked$kkt < spec$kkt_tolerance, all(unchecked$clinical[3, ] < -15))
quiet_cohort <- cohort
quiet_cohort$patients <- quiet
row <- r2_run_draw(quiet_cohort, 1L, r2_draw_streams(spec$seed, 1L)[[1]], small)
stopifnot(row$status == "failed", is.na(row$delta_c), is.na(row$lambda),
          grepl("^level_without_death in the inner fit holding out fold 1: stage=Stage II", row$reason))
passed("absent levels and levels without deaths fail by name, reference included")

# Efron likelihood with duplicate rows ------------------------------------------------
rows <- r2_draw_sample(streams[[1]], event, 3L)$rows
prep <- r2_fit_preprocess(cohort, rows, small)
design <- r2_apply_preprocess(prep, cohort, rows)
efron <- r2_efron_rows(time[rows], event[rows])
outcome <- Surv(time[rows], event[rows])
stopifnot(nrow(efron$weights) == sum(event[rows]), anyDuplicated(time[rows][event[rows] == 1]) > 0L)
newton <- r2_newton_cox(design$clinical, event[rows], efron, 0, rep(0, 6), numeric(6), small)
reference <- coxph(outcome ~ design$clinical, ties = "efron", control = coxph.control(eps = 1e-11, iter.max = 50))
breslow <- coxph(outcome ~ design$clinical, ties = "breslow")
stopifnot(near(newton$b, coef(reference), 1e-6),
          near(r2_fit_clinical(design, time[rows], event[rows])$coefficients, coef(reference), 1e-6),
          !near(newton$b, coef(breslow), 1e-3))

lambda <- 0.3
fit <- r2_fit_ridge(design, time[rows], event[rows], lambda, small)
few <- list(clinical = design$clinical, genes = design$genes[, 1:8])
few_fit <- r2_fit_ridge(few, time[rows], event[rows], lambda, small)
theta <- lambda * length(rows)
penalized <- coxph(outcome ~ few$clinical + ridge(few$genes, theta = theta, scale = FALSE),
                   ties = "efron", control = coxph.control(eps = 1e-11, iter.max = 50))
stopifnot(near(c(few_fit$clinical, few_fit$genes), coef(penalized), 1e-6))

# glmnet rescales penalty factors to sum to the column count, so undo that.
x <- cbind(design$clinical, design$genes)
penalty <- rep(c(0, 1), c(6, 40))
grid <- c(3, 1, lambda)
elastic <- glmnet(x, outcome, family = "cox", alpha = 0, standardize = FALSE, penalty.factor = penalty,
                  lambda = grid * sum(penalty) / length(penalty), cox.ties = "efron",
                  control = list(thresh = 1e-12, maxit = 1e6))
stopifnot(near(c(fit$clinical, fit$genes), as.numeric(coef(elastic)[, 3]), 1e-4))

# The rotated solution satisfies the optimality conditions in the original genes.
lp <- drop(r2_ridge_lp(fit, design))
martingale <- residuals(coxph(outcome ~ offset(lp), ties = "efron"), type = "martingale")
score <- drop(crossprod(x, martingale)) / length(rows) - lambda * penalty * c(fit$clinical, fit$genes)
stopifnot(max(abs(score)) < 1e-7, fit$kkt < spec$kkt_tolerance)

# More genes than patients, as in the real design.
wide <- list(clinical = design$clinical,
             genes = scale(matrix(rnorm(120 * 300), 120)[match(rows, unique(rows)), ]))
wide_fit <- r2_fit_ridge(wide, time[rows], event[rows], c(1, 0.01), small)
stopifnot(all(is.finite(wide_fit$genes)), wide_fit$kkt < spec$kkt_tolerance)
stopifnot(fails(r2_fit_ridge(few, time[rows], event[rows], c(0.1, 1), small), "decreasing"))
passed("Efron ridge agrees with survival and glmnet under tied duplicates")

# Baseline and absolute risk ------------------------------------------------------------
reference_lp <- drop(design$clinical %*% coef(reference))
hazard <- basehaz(reference, centered = FALSE)
stopifnot(near(r2_efron_cumhaz(time[rows], event[rows], reference_lp, 1095),
               tail(hazard$hazard[hazard$time <= 1095], 1), 1e-9))
stopifnot(near(r2_efron_cumhaz(time[rows], event[rows], reference_lp + 2, 1095) * exp(2),
               r2_efron_cumhaz(time[rows], event[rows], reference_lp, 1095)))
stopifnot(near(r2_efron_cumhaz(c(1, 2, 2, 3), c(1, 1, 1, 0), rep(0, 4), 2), 1 / 4 + 1 / 3 + 1 / 2))
stopifnot(r2_efron_cumhaz(c(5, 6), c(1, 0), c(0, 0), 4) == 0)
passed("Efron baseline hazard and three-year risk")

# Pair counts and IPCW Brier ----------------------------------------------------------------
stopifnot(identical(unname(r2_pairs(c(1, 2, 2, 3), c(1, 1, 0, 0), c(3, 1, 1, 2))), c(3.5, 5)))
ipcw <- r2_ipcw(c(1, 2, 3, 3, 4, 5), c(1, 0, 1, 0, 0, 1), 3)
stopifnot(identical(ipcw$target, c(1L, 0L, 1L, 0L, 0L, 0L)),
          near(ipcw$weight, c(1, 0, 5 / 4, 0, 5 / 3, 5 / 3)), near(ipcw$censor_survival, 3 / 5),
          near(r2_brier(ipcw, rep(0.5, 6)), (1 + 5 / 4 + 10 / 3) / 24), ipcw$supported)
empty <- r2_ipcw(c(1, 2), c(1, 0), 3)
stopifnot(!empty$supported, is.na(r2_brier(empty, c(0.2, 0.2))),
          !r2_ipcw(c(1, 2, 2), c(1, 1, 0), 3)$supported)
passed("pair counts and horizon conventions")

# Nothing learned from a draw depends on held-out patients -----------------------------------------
sampled <- r2_draw_sample(streams[[2]], event, 3L)
fit <- r2_fit_draw(cohort, sampled$rows, sampled$folds, small)
altered <- raw
altered$counts[, sampled$oob] <- altered$counts[sample(150), sampled$oob] * 7L
altered$patients$os_time[sampled$oob] <- rev(altered$patients$os_time[sampled$oob]) + 9
altered$patients$os_event[sampled$oob] <- 1L - altered$patients$os_event[sampled$oob]
altered$patients$stage[sampled$oob] <- "Stage IV"
altered_cohort <- r2_make_cohort(altered$patients, altered$counts, small)
stopifnot(identical(fit, r2_fit_draw(altered_cohort, sampled$rows, sampled$folds, small)))
risk <- r2_predict_draw(fit, cohort, sampled$oob)
stopifnot(!isTRUE(all.equal(risk, r2_predict_draw(fit, altered_cohort, sampled$oob))),
          near(unlist(r2_predict_draw(fit, cohort, sampled$oob[4])), unlist(risk[4, ])),
          all(risk$clinical_risk > 0 & risk$clinical_risk < 1, risk$ridge_risk > 0 & risk$ridge_risk < 1))
stopifnot(fails(r2_fit_draw(cohort, c(1L, 1L, sampled$rows), c(1L, 2L, sampled$folds), small),
                "crosses the inner folds"))

# The whole row, recomputed by hand, and a reordered cohort leaves patients aligned.
row <- r2_run_draw(cohort, 2L, streams[[2]], small)
oob <- sampled$oob
harrell <- function(lp) concordance(Surv(time[oob], event[oob]) ~ lp, reverse = TRUE)$concordance
stopifnot(row$status == "ok", row$oob_n == length(oob), row$train_unique + row$oob_n == 120L,
          near(row$delta_c, harrell(risk$ridge_lp) - harrell(risk$clinical_lp)),
          row$lambda == small$lambda[which.max(fit$inner_c)])
shuffle <- sample(120)
shuffled <- r2_make_cohort(raw$patients[shuffle, ], raw$counts[, shuffle], small)
position <- order(shuffle)
moved <- r2_fit_draw(shuffled, position[sampled$rows], sampled$folds, small)
stopifnot(near(as.matrix(r2_predict_draw(moved, shuffled, position[oob])), as.matrix(risk), 1e-6))
passed("fits ignore held-out data; patients and outcomes stay aligned")

# Failures are recorded, not replaced --------------------------------------------------------------
broken <- cohort
broken$patients$os_event <- 0L
row <- r2_run_draw(broken, 1L, streams[[1]], small)
stopifnot(row$status == "failed", nzchar(row$reason), is.na(row$delta_c), row$draw == 1L)
short <- cohort
short$patients$os_time <- pmin(short$patients$os_time, 900)
row <- r2_run_draw(short, 1L, streams[[1]], small)
stopifnot(row$status == "brier_unsupported", is.finite(row$delta_c), is.na(row$delta_brier3))
draws <- data.frame(matrix(1, 100, 18))
names(draws) <- c("delta_c", "delta_brier3", "clinical_c", "ridge_c", "clinical_brier3", "ridge_brier3",
                  "train_unique", "train_unique_events", "oob_n", "oob_events", "oob_events_by_horizon",
                  "oob_pairs", "oob_censor_survival", "oob_max_weight", "genes_passing_filter",
                  "genes_retained", "lambda", "max_kkt")
draws$delta_c <- c(rep(NA, 5), seq_len(95))
draws$delta_brier3 <- c(rep(NA, 6), seq_len(94))
table_out <- r2_summarize(draws, spec)
stopifnot(identical(table_out$valid_draws[1:2], c(95L, 94L)), identical(table_out$interval_reported[1:2], c(1L, 0L)),
          near(table_out$percentile_2_5[1], unname(quantile(1:95, 0.025))), is.na(table_out$percentile_2_5[2]),
          all(table_out$planned_draws == 100L))
passed("failed and unsupported draws, 95% denominator rule")

# Checkpoints --------------------------------------------------------------------------------------
directory <- tempfile("r2-refit-")
fitted <- integer()
count_run <- function(cohort, draw, stream, spec) {
  fitted <<- c(fitted, draw)
  r2_run_draw(cohort, draw, stream, spec)
}
go <- function(key) {
  fitted <<- integer()
  r2_run_draws(cohort, streams[1:3], small, key, directory, run = count_run)
}
rows_of <- function(records) do.call(rbind, lapply(records, `[[`, "row"))
first <- rows_of(go(list(version = 1)))
stopifnot(identical(fitted, 1:3), identical(rows_of(go(list(version = 1))), first), length(fitted) == 0L)
unlink(file.path(directory, "draw_002.rds"))
stopifnot(identical(rows_of(go(list(version = 1))), first), identical(fitted, 2L))
writeLines("truncated", file.path(directory, "draw_003.rds"))
stopifnot(identical(rows_of(suppressWarnings(go(list(version = 1)))), first), identical(fitted, 3L))
stopifnot(identical(rows_of(go(list(version = 2))), first), identical(fitted, 1:3),
          !length(list.files(directory, pattern = "tmp$")))
unlink(directory, recursive = TRUE)
passed("resume, deleted, damaged and stale draw records")

# Input hashes compare without regard to case, and a mismatch names only that file ----------------------
hashed <- c(tempfile(fileext = ".txt"), tempfile(fileext = ".txt"))
writeLines("first", hashed[1])
writeLines("second", hashed[2])
listed <- tempfile(fileext = ".csv")
sums <- toupper(unname(tools::md5sum(hashed)))
utils::write.csv(data.frame(path = hashed, md5 = sums), listed, row.names = FALSE)
stopifnot(identical(unname(r2_check_inputs(hashed, listed)), tolower(sums)))
utils::write.csv(data.frame(path = hashed, md5 = c(sums[1], strrep("0", 32))), listed, row.names = FALSE)
reported <- tryCatch(r2_check_inputs(hashed, listed), error = conditionMessage)
stopifnot(identical(reported, paste0("Input hash differs from the manifest: ", hashed[2])))
unlink(c(hashed, listed))
passed("case-insensitive input hashes and the mismatch message")

# Horizon weighting against the committed benchmark audit ---------------------------------------------
predictions <- read.csv(file.path(DIRS$tables, "nested_benchmark_predictions.csv"))
audit <- read.csv(file.path(DIRS$tables, "risk_audit.csv"))
for (strategy in c("clinical", "ridge_eligible")) {
  saved <- predictions[predictions$repeat_id == 1 & predictions$strategy == strategy, ]
  stored <- audit[audit$repeat_id == 1 & audit$strategy == strategy & audit$risk_group == "all" &
                    audit$weight_cap == "none", ]
  stopifnot(near(r2_brier(r2_ipcw(saved$os_time, saved$os_event, 1095), saved$risk3), stored$brier, 1e-12))
}
passed("Brier convention matches risk_audit.csv")

# Real cohort ----------------------------------------------------------------------------------------
manifest <- file.path(DIRS$tables, "input_manifest.csv")
paths <- c(FILES$tcga_se, FILES$tcga_clinical)
if (!all(file.exists(paths))) {
  message("SKIPPED: local TCGA inputs are absent, so the real cohort was not checked.")
} else {
  r2_check_inputs(paths, manifest)
  forged <- tempfile(fileext = ".csv")
  writeLines(sub("61ad4dff", "00000000", readLines(manifest)), forged)
  stopifnot(fails(r2_check_inputs(FILES$tcga_clinical, forged), "hash differs"),
            fails(r2_check_inputs("README.md", manifest), "missing from the manifest"))
  # A damaged checksum trailer must stop the load rather than warn.
  damaged <- tempfile(fileext = ".rds")
  saveRDS(seq_len(1e4), damaged)
  bytes <- readBin(damaged, "raw", file.size(damaged))
  bytes[length(bytes) - 6L] <- xor(bytes[length(bytes) - 6L], as.raw(255))
  writeBin(bytes, damaged)
  stopifnot(fails(r2_load_cohort(damaged, FILES$tcga_clinical, spec), "raised a warning|error reading"))
  unlink(c(damaged, forged))
  real <- r2_load_cohort(FILES$tcga_se, FILES$tcga_clinical, spec)
  oracle <- unique(predictions[c("patient_barcode", "os_time", "os_event")])
  oracle <- oracle[order(oracle$patient_barcode, method = "radix"), ]
  stopifnot(nrow(oracle) == 517L, identical(real$patients$patient_barcode, oracle$patient_barcode),
            all(real$patients$os_time == oracle$os_time), all(real$patients$os_event == oracle$os_event),
            identical(colnames(real$log_cpm), oracle$patient_barcode),
            identical(substr(real$patients$sample_barcode, 14, 15), rep("01", 517)))
  passed("517 benchmark patients, outcomes and primary tumors")
}
message("All reduced-refit tests passed.")
