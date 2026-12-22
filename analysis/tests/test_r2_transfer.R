source("analysis/00_config.R")
source("analysis/functions/r2_transfer.R")
stopifnot(Sys.setlocale("LC_ALL", "C") == "C")

hits <- data.frame(key = c("key-a", "key-a", "key-b", "key-b", "key-c", "key-d"),
                   symbol = c("A", "A", "A", "B", "B", "A"))
map <- transfer_annotation(paste0("p", 1:5),
                           c("key-a", "key-b", "key-c", "key-d", "missing"), hits, "fixture")
stopifnot(identical(map$mapping_status, c("unique", "ambiguous", "unique", "unique", "unmapped")),
          is.na(map$symbol[2L]), map$candidate_symbols[2L] == "A|B")
expr <- matrix(c(1, 99, 4, 7, 80, 3, 99, 9, NA, 80, 8, NA, 3, 6, NA),
               nrow = 5, dimnames = list(map$measurement, c("first", "missing", "third")))
universe <- c("A", "B")
mapping_summary <- transfer_mapping_summary(map, universe, "fixture-version")
stopifnot(identical(mapping_summary, data.frame(
  platform = "fixture", org_hs_eg_db_version = "fixture-version", n_measurements = 5L,
  n_unique_measurements = 3L, n_ambiguous = 1L, n_unmapped = 1L, n_unique_symbols = 2L,
  n_shared_measurements = 3L, n_shared_symbols = 2L, n_required_shared_symbols = transfer_min_shared
)))
ranked <- transfer_rank(expr, map, universe)
stopifnot(identical(unname(ranked$values[, "first"]), c(0.5, 0.5)),
          identical(unname(ranked$values[, "third"]), c(0.75, 0.25)),
          identical(unname(ranked$valid), c(TRUE, FALSE, TRUE)),
          identical(ranked$tied, c(2L, NA_integer_, 0L)),
          identical(transfer_rank(expr[, "third", drop = FALSE], map, universe)$values,
                    ranked$values[, "third", drop = FALSE]))
stopifnot(!transfer_ids_valid(c("a", "a")), !transfer_ids_valid(c("a", "")),
          !transfer_ids_valid(c("a", NA_character_)))

spec <- list(terms = transfer_clinical_terms, panel = "A", universe = universe,
             center = c(A = 0.5), scale = c(A = 0.25), grade_support = 0:1, t_support = 0:1,
             clinical = c(age = 0.02, grade_high = 0.8, t_high = 1),
             augmented = c(age = 0.01, grade_high = 0.6, t_high = 0.9, "rank:A" = 0.4))
clinical <- data.frame(sample = c("third", "first", "missing", "absent"),
                       age = c(65, 42, 61, 57), grade_high = c(0, 1, 1, 0), t_high = c(1, 0, 0, 1))
scored <- transfer_score(spec, clinical, ranked$values)
stopifnot(identical(scored$scores$sample, c("third", "first")),
          identical(scored$present, c(TRUE, TRUE, TRUE, FALSE)),
          identical(scored$mapped, c(TRUE, TRUE, FALSE, FALSE)),
          isTRUE(all.equal(scored$scores$augmented_lp[1L], 0.65 + 0.9 + 0.4)))
isolated <- transfer_score(spec, clinical[1L, ], ranked$values[, "third", drop = FALSE])
stopifnot(identical(isolated$scores, scored$scores[1L, ]))
perturbed <- ranked$values[, 3:1]
perturbed[, "first"] <- 0.99
reversed <- transfer_score(spec, clinical[4:1, ], perturbed)$scores
stopifnot(identical(reversed$clinical_lp[reversed$sample == "third"], isolated$scores$clinical_lp),
          identical(reversed$augmented_lp[reversed$sample == "third"], isolated$scores$augmented_lp))
clinical$age[2L] <- NA_real_
clinical$t_high[1L] <- 2
stopifnot(nrow(transfer_score(spec, clinical, ranked$values)$scores) == 0L)
wrong_universe <- try(transfer_score(spec, clinical, ranked$values["A", , drop = FALSE]), silent = TRUE)
stopifnot(inherits(wrong_universe, "try-error"))

labels <- data.frame(sample = c("first", "third", "missing"), os_time = c(2, 1, 3), os_event = c(0, 1, 1))
joined <- transfer_join_labels(scored$scores, labels)
changed <- labels[3:1, ]
changed$os_time <- 4:6
changed$os_event <- c(0, 0, 1)
stopifnot(identical(joined[, names(scored$scores)], scored$scores),
          identical(transfer_join_labels(scored$scores, changed)[, names(scored$scores)], scored$scores),
          identical(joined$os_time, c(1, 2)))
labels$os_time[1L] <- 0
stopifnot(identical(transfer_join_labels(scored$scores, labels)$sample, "third"))

stopifnot(identical(transfer_concordance(1:3, c(1, 0, 0), c(2, 2, 1)),
                    c(credit = 1.5, pairs = 2)),
          identical(transfer_concordance(c(1, 1, 2), c(1, 1, 0), c(2, 1, 0)),
                    c(credit = 2, pairs = 2)),
          identical(transfer_concordance(c(1, 1), c(1, 0), c(2, 1)),
                    c(credit = 1, pairs = 1)))
boot_data <- data.frame(os_time = 1:10, os_event = rep(1:0, 5), clinical_lp = 10:1,
                        augmented_lp = 10:1)
boot <- transfer_metrics(boot_data, draws = 50L)
stopifnot(identical(boot, transfer_metrics(boot_data, draws = 50L)),
          boot$estimate[3L] == 0, boot$lower[3L] == 0, boot$upper[3L] == 0,
          all(boot$comparable_pairs == 25), all(boot$valid_draws > 0))

set.seed(703)
n <- 360L
train <- data.frame(sample = paste0("s", seq_len(n)), patient = paste0("p", seq_len(n)),
                    age = runif(n, 35, 85), grade_high = sample(0:1, n, replace = TRUE),
                    t_high = sample(0:1, n, replace = TRUE),
                    os_time = sample(1:180, n, replace = TRUE), os_event = rep(0:1, n / 2L))
wide_ranks <- matrix(runif(240 * n), 240L, dimnames = list(sprintf("gene%03d", 1:240), train$sample))
wide_ranks[1:2, ] <- 0.5
panel <- transfer_preprocess(train, wide_ranks, seq_len(n))$panel
stopifnot(length(panel) == transfer_panel_size, !any(rownames(wide_ranks)[1:2] %in% panel))
train_ranks <- wide_ranks[1:24, , drop = FALSE]
fit <- transfer_fit(train, train_ranks)
stopifnot(setequal(fit$panel, rownames(train_ranks)[-(1:2)]),
          fit$lambda %in% transfer_grid, identical(fit, transfer_fit(train, train_ranks)))
fit_summary <- transfer_fit_summary(fit)
blocked_summary <- transfer_fit_summary()
stopifnot(identical(names(fit_summary), c(
  "status", "n_clinical_terms", "panel_size", "panel_size_limit", "selected_lambda",
  "lambda_grid_size", "lambda_min", "lambda_max", "tuning_folds", "tuning_comparable_pairs",
  "tuning_selected_c", "tuning_best_grid_points", "seed"
)), identical(names(blocked_summary), names(fit_summary)),
          nrow(fit_summary) == 1L, all(vapply(fit_summary[-1L], is.numeric, logical(1))),
          fit_summary$status == "trained", fit_summary$panel_size == length(fit$panel),
          fit_summary$selected_lambda == fit$lambda, fit_summary$tuning_folds == 3L,
          fit_summary$tuning_comparable_pairs > 0,
          fit_summary$tuning_selected_c >= 0, fit_summary$tuning_selected_c <= 1,
          blocked_summary$status == "blocked_mapping", is.na(blocked_summary$selected_lambda))
fit_with_other_weights <- fit
fit_with_other_weights$clinical[] <- 9000
fit_with_other_weights$augmented[] <- -9000
fit_with_other_weights$center[] <- 1000
fit_with_other_weights$scale[] <- 500
fit_with_other_weights$panel[] <- "private_panel_id"
stopifnot(identical(transfer_fit_summary(fit_with_other_weights), fit_summary))
fit$universe <- rownames(train_ranks)
lock_scores <- transfer_score(fit, train[, c("sample", transfer_clinical_terms)], train_ranks)$scores
stopifnot(all(is.finite(lock_scores$clinical_lp)), all(is.finite(lock_scores$augmented_lp)))

inner <- seq_len(n - 8L)
outer_only <- train_ranks
outer_only[, -inner] <- -400
stopifnot(identical(transfer_preprocess(train, train_ranks, inner),
                    transfer_preprocess(train, outer_only, inner)))
with_repeats <- c(seq_len(n), 1:12)
folds <- transfer_group_folds(train$patient[with_repeats], train$os_event[with_repeats])
stopifnot(identical(folds[seq_len(12L)], tail(folds, 12L)))
message("Package B transfer tests passed.")
