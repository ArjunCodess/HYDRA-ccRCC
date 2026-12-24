# Round 4 WP1, part (b): training-only random panels and all-QC ridge on the 50 stage-31 folds.
# Resumable. Several workers may run at once; a task is claimed by creating its lock directory.
#   Rscript analysis/r4/nulls/panels.R --pilot
#   Rscript analysis/r4/nulls/panels.R [--wall-seconds 6900]     (worker)
#   Rscript analysis/r4/nulls/panels.R --aggregate
#   Rscript analysis/r4/nulls/panels.R --remaining
# Environment for workers: LC_ALL=C, OMP_NUM_THREADS=1, OPENBLAS_NUM_THREADS=1.

invisible(compiler::enableJIT(0L))
invisible(Sys.setlocale("LC_ALL", "C"))
source("analysis/r4/nulls/data.R")

r4n_panel_dir <- file.path(r4n_tmp, "panels")
r4n_chunk <- 10L
r4n_cpu_now <- function() sum(proc.time()[c("user.self", "sys.self")])

# Keyed on the code of the functions that shape a fit (not whole files) and on the input files.
r4n_panel_spec <- function() {
  code <- c("r4n_panel_seed", "r4n_fold_expression", "r4n_panel_universe", "r4n_panel", "r4n_ridge",
            "r4n_patients", "r4n_load_counts", "r4n_outer_fold", "fit_ridge_cox", "frozen_size_factors",
            "event_stratified_folds", "with_random_seed", "select_tcga_patient_samples")
  text <- tempfile()
  on.exit(unlink(text))
  writeLines(unlist(lapply(code, function(f) c(f, deparse(get(f), control = NULL)))), text)
  inputs <- c(FILES$tcga_se, FILES$tcga_clinical, r4n_table("nested_benchmark_folds.csv"))
  list(code_md5 = unname(tools::md5sum(text)), input_md5 = unname(tools::md5sum(inputs)),
       seed = r4n_seed, draws = r4n_panel_draws)
}

r4n_tasks <- function() {
  folds <- expand.grid(fold = 1:5, repeat_id = 1:10)
  allqc <- data.frame(name = sprintf("allqc_r%02d_f%d", folds$repeat_id, folds$fold),
                      kind = "allqc", repeat_id = folds$repeat_id, fold = folds$fold, chunk = 0L)
  chunks <- seq_len(ceiling(r4n_panel_draws / r4n_chunk))
  random <- do.call(rbind, lapply(chunks, function(k) {
    data.frame(name = sprintf("random_c%02d_r%02d_f%d", k, folds$repeat_id, folds$fold),
               kind = "random", repeat_id = folds$repeat_id, fold = folds$fold, chunk = k)
  }))
  rbind(allqc, random)
}

r4n_task_draws <- function(task) {
  if (task$kind == "allqc") return(0L)
  draws <- (task$chunk - 1L) * r4n_chunk + seq_len(r4n_chunk)
  draws[draws <= r4n_panel_draws]
}

r4n_checkpoint <- function(name) file.path(r4n_panel_dir, paste0(name, ".rds"))

r4n_read_checkpoint <- function(name, spec) {
  path <- r4n_checkpoint(name)
  if (!file.exists(path)) return(list(spec = spec, fits = list()))
  saved <- readRDS(path)
  if (!identical(saved$spec, spec)) stop("Checkpoint ", name, " was written under another specification.")
  saved
}

r4n_cpu_total <- function() {
  files <- list.files(file.path(r4n_panel_dir, "cpu"), full.names = TRUE)
  sum(vapply(files, function(f) as.numeric(readLines(f, n = 1L, warn = FALSE)[1]), numeric(1)), 0, na.rm = TRUE)
}

r4n_stored_predictions <- function() r4n_read("nested_benchmark_predictions.csv")
r4n_stored_folds <- function() r4n_read("nested_benchmark_folds.csv")

# The rebuilt fold must reproduce the stored stage-31 clinical and single-gene predictions.
r4n_check_reconstruction <- function(d, f, repeat_id, fold, stored) {
  train <- d$patients[f$train_idx, ]
  test <- d$patients[f$test_idx, ]
  clinical_fit <- coxph(Surv(os_time, os_event) ~ age + sex + stage + grade, data = train)
  difference <- 0
  for (strategy in c("clinical", "hydra", "matched_control")) {
    old <- stored[stored$repeat_id == repeat_id & stored$fold == fold & stored$strategy == strategy, ]
    old <- old[match(test$patient_barcode, old$patient_barcode), ]
    stopifnot(nrow(old) == nrow(test), !anyNA(old$patient_barcode))
    gene <- old$selected_gene[1]
    if (strategy == "clinical" || is.na(gene) || gene %in% c("", "NA")) {
      new <- cox_risk(clinical_fit, test)
    } else {
      x <- scale(as.numeric(f$expr[gene, f$train_idx]))
      train$expr <- as.numeric(x)
      test$expr <- (as.numeric(f$expr[gene, f$test_idx]) - attr(x, "scaled:center")) / attr(x, "scaled:scale")
      new <- cox_risk(gene_cox(train, train$expr, c("age", "sex", "stage", "grade")), test)
    }
    difference <- max(difference, abs(new$lp - old$lp), abs(new$risk3 - old$risk3))
  }
  if (!is.finite(difference) || difference > 1e-8) {
    stop("Fold reconstruction differs from stored stage-31 predictions: ", difference)
  }
  difference
}

r4n_fit_panel <- function(d, f, ids) {
  warnings <- character()
  cpu0 <- r4n_cpu_now(); t0 <- proc.time()[["elapsed"]]
  fit <- withCallingHandlers(
    r4n_ridge(f$expr, ids, d$clinical_mm, d$patients$os_time, d$patients$os_event,
              f$train_idx, f$test_idx, f$foldid),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  stopifnot(all(is.finite(fit$lp_test)), all(is.finite(fit$risk_test)))
  list(n_genes = fit$n_genes, lambda = fit$lambda, lp = fit$lp_test, risk3 = fit$risk_test,
       genes_key = paste(length(ids), sum(utf8ToInt(paste(ids, collapse = ""))), ids[1], ids[length(ids)]),
       cpu_seconds = r4n_cpu_now() - cpu0, elapsed_seconds = proc.time()[["elapsed"]] - t0,
       warnings = unique(warnings))
}

# Retries cover the transient R runtime faults recorded on this machine; a retry uses the same panel.
r4n_retry <- function(expr_call, label, attempts = 3L) {
  for (a in seq_len(attempts)) {
    out <- tryCatch(expr_call(), error = function(e) e)
    if (!inherits(out, "error")) return(out)
    message("FAILED ", label, " attempt ", a, ": ", conditionMessage(out))
    cat(format(Sys.time()), label, a, conditionMessage(out), "\n", sep = "\t",
        file = file.path(r4n_panel_dir, "failures.tsv"), append = TRUE)
    invisible(gc())
  }
  NULL
}

r4n_run_task <- function(d, task, spec, stored, sizes, ledger, draws = r4n_task_draws(task)) {
  saved <- r4n_read_checkpoint(task$name, spec)
  todo <- draws[!as.character(draws) %in% names(saved$fits)]
  if (!length(todo)) return(TRUE)
  f <- r4n_retry(function() {
    f <- r4n_outer_fold(d, task$repeat_id, task$fold)
    f$reconstruction <- r4n_check_reconstruction(d, f, task$repeat_id, task$fold, stored)
    f$universe <- r4n_panel_universe(f$expr, f$train_idx)
    f
  }, paste(task$name, "fold"))
  if (is.null(f)) return(TRUE)
  saved$test_patients <- d$patients$patient_barcode[f$test_idx]
  saved$reconstruction_max_abs_diff <- f$reconstruction
  saved$universe <- length(f$universe)
  size <- sizes$n_model_genes[sizes$repeat_id == task$repeat_id & sizes$fold == task$fold]
  stopifnot(length(size) == 1L, size >= 1L)
  for (draw in todo) {
    estimate <- if (task$kind == "allqc") 450 else 20
    if (r4n_cpu_total() + estimate > r4n_cpu_cap_seconds) return(FALSE)
    ids <- if (task$kind == "allqc") f$universe else
      r4n_panel(f$universe, size, task$repeat_id, task$fold, draw)
    fit <- r4n_retry(function() r4n_fit_panel(d, f, ids), paste(task$name, "draw", draw))
    writeLines(sprintf("%.2f", r4n_cpu_now()), ledger)
    if (is.null(fit)) next
    saved$fits[[as.character(draw)]] <- fit
    write_rds_atomic(saved, r4n_checkpoint(task$name))
  }
  invisible(gc())
  TRUE
}

r4n_worker_setup <- function() {
  dir.create(file.path(r4n_panel_dir, "cpu"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(r4n_panel_dir, "locks"), showWarnings = FALSE)
  suppressPackageStartupMessages({
    library(SummarizedExperiment)
    library(glmnet)
  })
  list(ledger = file.path(r4n_panel_dir, "cpu",
                          sprintf("%s_%d.txt", format(Sys.time(), "%Y%m%d%H%M%S"), Sys.getpid())),
       spec = r4n_panel_spec(), data = r4n_load_counts(), stored = r4n_stored_predictions(),
       sizes = subset(r4n_stored_folds(), strategy == "ridge_eligible"))
}

r4n_worker <- function(wall_seconds) {
  started <- proc.time()[["elapsed"]]
  w <- r4n_worker_setup()
  tasks <- r4n_tasks()
  longest <- 0
  for (i in seq_len(nrow(tasks))) {
    task <- tasks[i, ]
    # Leave room for one more task before the wall limit.
    if (proc.time()[["elapsed"]] - started + max(longest, 450) > wall_seconds) break
    saved <- r4n_read_checkpoint(task$name, w$spec)
    if (all(as.character(r4n_task_draws(task)) %in% names(saved$fits))) next
    lock <- file.path(r4n_panel_dir, "locks", task$name)
    if (!dir.create(lock, showWarnings = FALSE)) next
    writeLines(as.character(Sys.getpid()), file.path(lock, "pid"))
    t0 <- proc.time()[["elapsed"]]
    keep_going <- r4n_run_task(w$data, task, w$spec, w$stored, w$sizes, w$ledger)
    unlink(lock, recursive = TRUE)
    longest <- max(longest, proc.time()[["elapsed"]] - t0)
    r4n_say("done ", task$name, " in ", round(proc.time()[["elapsed"]] - t0), " s; CPU total ",
            round(r4n_cpu_total() / 3600, 2), " h")
    if (!keep_going) {
      writeLines("cap", file.path(r4n_panel_dir, "cap_reached"))
      r4n_say("CPU cap reached.")
      break
    }
  }
  writeLines(sprintf("%.2f", r4n_cpu_now()), w$ledger)
  r4n_say("Worker exit.")
}

# Tasks that still miss at least one draw.
r4n_remaining <- function() {
  tasks <- r4n_tasks()
  sum(vapply(seq_len(nrow(tasks)), function(i) {
    path <- r4n_checkpoint(tasks$name[i])
    !file.exists(path) || !all(as.character(r4n_task_draws(tasks[i, ])) %in% names(readRDS(path)$fits))
  }, logical(1)))
}

# ---- Pilot: five panels and the all-QC fit on repeat 1 fold 1, plus the eligible-ridge replay ----

# The stage-31 reproducible-DEG filter for one fold (copied logic; stage 31 is a script).
r4n_eligible_ids <- function(d, f, repeat_id, fold) {
  suppressPackageStartupMessages({
    library(DESeq2)
    library(dplyr)
  })
  symbols <- AnnotationDbi::select(org.Hs.eg.db::org.Hs.eg.db,
      keys = unique(sub("\\..*$", "", rownames(d$counts))), keytype = "ENSEMBL", columns = "SYMBOL") |>
    filter(!is.na(SYMBOL)) |> arrange(ENSEMBL, SYMBOL) |> distinct(ENSEMBL, .keep_all = TRUE)
  geo_a <- r4n_read("gse40435_limma_tumor_vs_normal.csv") |>
    dplyr::select(symbol, gse40435_log2fc = log2FoldChange, gse40435_pvalue = pvalue)
  geo_b <- r4n_read("gse53757_limma_tumor_vs_normal.csv") |>
    dplyr::select(symbol, gse53757_log2fc = log2FoldChange, gse53757_pvalue = pvalue)
  geo <- tibble::tibble(tcga_gene_id = rownames(d$counts),
                        ensembl = sub("\\..*$", "", rownames(d$counts))) |>
    left_join(symbols, by = c("ensembl" = "ENSEMBL")) |> rename(symbol = SYMBOL) |>
    inner_join(geo_a, by = "symbol") |> inner_join(geo_b, by = "symbol")
  test_patients <- d$patients$patient_barcode[f$test_idx]
  normals <- d$normals[!d$normal_patients %in% test_patients]
  cols <- c(d$patients$sample_barcode[f$train_idx], normals)
  raw <- d$counts[rownames(f$expr), cols]
  meta <- data.frame(condition = factor(rep(c("TP", "NT"), c(length(f$train_idx), length(normals))),
                                        levels = c("NT", "TP")), row.names = cols)
  folds <- r4n_read("nested_cv_folds.csv")
  no_replacement <- folds$outlier_replacement_fallback[folds$repeat_id == repeat_id & folds$fold == fold]
  dds <- DESeqDataSetFromMatrix(raw, meta, design = ~ condition)
  fit <- r4n_retry(function() {
    if (isTRUE(as.logical(no_replacement))) DESeq(dds, quiet = TRUE, minReplicatesForReplace = Inf)
    else DESeq(dds, quiet = TRUE)
  }, "pilot DESeq", attempts = 3L)
  stopifnot(!is.null(fit))
  de <- as.data.frame(results(fit, contrast = c("condition", "TP", "NT")))
  de$gene_id <- rownames(de)
  de <- de |> inner_join(geo, by = c("gene_id" = "tcga_gene_id")) |> group_by(symbol) |>
    arrange(padj, .by_group = TRUE) |> slice_head(n = 1L) |> ungroup() |>
    filter(!is.na(padj), padj < THRESHOLDS$deg_fdr, abs(log2FoldChange) >= THRESHOLDS$deg_abs_log2fc,
           sign(log2FoldChange) == sign(gse40435_log2fc), sign(log2FoldChange) == sign(gse53757_log2fc),
           (gse40435_pvalue < 0.05 | gse53757_pvalue < 0.05))
  ids <- intersect(de$gene_id, rownames(f$expr))
  ids[apply(f$expr[ids, f$train_idx], 1L, stats::sd) > 0]
}

r4n_pilot <- function() {
  dir.create(r4n_panel_dir, recursive = TRUE, showWarnings = FALSE)
  w <- r4n_worker_setup()
  tasks <- r4n_tasks()
  random <- tasks[tasks$name == "random_c01_r01_f1", ]
  r4n_run_task(w$data, random, w$spec, w$stored, w$sizes, w$ledger, draws = 1:5)
  five <- r4n_read_checkpoint(random$name, w$spec)
  allqc <- tasks[tasks$name == "allqc_r01_f1", ]
  r4n_run_task(w$data, allqc, w$spec, w$stored, w$sizes, w$ledger)
  all_fit <- r4n_read_checkpoint(allqc$name, w$spec)$fits[["0"]]
  pilot_cpu <- vapply(five$fits[as.character(1:5)], `[[`, numeric(1), "cpu_seconds")

  r4n_say("Replaying the eligible ridge arm of repeat 1 fold 1.")
  f <- r4n_outer_fold(w$data, 1L, 1L)
  ids <- r4n_eligible_ids(w$data, f, 1L, 1L)
  size <- w$sizes$n_model_genes[w$sizes$repeat_id == 1 & w$sizes$fold == 1]
  fit <- r4n_fit_panel(w$data, f, ids)
  old <- w$stored[w$stored$repeat_id == 1 & w$stored$fold == 1 & w$stored$strategy == "ridge_eligible", ]
  old <- old[match(w$data$patients$patient_barcode[f$test_idx], old$patient_barcode), ]
  replay <- data.frame(
    item = c("pilot_random_panels", "pilot_random_panel_cpu_seconds_median", "pilot_allqc_cpu_seconds",
             "pilot_universe_genes", "pilot_panel_genes", "pilot_five_panel_fit_elapsed_seconds",
             "projected_cpu_hours_random_100_draws", "projected_cpu_hours_allqc_50_folds",
             "fold_reconstruction_max_abs_diff", "eligible_replay_genes", "eligible_stored_genes",
             "eligible_replay_max_abs_lp_diff", "eligible_replay_max_abs_risk_diff"),
    value = c(5, stats::median(pilot_cpu), all_fit$cpu_seconds, five$universe,
              five$fits[["1"]]$n_genes,
              sum(vapply(five$fits[as.character(1:5)], `[[`, numeric(1), "elapsed_seconds")),
              mean(pilot_cpu) * 100 * 50 / 3600, all_fit$cpu_seconds * 50 / 3600,
              five$reconstruction_max_abs_diff, length(ids), size,
              max(abs(fit$lp - old$lp)), max(abs(fit$risk3 - old$risk3))))
  writeLines(sprintf("%.2f", r4n_cpu_now()), w$ledger)
  r4n_write(replay, "r4_nulls_panel_pilot.csv")
  print(replay, row.names = FALSE)
  stopifnot(length(ids) == size, max(abs(fit$lp - old$lp)) < 1e-6)
}

# ---- Aggregation ----

r4n_score_strategy <- function(lp, risk3, fold, patients) {
  s <- score_one(patients$os_time, patients$os_event, lp, risk3)
  c(c = s$c, brier3 = s$brier3, slope = s$calibration_slope,
    within_c = r4n_within_fold_c(patients$os_time, patients$os_event, lp, fold))
}

# Out-of-fold vectors (517 x repeats) for one stored strategy.
r4n_stored_matrix <- function(stored, strategy, patients, column) {
  vapply(1:10, function(r) {
    x <- stored[stored$strategy == strategy & stored$repeat_id == r, ]
    i <- match(patients$patient_barcode, x$patient_barcode)
    stopifnot(!anyNA(i), nrow(x) == nrow(patients))
    x[[column]][i]
  }, numeric(nrow(patients)))
}

r4n_aggregate <- function() {
  spec <- r4n_panel_spec()
  stored <- r4n_stored_predictions()
  sizes <- subset(r4n_stored_folds(), strategy == "ridge_eligible")
  coldata <- read_selected_tcga_coldata(FILES$tcga_coldata, FILES$tcga_counts)
  coldata <- coldata[coldata$sample_type == "Primary Tumor", ]
  coldata$condition <- "TP"
  coldata$patient_barcode <- substr(coldata$sample_barcode, 1, 12)
  patients <- r4n_patients(coldata)
  fold_of <- lapply(1:10, function(r) {
    set.seed(RESAMPLING$seed + 22L + r)
    event_stratified_folds(patients$os_event, 5L)
  })
  tasks <- r4n_tasks()
  tasks <- tasks[file.exists(r4n_checkpoint(tasks$name)), ]
  fits <- list()
  meta <- list()
  clinical_mm <- stats::model.matrix(~ age + sex + stage + grade, data = patients)[, -1]
  for (i in seq_len(nrow(tasks))) {
    task <- tasks[i, ]
    saved <- r4n_read_checkpoint(task$name, spec)
    test_idx <- which(fold_of[[task$repeat_id]] == task$fold)
    stopifnot(identical(saved$test_patients, patients$patient_barcode[test_idx]))
    for (draw in names(saved$fits)) {
      fit <- saved$fits[[draw]]
      fits[[paste(task$kind, task$repeat_id, task$fold, draw)]] <- c(fit, list(test_idx = test_idx))
      meta[[length(meta) + 1L]] <- data.frame(kind = task$kind, repeat_id = task$repeat_id,
        fold = task$fold, draw = as.integer(draw), universe = saved$universe, n_genes = fit$n_genes,
        lambda = fit$lambda, cpu_seconds = fit$cpu_seconds, warnings = length(fit$warnings),
        reconstruction = saved$reconstruction_max_abs_diff,
        # SD of the held-out score not explained by the clinical columns: 0 means no gene contribution.
        gene_score_sd = stats::sd(stats::lm.fit(cbind(1, clinical_mm[test_idx, ]), fit$lp)$residuals))
    }
  }
  meta <- do.call(rbind, meta)
  random <- meta[meta$kind == "random", ]
  completed <- split(random$draw, paste(random$repeat_id, random$fold))
  balanced <- r4n_balanced_count(completed, 50L)
  allqc_folds <- sum(meta$kind == "allqc")
  r4n_say("Balanced random-panel draws: ", balanced, "; all-QC folds: ", allqc_folds, "/50.")

  assemble <- function(kind, draw, field, r) {
    out <- numeric(nrow(patients))
    out[] <- NA_real_
    for (fold in 1:5) {
      fit <- fits[[paste(kind, r, fold, draw)]]
      out[fit$test_idx] <- fit[[field]]
    }
    stopifnot(!anyNA(out))
    out
  }
  score_repeats <- function(lp_fun, risk_fun) {
    rowMeans(vapply(1:10, function(r) r4n_score_strategy(lp_fun(r), risk_fun(r), fold_of[[r]], patients),
                    numeric(4)))
  }
  stored_score <- function(strategy) {
    lp <- r4n_stored_matrix(stored, strategy, patients, "lp")
    risk <- r4n_stored_matrix(stored, strategy, patients, "risk3")
    score_repeats(function(r) lp[, r], function(r) risk[, r])
  }
  clinical <- stored_score("clinical")
  row_of <- function(strategy, draw, s) {
    data.frame(strategy = strategy, draw = draw, mean_c = s[["c"]], mean_delta_c = s[["c"]] - clinical[["c"]],
               mean_brier3 = s[["brier3"]], mean_delta_brier3 = s[["brier3"]] - clinical[["brier3"]],
               mean_calibration_slope = s[["slope"]], mean_within_fold_c = s[["within_c"]],
               mean_within_fold_delta_c = s[["within_c"]] - clinical[["within_c"]])
  }
  observed <- do.call(rbind, lapply(c("clinical", "hydra", "ridge_eligible"),
                                    function(s) row_of(s, 0L, stored_score(s))))
  summary31 <- r4n_read("nested_benchmark_summary.csv")
  check <- merge(observed, summary31[, c("strategy", "mean_c", "mean_delta_c", "mean_brier3")],
                 by = "strategy", suffixes = c("", "_stage31"))
  reproduction <- data.frame(strategy = check$strategy,
    max_abs_difference = pmax(abs(check$mean_c - check$mean_c_stage31),
                              abs(check$mean_delta_c - check$mean_delta_c_stage31),
                              abs(check$mean_brier3 - check$mean_brier3_stage31)))
  reproduction$passed <- reproduction$max_abs_difference < 1e-8
  r4n_write(reproduction, "r4_nulls_panel_reproduction.csv")
  stopifnot(all(reproduction$passed))

  draws <- observed
  if (allqc_folds == 50L) {
    draws <- rbind(draws, row_of("ridge_all_qc", 0L,
      score_repeats(function(r) assemble("allqc", 0, "lp", r), function(r) assemble("allqc", 0, "risk3", r))))
  }
  if (balanced > 0L) {
    for (b in seq_len(balanced)) {
      draws <- rbind(draws, row_of("random_panel", b,
        score_repeats(function(r) assemble("random", b, "lp", r), function(r) assemble("random", b, "risk3", r))))
    }
  }
  r4n_write(draws, "r4_nulls_panel_draws.csv")

  if (balanced > 1L) {
    null <- draws[draws$strategy == "random_panel", ]
    summary_rows <- list()
    for (arm in intersect(c("ridge_eligible", "ridge_all_qc"), draws$strategy)) {
      for (metric in c("mean_delta_c", "mean_delta_brier3", "mean_within_fold_delta_c")) {
        ref <- r4n_reference(draws[[metric]][draws$strategy == arm], null[[metric]])
        # Lower Brier is better; the other metrics are higher-is-better.
        better <- if (metric == "mean_delta_brier3") "lower" else "upper"
        count <- if (better == "upper") ref$n_null_ge else ref$n_null_le
        interval <- stats::binom.test(count, ref$null_draws)$conf.int
        summary_rows[[length(summary_rows) + 1L]] <- cbind(
          data.frame(arm = arm, metric = metric,
                     role = if (arm == "ridge_eligible" && metric == "mean_delta_c") "primary" else "secondary",
                     better_tail = better, p_better_tail = if (better == "upper") ref$p_upper else ref$p_lower,
                     share_random_at_least_as_good = count / ref$null_draws,
                     share_exact_95_low = interval[1], share_exact_95_high = interval[2]),
          ref)
      }
    }
    r4n_write(do.call(rbind, summary_rows), "r4_nulls_panel_summary.csv")

    # Per outer fold: within-test-fold concordance of the eligible arm among the random panels.
    fold_rows <- list()
    for (r in 1:10) {
      lp_e <- r4n_stored_matrix(stored, "ridge_eligible", patients, "lp")[, r]
      for (fold in 1:5) {
        idx <- which(fold_of[[r]] == fold)
        cindex <- function(lp) unname(survival::concordance(
          Surv(patients$os_time[idx], patients$os_event[idx]) ~ lp, reverse = TRUE)$concordance)
        rc <- vapply(seq_len(balanced), function(b) cindex(fits[[paste("random", r, fold, b)]]$lp), numeric(1))
        eligible <- cindex(lp_e[idx])
        all_c <- if (allqc_folds == 50L) cindex(fits[[paste("allqc", r, fold, 0)]]$lp) else NA_real_
        m <- meta[meta$repeat_id == r & meta$fold == fold, ]
        fold_rows[[length(fold_rows) + 1L]] <- data.frame(repeat_id = r, fold = fold,
          test_events = sum(patients$os_event[idx]), universe_genes = m$universe[1],
          panel_genes = sizes$n_model_genes[sizes$repeat_id == r & sizes$fold == fold],
          eligible_fold_c = eligible, random_fold_c_mean = mean(rc), random_fold_c_sd = stats::sd(rc),
          share_random_ge_eligible = mean(rc >= eligible), all_qc_fold_c = all_c)
      }
    }
    r4n_write(do.call(rbind, fold_rows), "r4_nulls_panel_folds.csv")
  }

  # Paired patient bootstrap, conditional on the saved fits (stage-31 style, 1,000 draws).
  if (allqc_folds == 50L) {
    lp <- list(clinical = r4n_stored_matrix(stored, "clinical", patients, "lp"),
               ridge_eligible = r4n_stored_matrix(stored, "ridge_eligible", patients, "lp"),
               ridge_all_qc = vapply(1:10, function(r) assemble("allqc", 0, "lp", r), numeric(nrow(patients))))
    mean_c <- function(i) vapply(lp, function(m) mean(vapply(1:10, function(r) {
      unname(survival::concordance(Surv(patients$os_time[i], patients$os_event[i]) ~ m[i, r],
                                   reverse = TRUE)$concordance)
    }, numeric(1))), numeric(1))
    point <- mean_c(seq_len(nrow(patients)))
    set.seed(r4n_stream_seed(900L))
    boot <- t(vapply(seq_len(1000L), function(b) mean_c(sample.int(nrow(patients), replace = TRUE)), numeric(3)))
    contrasts <- list(c("ridge_eligible", "clinical"), c("ridge_all_qc", "clinical"),
                      c("ridge_eligible", "ridge_all_qc"))
    r4n_write(do.call(rbind, lapply(contrasts, function(k) {
      d <- boot[, k[1]] - boot[, k[2]]
      data.frame(contrast = paste(k[1], "minus", k[2]), delta_c = point[[k[1]]] - point[[k[2]]],
                 ci_low = unname(stats::quantile(d, 0.025)), ci_high = unname(stats::quantile(d, 0.975)),
                 draws = length(d), seed = r4n_stream_seed(900L))
    })), "r4_nulls_panel_paired_bootstrap.csv")
  }

  failures <- file.path(r4n_panel_dir, "failures.tsv")
  compute <- data.frame(
    item = c("planned_draws_per_fold", "balanced_draws_all_50_folds", "random_fits_completed",
             "allqc_fits_completed", "cpu_hours_all_workers", "cpu_hour_cap", "cpu_hours_random_fits",
             "cpu_hours_allqc_fits", "failed_attempts_logged", "fits_with_warnings",
             "panel_genes_min", "panel_genes_max", "universe_genes_min", "universe_genes_max",
             "max_fold_reconstruction_abs_diff", "random_lambda_median", "allqc_lambda_median",
             "random_fits_with_no_gene_contribution", "allqc_fits_with_no_gene_contribution",
             "random_gene_score_sd_median", "allqc_gene_score_sd_median"),
    value = c(r4n_panel_draws, balanced, nrow(random), allqc_folds, r4n_cpu_total() / 3600,
              r4n_cpu_cap_seconds / 3600, sum(random$cpu_seconds) / 3600,
              sum(meta$cpu_seconds[meta$kind == "allqc"]) / 3600,
              if (file.exists(failures)) length(readLines(failures)) else 0,
              sum(meta$warnings > 0), min(random$n_genes), max(random$n_genes),
              min(meta$universe), max(meta$universe), max(meta$reconstruction),
              stats::median(random$lambda), stats::median(meta$lambda[meta$kind == "allqc"]),
              sum(random$gene_score_sd < 1e-8), sum(meta$gene_score_sd[meta$kind == "allqc"] < 1e-8),
              stats::median(random$gene_score_sd), stats::median(meta$gene_score_sd[meta$kind == "allqc"])))
  r4n_write(compute, "r4_nulls_panel_compute.csv")
  invisible(balanced)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if ("--pilot" %in% args) {
    r4n_pilot()
  } else if ("--aggregate" %in% args) {
    r4n_aggregate()
  } else if ("--remaining" %in% args) {
    cat(r4n_remaining(), "\n")
  } else {
    wall <- if ("--wall-seconds" %in% args) as.numeric(args[match("--wall-seconds", args) + 1L]) else Inf
    r4n_worker(wall)
  }
}
