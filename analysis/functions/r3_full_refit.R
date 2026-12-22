# Round 3, package A: selection-aware bootstrap refit of the HYDRA pipeline.
#
# Every data-dependent TCGA step of the stage-31 HYDRA and ridge arms is redone
# on each bootstrap training set: count filter, DESeq2 tumor-versus-normal fit
# and its size factors, the reproducible-DEG filter, the survival gates and
# evidence score, the one-gene Cox refit, and the ridge penalty tuning. The GEO
# limma tables are external cohorts and stay fixed. See docs/R3_FULL_REFIT.md.
#
# Callers source analysis/00_config.R, io.R, tcga_metadata.R, patient_samples.R,
# frozen_normalization.R, nested_benchmark.R and r2_refit.R first, and attach
# survival. Selection, Cox risk and ridge code are reused from nested_benchmark.R
# unchanged; censoring weights, concordance counts, the clinical level check and
# the random streams are reused from r2_refit.R unchanged.

r3_spec <- function() {
  list(
    version = "r3-full-refit-1.1",
    seed = 2026122201L,
    planned_draws = 60L,
    horizon = 1095,
    ridge_inner_folds = 5L,
    min_valid_fraction = 0.95,
    interval_level = 0.95,
    thresholds = THRESHOLDS,
    levels = list(
      sex = c("female", "male"),
      stage = c("Stage I", "Stage II", "Stage III", "Stage IV"),
      grade = c("High grade", "Low grade")
    ),
    # Version 1 copied stage 22, which switches to no outlier replacement when DESeq2
    # raises its trimmed-mean error. That error is a transient runtime fault here (stage
    # 31 treats it the same way), so version 1.1 retries the default setting and, if the
    # error persists, fails the attempt as a runtime fault to be re-executed.
    deseq = "DESeq2 defaults (Cook outlier replacement); the trimmed-mean error is a runtime fault",
    ridge = "glmnet alpha 0, Efron ties, lambda.min of patient-grouped event-stratified inner deviance",
    normals = "each selected normal once, excluding normals of out-of-bag cohort patients",
    arms = c("clinical", "hydra", "ridge"),
    # Messages of machine faults, not statistical conditions. A draw failing with
    # one is re-executed on the same stream (never redrawn) up to runtime_retries times.
    runtime_fault_pattern = paste(c("cannot allocate vector", "std::bad_alloc",
                                    "cannot change value of locked binding", "embedded nul",
                                    "invalid or incomplete compressed data",
                                    "default method not implemented for type 'expression'",
                                    "must be one of \"cast\" or \"error\""), collapse = "|"),
    runtime_retries = 5L
  )
}

# ---- cohort --------------------------------------------------------------------

# Same eligibility, aliquot rule, endpoint and covariates as stage 31.
r3_load_cohort <- function(se_path, clinical_path, geo_paths, spec) {
  se <- tryCatch(readRDS(se_path), warning = function(w) {
    stop("Reading ", se_path, " raised a warning: ", conditionMessage(w), call. = FALSE)
  })
  counts <- SummarizedExperiment::assay(se, "unstranded")
  coldata <- SummarizedExperiment::colData(se)
  meta <- data.frame(sample_barcode = rownames(coldata),
                     sample_type = as.character(coldata$sample_type),
                     code = as.character(coldata$shortLetterCode), stringsAsFactors = FALSE)
  rm(se, coldata)
  meta <- as.data.frame(select_tcga_patient_samples(meta, counts))
  tumors <- meta[meta$code %in% "TP", ]
  normals <- meta[meta$code %in% "NT", c("patient_barcode", "sample_barcode")]
  rownames(normals) <- NULL
  clinical <- r2_clinical(as.data.frame(readr::read_csv(clinical_path, show_col_types = FALSE)),
                          spec$levels)
  patients <- merge(tumors[c("patient_barcode", "sample_barcode")], clinical, by = "patient_barcode")
  patients <- patients[is.finite(patients$os_time) & patients$os_time > 0 &
                         patients$os_event %in% c(0L, 1L) & is.finite(patients$age) &
                         !is.na(patients$sex) & !is.na(patients$stage) & !is.na(patients$grade), ]
  patients <- patients[order(patients$patient_barcode, method = "radix"), ]
  rownames(patients) <- NULL

  symbols <- suppressMessages(AnnotationDbi::select(
    org.Hs.eg.db::org.Hs.eg.db, keys = unique(sub("\\..*$", "", rownames(counts))),
    keytype = "ENSEMBL", columns = "SYMBOL"))
  symbols <- symbols[!is.na(symbols$SYMBOL), ]
  symbols <- symbols[order(symbols$ENSEMBL, symbols$SYMBOL, method = "radix"), ]
  symbols <- symbols[!duplicated(symbols$ENSEMBL), ]
  geo <- r3_geo_table(rownames(counts), symbols, geo_paths)
  r3_make_cohort(patients, counts[, patients$sample_barcode, drop = FALSE], normals,
                 counts[, normals$sample_barcode, drop = FALSE], geo, symbols, spec)
}

# Fixed external evidence: gene id -> symbol -> both GEO limma tables (stage 31).
r3_geo_table <- function(gene_ids, symbols, geo_paths) {
  read_geo <- function(path, prefix) {
    x <- as.data.frame(readr::read_csv(path, show_col_types = FALSE))
    out <- data.frame(symbol = x$symbol, x$log2FoldChange, x$pvalue)
    names(out)[2:3] <- paste0(prefix, c("_log2fc", "_pvalue"))
    out
  }
  base <- dplyr::tibble(tcga_gene_id = gene_ids, ensembl = sub("\\..*$", "", gene_ids))
  base <- dplyr::left_join(base, dplyr::as_tibble(symbols), by = c("ensembl" = "ENSEMBL"))
  base <- dplyr::rename(base, symbol = "SYMBOL")
  base <- dplyr::inner_join(base, read_geo(geo_paths[[1]], "gse40435"), by = "symbol")
  dplyr::inner_join(base, read_geo(geo_paths[[2]], "gse53757"), by = "symbol")
}

# Genes with no sample at the count threshold can never pass a training filter,
# with or without repeated rows, so dropping them changes no fit.
r3_make_cohort <- function(patients, tumor_counts, normals, normal_counts, geo, symbols, spec) {
  if (ncol(tumor_counts) != nrow(patients)) stop("Counts and patients differ.")
  if (ncol(normal_counts) != nrow(normals)) stop("Normal counts and normals differ.")
  if (anyDuplicated(patients$patient_barcode)) stop("A patient is present twice.")
  if (!identical(rownames(tumor_counts), rownames(normal_counts))) stop("Gene rows differ.")
  all_counts <- cbind(tumor_counts, normal_counts)
  if (anyNA(all_counts) || any(all_counts < 0)) stop("Counts must be complete and nonnegative.")
  keep <- rowSums(all_counts >= spec$thresholds$min_count) > 0
  storage.mode(tumor_counts) <- "integer"
  storage.mode(normal_counts) <- "integer"
  list(patients = patients, normals = normals,
       tumor_counts = tumor_counts[keep, , drop = FALSE],
       normal_counts = normal_counts[keep, , drop = FALSE],
       geo = geo[geo$tcga_gene_id %in% rownames(tumor_counts)[keep], , drop = FALSE],
       symbols = symbols, genes_measured = nrow(tumor_counts))
}

r3_cohort_digest <- function(cohort) {
  parts <- list(cohort$patients, cohort$normals, cohort$tumor_counts, cohort$normal_counts, cohort$geo)
  vapply(parts, function(part) unname(tools::md5sum(bytes = serialize(part, NULL, version = 3L))),
         character(1))
}

r3_clinical_matrix <- function(patients) {
  mm <- stats::model.matrix(~ age + sex + stage + grade, data = patients)
  mm[, colnames(mm) != "(Intercept)", drop = FALSE]
}

# ---- one training set ------------------------------------------------------------

# Copies of a patient stay together: distinct patients are dealt to folds within
# event status, then each row takes its patient's fold.
r3_grouped_folds <- function(rows, event, k) {
  patients <- sort(unique(rows))
  fold <- event_stratified_folds(event[patients], k)
  fold[match(rows, patients)]
}

# Training-only DESeq2 on the repeated tumor columns plus each kept normal once.
# Mirrors make_fold_data() of stage 31 except for the bootstrap columns.
r3_fit_de <- function(cohort, rows, normal_keep, spec, force_fallback = NA) {
  tumor_raw <- cohort$tumor_counts[, rows, drop = FALSE]
  copy <- stats::ave(rows, rows, FUN = seq_along)
  colnames(tumor_raw) <- paste0(cohort$patients$sample_barcode[rows], "#", copy)
  normal_raw <- cohort$normal_counts[, normal_keep, drop = FALSE]
  train_raw <- cbind(tumor_raw, normal_raw)
  condition <- factor(rep(c("TP", "NT"), c(ncol(tumor_raw), ncol(normal_raw))), levels = c("NT", "TP"))
  keep <- rowSums(train_raw >= spec$thresholds$min_count) >= spec$thresholds$min_samples
  train_raw <- train_raw[keep, , drop = FALSE]
  col_data <- data.frame(condition = condition, row.names = colnames(train_raw))
  dds <- DESeq2::DESeqDataSetFromMatrix(train_raw, col_data, design = ~ condition)
  # The replacement setting never depends on a runtime error. `force_fallback` exists
  # only so the stage-31 reproduction test can use a fold's recorded setting.
  fallback <- isTRUE(force_fallback)
  fitted <- NULL
  for (attempt in seq_len(3L)) {
    fit <- tryCatch(
      if (!fallback) DESeq2::DESeq(dds, quiet = TRUE)
      else DESeq2::DESeq(dds, quiet = TRUE, minReplicatesForReplace = Inf),
      error = identity)
    if (!inherits(fit, "error")) {
      fitted <- fit
      break
    }
    if (!identical(conditionMessage(fit), "default method not implemented for type 'expression'") ||
        !identical(deparse(conditionCall(fit)), "is.finite(partial)")) stop(fit)
    gc()
  }
  if (is.null(fitted)) {
    stop("DESeq2 raised default method not implemented for type 'expression' in three attempts")
  }
  rm(dds)
  raw_de <- as.data.frame(DESeq2::results(fitted, contrast = c("condition", "TP", "NT")))
  raw_de$gene_id <- rownames(raw_de)
  th <- spec$thresholds
  de <- dplyr::inner_join(raw_de, cohort$geo, by = c("gene_id" = "tcga_gene_id"))
  de <- dplyr::group_by(de, .data$symbol)
  de <- dplyr::arrange(de, .data$padj, .by_group = TRUE)
  de <- dplyr::ungroup(dplyr::slice_head(de, n = 1L))
  de <- dplyr::filter(de, !is.na(.data$padj), .data$padj < th$deg_fdr,
                      abs(.data$log2FoldChange) >= th$deg_abs_log2fc,
                      sign(.data$log2FoldChange) == sign(.data$gse40435_log2fc),
                      sign(.data$log2FoldChange) == sign(.data$gse53757_log2fc),
                      (.data$gse40435_pvalue < 0.05 | .data$gse53757_pvalue < 0.05))

  # Training columns keep their DESeq2 size factors. Every other cohort tumor
  # gets median ratios against the frozen training geometric means.
  train_sf <- DESeq2::sizeFactors(fitted)[seq_len(ncol(tumor_raw))]
  rm(fitted)
  invisible(gc())
  geo_mean <- exp(rowMeans(log(train_raw)))
  n <- nrow(cohort$patients)
  sf <- rep(NA_real_, n)
  first <- !duplicated(rows)
  sf[rows[first]] <- train_sf[first]
  if (any(abs(train_sf - sf[rows]) > 0)) stop("Copies of a patient received different size factors.")
  outside <- setdiff(seq_len(n), rows)
  if (length(outside)) {
    sf[outside] <- frozen_size_factors(cohort$tumor_counts[rownames(train_raw), outside, drop = FALSE],
                                       geo_mean)
  }
  genes <- de$gene_id
  expr <- log2(sweep(cohort$tumor_counts[genes, , drop = FALSE], 2, sf, "/") + 1)
  if (!all(is.finite(expr))) stop("Normalized expression is not finite.")
  list(de = de, expr = expr, size_factors = sf, replacement_fallback = fallback,
       train_universe = nrow(train_raw), n_tumor_columns = ncol(tumor_raw),
       n_normals = ncol(normal_raw))
}

# Fits the three arms on `rows` (patients may repeat) and scores every cohort
# patient. Held-out patients enter only through frozen size factors and the
# fitted models, so their outcomes and expression cannot change any fit.
r3_fit_pipeline <- function(cohort, rows, normal_keep, ridge_foldid, spec, ridge_seed = NULL,
                            force_fallback = NA) {
  if (length(ridge_foldid) != length(rows)) stop("Ridge folds and rows differ.")
  if (any(vapply(split(ridge_foldid, rows), function(f) length(unique(f)), integer(1)) != 1L)) {
    stop("A patient crosses the ridge inner folds.")
  }
  r2_check_levels(cohort$patients, rows, spec$levels, "final fit")
  th <- spec$thresholds
  fd <- r3_fit_de(cohort, rows, normal_keep, spec, force_fallback)
  patients <- cohort$patients
  train <- patients[rows, , drop = FALSE]
  expr_train <- fd$expr[, rows, drop = FALSE]

  clinical_fit <- survival::coxph(survival::Surv(os_time, os_event) ~ age + sex + stage + grade,
                                  data = train)
  clinical <- cox_risk(clinical_fit, patients, spec$horizon)

  hydra <- select_hydra_gene(fd$de, expr_train, train, th)
  hydra_risk <- clinical
  hydra_fallback <- TRUE
  if (!is.na(hydra$gene_id)) {
    x <- as.numeric(expr_train[hydra$gene_id, ])
    if (is.finite(stats::sd(x)) && stats::sd(x) > 0) {
      scaled <- scale(x)  # as predict_gene() in stage 31
      center <- attr(scaled, "scaled:center")
      scale <- attr(scaled, "scaled:scale")
      train$expr <- as.numeric(scaled)
      fit <- gene_cox(train, train$expr, c("age", "sex", "stage", "grade"))
      if (!is.null(fit)) {
        scored <- patients
        scored$expr <- (as.numeric(fd$expr[hydra$gene_id, ]) - center) / scale
        hydra_risk <- cox_risk(fit, scored, spec$horizon)
        hydra_fallback <- FALSE
      }
    }
  }

  clin_mm <- r3_clinical_matrix(patients)
  repro <- intersect(fd$de$gene_id, rownames(expr_train))
  if (length(repro)) {
    gene_sd <- apply(t(expr_train[repro, , drop = FALSE]), 2, stats::sd)
    repro <- repro[is.finite(gene_sd) & gene_sd > 0]
  }
  ridge_risk <- clinical
  ridge_lambda <- NA_real_
  ridge_reason <- ""
  if (length(repro)) {
    x_train <- cbind(clin_mm[rows, , drop = FALSE], t(expr_train[repro, , drop = FALSE]))
    x_all <- cbind(clin_mm, t(fd$expr[repro, , drop = FALSE]))
    colnames(x_train) <- colnames(x_all) <- c(paste0("c", seq_len(ncol(clin_mm))),
                                              paste0("g", seq_along(repro)))
    run <- function() fit_ridge_cox(x_train = x_train, x_test = x_all, time = train$os_time,
                                    event = train$os_event, foldid = ridge_foldid,
                                    n_unpenalized = ncol(clin_mm), horizon = spec$horizon)
    ridge <- tryCatch(if (is.null(ridge_seed)) run() else with_random_seed(ridge_seed, run()),
                      error = function(e) e)
    if (inherits(ridge, "error")) {
      ridge_reason <- gsub("[\r\n]+", " ", conditionMessage(ridge))
    } else {
      ridge_risk <- list(lp = ridge$lp_test, risk3 = ridge$risk_test)
      ridge_lambda <- ridge$lambda
    }
  } else {
    ridge_reason <- "no reproducible DEG"
  }
  risks <- list(clinical = clinical, hydra = hydra_risk, ridge = ridge_risk)
  for (arm in names(risks)) {
    if (any(!is.finite(risks[[arm]]$lp)) || any(!is.finite(risks[[arm]]$risk3))) {
      stop("A ", arm, " prediction is not finite.")
    }
  }
  list(
    lp = vapply(risks, function(r) as.numeric(r$lp), numeric(nrow(patients))),
    risk3 = vapply(risks, function(r) as.numeric(r$risk3), numeric(nrow(patients))),
    hydra_gene = hydra$gene_id, hydra_n_pass = hydra$n_pass, hydra_fallback = hydra_fallback,
    ridge_lambda = ridge_lambda, ridge_genes = length(repro), ridge_reason = ridge_reason,
    repro_degs = nrow(fd$de), train_universe = fd$train_universe,
    n_tumor_columns = fd$n_tumor_columns, n_normals = fd$n_normals,
    replacement_fallback = fd$replacement_fallback
  )
}

# ---- evaluation ---------------------------------------------------------------

# Harrell C and the RISK_AUDIT three-year Brier on one evaluation set. `index`
# may repeat patients; the censoring curve then counts the copies, and copies of
# one patient never form a comparable pair (same time and status).
r3_score_set <- function(time, event, lp, risk3, index, horizon) {
  ipcw <- r2_ipcw(time[index], event[index], horizon)
  out <- list(pairs = NA_real_, supported = ipcw$supported, events_by_horizon = sum(ipcw$target),
              censor_survival = ipcw$censor_survival, max_weight = max(ipcw$weight))
  for (arm in colnames(lp)) {
    counted <- r2_pairs(time[index], event[index], lp[index, arm])
    if (is.na(out$pairs)) out$pairs <- unname(counted["pairs"])
    if (unname(counted["pairs"]) != out$pairs || out$pairs == 0) stop("Arms do not share comparable pairs.")
    out[[paste0(arm, "_c")]] <- unname(counted["credit"] / counted["pairs"])
    out[[paste0(arm, "_brier3")]] <- r2_brier(ipcw, risk3[index, arm])
  }
  out
}

# No-information three-year Brier (Efron-Tibshirani gamma): every patient's
# outcome scored against every patient's prediction, with the same weights.
r3_no_information_brier <- function(time, event, risk3, horizon) {
  ipcw <- r2_ipcw(time, event, horizon)
  if (!ipcw$supported) return(NA_real_)
  sq <- outer(ipcw$target, risk3, function(t, r) (t - r) * (t - r))
  mean(ipcw$weight * rowMeans(sq))
}

r3_metric_names <- function(spec) {
  sets <- c("boot", "orig", "oob")
  unlist(lapply(sets, function(s) c(paste0(s, "_pairs"), paste0(s, "_", spec$arms, "_c"),
                                    paste0(s, "_", spec$arms, "_brier3"))))
}

r3_empty_row <- function(spec) {
  base <- data.frame(
    draw = NA_integer_, status = NA_character_, reason = NA_character_, rng_stream = NA_character_,
    train_rows = NA_integer_, train_unique = NA_integer_, train_unique_events = NA_integer_,
    oob_n = NA_integer_, oob_events = NA_integer_, oob_events_by_horizon = NA_integer_,
    oob_censor_survival = NA_real_, oob_max_weight = NA_real_, ipcw_supported = NA_integer_,
    n_tumor_columns = NA_integer_, n_normals = NA_integer_, train_universe = NA_integer_,
    repro_degs = NA_integer_, replacement_fallback = NA, hydra_gene = NA_character_,
    hydra_n_pass = NA_integer_, hydra_fallback = NA, ridge_genes = NA_integer_,
    ridge_lambda = NA_real_, ridge_reason = NA_character_, stringsAsFactors = FALSE)
  metrics <- as.data.frame(stats::setNames(as.list(rep(NA_real_, length(r3_metric_names(spec)))),
                                           r3_metric_names(spec)))
  cbind(base, metrics)
}

r3_fill_fit <- function(row, fit) {
  row$n_tumor_columns <- fit$n_tumor_columns
  row$n_normals <- fit$n_normals
  row$train_universe <- fit$train_universe
  row$repro_degs <- fit$repro_degs
  row$replacement_fallback <- fit$replacement_fallback
  row$hydra_gene <- fit$hydra_gene
  row$hydra_n_pass <- fit$hydra_n_pass
  row$hydra_fallback <- fit$hydra_fallback
  row$ridge_genes <- fit$ridge_genes
  row$ridge_lambda <- fit$ridge_lambda
  row$ridge_reason <- fit$ridge_reason
  row
}

r3_fill_scores <- function(row, set, scores, spec) {
  row[[paste0(set, "_pairs")]] <- scores$pairs
  for (arm in spec$arms) {
    row[[paste0(set, "_", arm, "_c")]] <- scores[[paste0(arm, "_c")]]
    row[[paste0(set, "_", arm, "_brier3")]] <- scores[[paste0(arm, "_brier3")]]
  }
  row
}

r3_draw_sample <- function(stream, event, k) {
  assign(".Random.seed", stream, envir = globalenv())
  n <- length(event)
  rows <- sort(sample.int(n, n, replace = TRUE))
  list(rows = rows, folds = r3_grouped_folds(rows, event, k), oob = setdiff(seq_len(n), rows))
}

r3_normal_keep <- function(cohort, oob) {
  which(!cohort$normals$patient_barcode %in% cohort$patients$patient_barcode[oob])
}

# Draw 0 is the pipeline fitted to the full cohort (the apparent fit). Draws
# 1..B are bootstrap refits scored on their own rows, the cohort and the OOB set.
r3_run_draw <- function(cohort, draw, stream, spec, fit_fun = r3_fit_pipeline) {
  time <- cohort$patients$os_time
  event <- cohort$patients$os_event
  n <- length(time)
  row <- r3_empty_row(spec)
  row$draw <- draw
  row$rng_stream <- paste(stream[-1], collapse = " ")
  predictions <- NULL
  row <- tryCatch({
    if (draw == 0L) {
      assign(".Random.seed", stream, envir = globalenv())
      sampled <- list(rows = seq_len(n), oob = integer())
      sampled$folds <- r3_grouped_folds(sampled$rows, event, spec$ridge_inner_folds)
    } else {
      sampled <- r3_draw_sample(stream, event, spec$ridge_inner_folds)
    }
    rows <- sampled$rows
    oob <- sampled$oob
    row$train_rows <- length(rows)
    row$train_unique <- length(unique(rows))
    row$train_unique_events <- as.integer(sum(event[unique(rows)]))
    row$oob_n <- length(oob)
    row$oob_events <- as.integer(sum(event[oob]))
    fit <- fit_fun(cohort, rows, r3_normal_keep(cohort, oob), sampled$folds, spec)
    row <- r3_fill_fit(row, fit)
    predictions <- list(lp = fit$lp, risk3 = fit$risk3, rows = rows, oob = oob)
    row <- r3_fill_scores(row, "boot", r3_score_set(time, event, fit$lp, fit$risk3, rows, spec$horizon), spec)
    row <- r3_fill_scores(row, "orig", r3_score_set(time, event, fit$lp, fit$risk3, seq_len(n), spec$horizon), spec)
    supported <- TRUE
    if (length(oob)) {
      oob_scores <- r3_score_set(time, event, fit$lp, fit$risk3, oob, spec$horizon)
      row <- r3_fill_scores(row, "oob", oob_scores, spec)
      row$oob_events_by_horizon <- oob_scores$events_by_horizon
      row$oob_censor_survival <- oob_scores$censor_survival
      row$oob_max_weight <- oob_scores$max_weight
      supported <- isTRUE(oob_scores$supported)
      row$ipcw_supported <- as.integer(supported)
    }
    row$status <- if (supported) "ok" else "brier_unsupported"
    row$reason <- if (supported) "" else "OOB censoring support vanishes by the horizon"
    row
  }, error = function(e) {
    row$status <- "failed"
    row$reason <- gsub("[\r\n]+", " ", conditionMessage(e))
    row
  })
  list(row = row, predictions = predictions)
}

# ---- checkpoints ----------------------------------------------------------------

r3_draw_path <- function(directory, draw) file.path(directory, sprintf("draw_%03d.rds", draw))

r3_read_record <- function(path, key) {
  if (!file.exists(path)) return(NULL)
  record <- tryCatch(readRDS(path), error = function(e) NULL)
  if (!is.list(record) || !identical(record$key, key)) NULL else record
}

# Runs or reuses one draw. Records are written atomically; a record whose key
# differs in any respect (spec, inputs, sources, versions, cohort, stream) is refitted.
r3_do_draw <- function(cohort, draw, stream, spec, key, directory, fit_fun = r3_fit_pipeline,
                       pause = 30) {
  path <- r3_draw_path(directory, draw)
  draw_key <- c(key, list(draw = draw, stream = stream))
  record <- r3_read_record(path, draw_key)
  if (!is.null(record)) return(list(draw = draw, status = record$row$status, seconds = record$seconds,
                                    reused = TRUE, faults = 0L))
  faults <- 0L
  repeat {
    started <- proc.time()[["elapsed"]]
    result <- r3_run_draw(cohort, draw, stream, spec, fit_fun)
    seconds <- proc.time()[["elapsed"]] - started
    fault <- result$row$status == "failed" && grepl(spec$runtime_fault_pattern, result$row$reason)
    if (!fault) break
    faults <- faults + 1L
    log_path <- file.path(directory, "runtime_faults.csv")
    utils::write.table(data.frame(time = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"), draw = draw,
                                  attempt = faults, pid = Sys.getpid(), reason = result$row$reason),
                       log_path, sep = ",", row.names = FALSE, append = file.exists(log_path),
                       col.names = !file.exists(log_path))
    if (faults > spec$runtime_retries) {
      result$row$reason <- paste0("runtime_fault after ", faults, " attempts: ", result$row$reason)
      break
    }
    invisible(gc())
    Sys.sleep(pause)
  }
  record <- list(key = draw_key, row = result$row, predictions = result$predictions,
                 seconds = seconds, runtime_faults = faults)
  r2_write_atomic(record, path)
  list(draw = draw, status = record$row$status, seconds = record$seconds, reused = FALSE, faults = faults)
}

# ---- estimators ------------------------------------------------------------------

# Efron-Tibshirani .632+ on a loss (lower is better), with no-information loss gamma.
r3_632plus_loss <- function(apparent, oob, gamma) {
  if (!all(is.finite(c(apparent, oob, gamma)))) return(NA_real_)
  oob_capped <- min(oob, gamma)
  rate <- if (oob_capped > apparent && gamma > apparent) (oob_capped - apparent) / (gamma - apparent) else 0
  weight <- 0.632 / (1 - 0.368 * rate)
  (1 - weight) * apparent + weight * oob_capped
}

# Point estimates and intervals for one contrast (arm minus clinical) on one
# metric. `draws` holds valid bootstrap rows, `full` the draw-0 row.
r3_contrast <- function(full, draws, arm, metric, gamma, spec) {
  col <- function(set, a) paste0(set, "_", a, "_", metric)
  delta <- function(data, set) data[[col(set, arm)]] - data[[col(set, "clinical")]]
  apparent <- delta(full, "orig")
  d_boot <- delta(draws, "boot")
  d_orig <- delta(draws, "orig")
  d_oob <- delta(draws, "oob")
  b <- nrow(draws)
  optimism <- mean(d_boot - d_orig)
  harrell <- apparent - optimism
  est632 <- 0.368 * apparent + 0.632 * mean(d_oob)
  per_arm_plus <- function(a) {
    app <- full[[col("orig", a)]]
    oob <- mean(draws[[col("oob", a)]])
    if (metric == "c") 1 - r3_632plus_loss(1 - app, 1 - oob, 0.5)
    else r3_632plus_loss(app, oob, gamma[[a]])
  }
  est632plus <- per_arm_plus(arm) - per_arm_plus("clinical")
  alpha <- (1 - spec$interval_level) / 2
  boot_q <- stats::quantile(d_boot, c(alpha, 1 - alpha), names = FALSE, type = 7)
  oob_q <- stats::quantile(d_oob, c(alpha, 1 - alpha), names = FALSE, type = 7)
  shifted <- function(estimate) boot_q - (apparent - estimate)
  rows <- list(
    list("apparent", apparent, NA, NA, "none", NA),
    list("harrell_optimism_corrected", harrell, shifted(harrell)[1], shifted(harrell)[2],
         "location_shifted_bootstrap_percentile", stats::sd(d_boot - d_orig) / sqrt(b)),
    list("bootstrap_632", est632, shifted(est632)[1], shifted(est632)[2],
         "location_shifted_bootstrap_percentile", NA),
    list("bootstrap_632plus", est632plus, shifted(est632plus)[1], shifted(est632plus)[2],
         "location_shifted_bootstrap_percentile", NA),
    list("oob_mean", mean(d_oob), oob_q[1], oob_q[2], "oob_percentile_sensitivity_range_not_ci",
         stats::sd(d_oob) / sqrt(b))
  )
  do.call(rbind, lapply(rows, function(r) data.frame(
    contrast = paste0(arm, "_minus_clinical"), metric = metric, estimator = r[[1]],
    estimate = r[[2]], interval_low = r[[3]], interval_high = r[[4]], interval_type = r[[5]],
    monte_carlo_se = r[[6]], optimism = optimism, valid_draws = b,
    oob_draws_above_zero = sum(d_oob > 0), oob_median = stats::median(d_oob),
    stringsAsFactors = FALSE)))
}

r3_summarize <- function(rows, gamma, spec) {
  full <- rows[rows$draw == 0L, , drop = FALSE]
  boot <- rows[rows$draw > 0L, , drop = FALSE]
  planned <- nrow(boot)
  if (nrow(full) != 1L || full$status != "ok") stop("The full-cohort fit failed: ", full$reason[1])
  out <- list()
  for (arm in setdiff(spec$arms, "clinical")) {
    for (metric in c("c", "brier3")) {
      needed <- c(outer(c("boot", "orig", "oob"), c(arm, "clinical"), function(s, a) paste0(s, "_", a, "_", metric)))
      ok <- boot$status == "ok" & Reduce(`&`, lapply(needed, function(n) is.finite(boot[[n]])))
      valid <- boot[ok, , drop = FALSE]
      reported <- nrow(valid) >= 2L && nrow(valid) / planned >= spec$min_valid_fraction
      if (reported) {
        piece <- r3_contrast(full, valid, arm, metric, gamma, spec)
      } else {
        piece <- data.frame(contrast = paste0(arm, "_minus_clinical"), metric = metric,
                            estimator = "not_reported", estimate = NA_real_, interval_low = NA_real_,
                            interval_high = NA_real_, interval_type = "fewer_than_min_valid_draws",
                            monte_carlo_se = NA_real_, optimism = NA_real_, valid_draws = nrow(valid),
                            oob_draws_above_zero = NA_integer_, oob_median = NA_real_)
      }
      piece$planned_draws <- planned
      piece$role <- if (arm == "hydra" && metric == "c") "primary" else "secondary"
      out[[length(out) + 1L]] <- piece
    }
  }
  summary <- do.call(rbind, out)
  summary$seed <- spec$seed
  summary$spec_version <- spec$version
  summary
}

r3_arm_summary <- function(rows, spec) {
  full <- rows[rows$draw == 0L, , drop = FALSE]
  boot <- rows[rows$draw > 0L & rows$status == "ok", , drop = FALSE]
  do.call(rbind, lapply(spec$arms, function(arm) do.call(rbind, lapply(c("c", "brier3"), function(metric) {
    value <- function(set, data) data[[paste0(set, "_", arm, "_", metric)]]
    data.frame(arm = arm, metric = metric, apparent = value("orig", full),
               mean_boot = mean(value("boot", boot)), mean_orig = mean(value("orig", boot)),
               mean_oob = mean(value("oob", boot)), valid_draws = nrow(boot), stringsAsFactors = FALSE)
  }))))
}

r3_selection_table <- function(rows, symbols) {
  full_gene <- rows$hydra_gene[rows$draw == 0L]
  boot <- rows[rows$draw > 0L & rows$status == "ok", , drop = FALSE]
  gene <- ifelse(is.na(boot$hydra_gene), "none", boot$hydra_gene)
  counts <- table(gene)
  ids <- names(counts)
  symbol <- symbols$SYMBOL[match(sub("\\..*$", "", ids), symbols$ENSEMBL)]
  out <- data.frame(hydra_gene = ids, symbol = ifelse(ids == "none", NA_character_, symbol),
                    draws_selected = as.integer(counts), valid_draws = nrow(boot),
                    selected_in_full_cohort_fit = ids == ifelse(is.na(full_gene), "none", full_gene),
                    stringsAsFactors = FALSE)
  if (!any(out$selected_in_full_cohort_fit)) {
    fg <- ifelse(is.na(full_gene), "none", full_gene)
    out <- rbind(out, data.frame(hydra_gene = fg,
                                 symbol = if (fg == "none") NA_character_ else
                                   symbols$SYMBOL[match(sub("\\..*$", "", fg), symbols$ENSEMBL)],
                                 draws_selected = 0L, valid_draws = nrow(boot),
                                 selected_in_full_cohort_fit = TRUE))
  }
  out[order(-out$draws_selected, out$hydra_gene, method = "radix"), , drop = FALSE]
}

r3_round <- function(data) {
  numeric <- vapply(data, is.double, logical(1))
  data[numeric] <- lapply(data[numeric], signif, digits = 12)
  data
}
