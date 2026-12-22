# Reduced TCGA clinical versus clinical-plus-ridge refit (Round 2, package A).
# Rows handed to a fit may repeat a patient. Every fitted quantity depends on
# those rows alone, and held-out patients are only ever transformed and scored.
# Callers attach survival. Needs tcga_metadata.R and patient_samples.R.

r2_spec <- function() {
  list(
    version = "r2-refit-1.1",
    seed = 2026122101L,
    planned_draws = 250L,
    horizon = 1095,
    min_count = 10,
    min_fraction = 0.10,
    max_genes = 500L,
    lambda = 10^seq(1, -3, length.out = 12L),
    inner_folds = 3L,
    ties = "efron",
    baseline = "efron cumulative hazard at the fitted training linear predictor",
    kkt_tolerance = 1e-8,
    max_newton = 60L,
    min_valid_fraction = 0.95,
    levels = list(
      sex = c("female", "male"),
      stage = c("Stage I", "Stage II", "Stage III", "Stage IV"),
      grade = c("High grade", "Low grade")
    )
  )
}

# ---- inputs -----------------------------------------------------------------

r2_check_inputs <- function(paths, manifest_path) {
  manifest <- utils::read.csv(manifest_path, stringsAsFactors = FALSE)
  row <- match(paths, manifest$path)
  if (anyNA(row)) stop("Input is missing from the manifest: ", paths[is.na(row)][1])
  observed <- unname(tools::md5sum(paths))
  differs <- is.na(observed) | tolower(observed) != tolower(manifest$md5[row])
  if (any(differs)) stop("Input hash differs from the manifest: ", paste(paths[differs], collapse = ", "))
  stats::setNames(observed, paths)
}

# Endpoint and covariates follow stage 31. Factor levels are fixed here so that a
# draw cannot redefine them.
r2_clinical <- function(clinical, levels) {
  grade <- normalize_grade(clinical$tumor_grade)
  out <- data.frame(
    patient_barcode = clinical$submitter_id,
    os_time = clinical$os_time,
    os_event = clinical$os_event,
    age = suppressWarnings(as.numeric(clinical$age_at_diagnosis)) / 365.25,
    sex = clinical$gender,
    stage = normalize_stage(clinical$ajcc_pathologic_stage),
    grade = ifelse(grade %in% c("G1", "G2"), "Low grade",
                   ifelse(grade %in% c("G3", "G4"), "High grade", NA_character_)),
    stringsAsFactors = FALSE
  )
  for (name in names(levels)) {
    if (!all(out[[name]] %in% c(levels[[name]], NA))) stop("Unexpected level in ", name, ".")
    out[[name]] <- factor(out[[name]], levels = levels[[name]])
  }
  out
}

r2_load_cohort <- function(se_path, clinical_path, spec) {
  # A checksum warning while decompressing means the counts cannot be trusted.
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
  meta <- meta[meta$code %in% "TP", ]
  if (!all(meta$sample_type == "Primary Tumor")) stop("A selected sample is not a primary tumor.")
  clinical <- r2_clinical(as.data.frame(readr::read_csv(clinical_path, show_col_types = FALSE)),
                          spec$levels)
  patients <- merge(meta[c("patient_barcode", "sample_barcode")], clinical, by = "patient_barcode")
  patients <- patients[is.finite(patients$os_time) & patients$os_time > 0 &
                         patients$os_event %in% c(0L, 1L) & is.finite(patients$age) &
                         !is.na(patients$sex) & !is.na(patients$stage) & !is.na(patients$grade), ]
  patients <- patients[order(patients$patient_barcode, method = "radix"), ]
  rownames(patients) <- NULL
  r2_make_cohort(patients, counts[, patients$sample_barcode, drop = FALSE], spec)
}

# Genes that no eligible patient expresses at the count threshold can never pass
# a training filter, so dropping them saves memory without changing any fit.
r2_make_cohort <- function(patients, counts, spec) {
  if (ncol(counts) != nrow(patients)) stop("Counts and patients differ.")
  if (anyDuplicated(patients$patient_barcode)) stop("A patient is present twice.")
  if (is.null(rownames(counts)) || anyDuplicated(rownames(counts))) stop("Gene IDs must be unique.")
  if (anyNA(counts) || any(counts < 0)) stop("Counts must be complete and nonnegative.")
  library_total <- colSums(counts)
  if (any(library_total <= 0)) stop("A sample has no counts.")
  kept <- counts[rowSums(counts >= spec$min_count) > 0, , drop = FALSE]
  colnames(kept) <- patients$patient_barcode
  list(patients = patients,
       detected = kept >= spec$min_count,
       log_cpm = log2(1 + sweep(kept, 2, library_total / 1e6, "/")),
       genes_measured = nrow(counts))
}

# Identifies the matrix actually held in memory, which the input file hash cannot.
r2_cohort_digest <- function(cohort) {
  parts <- list(cohort$patients, cohort$log_cpm, cohort$detected)
  vapply(parts, function(part) {
    unname(tools::md5sum(bytes = serialize(part, NULL, version = 3L)))
  }, character(1))
}

# ---- training-only preprocessing ---------------------------------------------

r2_model_matrix <- function(patients) {
  stats::model.matrix(~ age + sex + stage + grade, data = patients,
                      contrasts.arg = list(sex = "contr.treatment", stage = "contr.treatment",
                                           grade = "contr.treatment"))
}

# Keep a column only if it adds rank to the intercept and the columns before it.
r2_independent_columns <- function(x, tolerance = 1e-9) {
  basis <- matrix(1 / sqrt(nrow(x)), nrow(x), 1L)
  keep <- character()
  for (name in setdiff(colnames(x), "(Intercept)")) {
    value <- x[, name]
    residual <- value - drop(basis %*% crossprod(basis, value))
    residual <- residual - drop(basis %*% crossprod(basis, residual))
    size <- sqrt(sum(residual^2))
    if (size > tolerance * max(1, sqrt(sum(value^2)))) {
      basis <- cbind(basis, residual / size)
      keep <- c(keep, name)
    }
  }
  keep
}

r2_fit_preprocess <- function(cohort, rows, spec) {
  unique_rows <- sort(unique(rows))
  copies <- tabulate(match(rows, unique_rows), length(unique_rows))
  n <- length(rows)

  detected <- drop(cohort$detected[, unique_rows, drop = FALSE] %*% copies)
  passing <- which(detected >= spec$min_fraction * n - 1e-9)
  x <- cohort$log_cpm[passing, unique_rows, drop = FALSE]
  center <- drop(x %*% copies) / n
  variance <- drop((x - center)^2 %*% copies) / (n - 1)
  usable <- which(variance > 1e-12)
  if (length(usable) == 0L) stop("No gene passed the training filter.")
  ranked <- usable[order(-variance[usable], rownames(x)[usable], method = "radix")]
  chosen <- ranked[seq_len(min(spec$max_genes, length(ranked)))]

  training <- cohort$patients[rows, , drop = FALSE]
  design <- r2_model_matrix(training)
  columns <- r2_independent_columns(design)
  absent <- unlist(lapply(names(spec$levels), function(name) {
    missing <- setdiff(spec$levels[[name]], as.character(training[[name]]))
    if (length(missing)) paste0(name, "=", missing)
  }))
  list(
    genes = rownames(x)[chosen],
    gene_center = unname(center[chosen]),
    gene_scale = unname(sqrt(variance[chosen])),
    genes_passing = length(passing),
    age_center = mean(training$age),
    age_scale = if ("age" %in% columns) stats::sd(training$age) else 1,
    clinical_columns = columns,
    absent_levels = as.character(absent),
    dropped_columns = setdiff(colnames(design), c("(Intercept)", columns))
  )
}

r2_apply_preprocess <- function(prep, cohort, rows) {
  patients <- cohort$patients[rows, , drop = FALSE]
  patients$age <- (patients$age - prep$age_center) / prep$age_scale
  clinical <- r2_model_matrix(patients)[, prep$clinical_columns, drop = FALSE]
  genes <- (cohort$log_cpm[prep$genes, rows, drop = FALSE] - prep$gene_center) / prep$gene_scale
  dimnames(clinical) <- list(NULL, prep$clinical_columns)
  list(clinical = clinical, genes = unname(t(genes)))
}

# An unpenalized clinical coefficient has no finite optimum when its level, or the
# reference level, has no death in the training rows. Both arms share these columns,
# so every inner and final fit is checked before it starts. Copies of a patient are
# counted once, as the grouped folds keep them together.
r2_check_levels <- function(patients, rows, levels, fit) {
  training <- patients[sort(unique(rows)), , drop = FALSE]
  problems <- unlist(lapply(names(levels), function(name) {
    value <- as.character(training[[name]])
    present <- vapply(levels[[name]], function(level) sum(value == level), numeric(1))
    deaths <- vapply(levels[[name]], function(level) sum(training$os_event[value == level]), numeric(1))
    bad <- deaths == 0
    if (any(bad)) sprintf("%s=%s (%d distinct patients)", name, levels[[name]][bad], present[bad])
  }))
  if (length(problems)) {
    stop("level_without_death in the ", fit, ": ", paste(problems, collapse = "; "), call. = FALSE)
  }
  invisible(TRUE)
}

# ---- Efron partial likelihood -------------------------------------------------

# One row per death. Deaths tied at a time share a risk set, and the l-th of d
# tied deaths (l = 0..d-1) removes the fraction l/d of the tied deaths' weight.
r2_efron_rows <- function(time, event) {
  if (!any(event == 1)) stop("No event in the training rows.")
  death_times <- sort(unique(time[event == 1]))
  rows <- lapply(death_times, function(t) {
    died <- time == t & event == 1
    d <- sum(died)
    outer(seq_len(d) - 1, seq_along(time), function(l, i) (time[i] >= t) - (l / d) * died[i])
  })
  list(weights = do.call(rbind, rows),
       time = rep(death_times, vapply(rows, nrow, integer(1))))
}

r2_efron_cumhaz <- function(time, event, lp, horizon) {
  efron <- r2_efron_rows(time, event)
  sum(1 / drop(efron$weights %*% exp(lp))[efron$time <= horizon])
}

# Minimize -loglik / n + lambda / 2 * sum(b[penalized]^2) by damped Newton steps.
r2_newton_cox <- function(x, event, efron, lambda, penalized, start, spec) {
  n <- nrow(x)
  ridge <- lambda * penalized
  death_sum <- drop(crossprod(x, event))
  objective <- function(b) {
    eta <- drop(x %*% b)
    shift <- max(eta)
    value <- -(sum((eta - shift) * event) -
                 sum(log(drop(efron$weights %*% exp(eta - shift))))) / n + sum(ridge * b^2) / 2
    if (is.finite(value)) value else Inf
  }
  b <- start
  value <- objective(b)
  for (iteration in seq_len(spec$max_newton)) {
    eta <- drop(x %*% b)
    share <- sweep(efron$weights, 2, exp(eta - max(eta)), "*")
    share <- share / rowSums(share)
    mass <- colSums(share)
    gradient <- -(death_sum - drop(crossprod(x, mass))) / n + ridge * b
    kkt <- max(abs(gradient))
    if (!is.finite(kkt)) stop("The Cox gradient is not finite.")
    if (kkt < spec$kkt_tolerance) return(list(b = b, kkt = kkt, iterations = iteration - 1L))
    hessian <- (crossprod(x * sqrt(mass)) - crossprod(share %*% x)) / n
    diag(hessian) <- diag(hessian) + ridge
    root <- chol(hessian)
    step <- -backsolve(root, forwardsolve(t(root), gradient))
    size <- 1
    repeat {
      candidate <- b + size * step
      candidate_value <- objective(candidate)
      # Allow rounding-level increases so the last steps are not rejected.
      if (candidate_value <= value + 1e-12 * max(1, abs(value))) break
      size <- size / 2
      if (size < 1e-8) stop("Newton step halving failed.")
    }
    b <- candidate
    value <- candidate_value
  }
  stop("Newton iterations did not converge.")
}

# Ridge penalties are unchanged by rotation, so genes are replaced by their scores
# on the right singular vectors of the training rows. This is exact, and leaves at
# most (unique patients - 1) penalized columns.
r2_fit_ridge <- function(design, time, event, lambda, spec) {
  if (is.unsorted(rev(lambda))) stop("Lambda must be decreasing.")
  decomposition <- svd(design$genes[!duplicated(design$genes), , drop = FALSE], nu = 0)
  rank <- sum(decomposition$d > decomposition$d[1] * 1e-9)
  rotation <- decomposition$v[, seq_len(rank), drop = FALSE]
  clinical_center <- colMeans(design$clinical)
  x <- cbind(sweep(design$clinical, 2, clinical_center), design$genes %*% rotation)
  n_clinical <- ncol(design$clinical)
  penalized <- rep(c(0, 1), c(n_clinical, rank))
  efron <- r2_efron_rows(time, event)
  b <- numeric(ncol(x))
  fits <- lapply(lambda, function(value) {
    fit <- r2_newton_cox(x, event, efron, value, penalized, b, spec)
    b <<- fit$b
    fit
  })
  coefficients <- vapply(fits, `[[`, numeric(ncol(x)), "b")
  dim(coefficients) <- c(ncol(x), length(lambda))
  list(
    clinical = coefficients[seq_len(n_clinical), , drop = FALSE],
    genes = rotation %*% coefficients[-seq_len(n_clinical), , drop = FALSE],
    kkt = max(vapply(fits, `[[`, numeric(1), "kkt"))
  )
}

r2_ridge_lp <- function(fit, design) {
  design$clinical %*% fit$clinical + design$genes %*% fit$genes
}

r2_fit_clinical <- function(design, time, event) {
  notes <- character()
  fit <- withCallingHandlers(
    survival::coxph(survival::Surv(time, event) ~ design$clinical, ties = "efron"),
    warning = function(w) {
      notes <<- c(notes, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  if (any(grepl("did not converge", notes))) stop("The clinical Cox fit did not converge.")
  coefficients <- unname(stats::coef(fit))
  if (any(!is.finite(coefficients))) stop("A clinical coefficient is not finite.")
  list(coefficients = coefficients, notes = notes)
}

# ---- evaluation ---------------------------------------------------------------

r2_pairs <- function(time, event, lp) {
  counted <- survival::concordance(survival::Surv(time, event) ~ lp, reverse = TRUE)$count
  pairs <- sum(counted[c("concordant", "discordant", "tied.x")])
  c(credit = unname(counted["concordant"] + counted["tied.x"] / 2), pairs = pairs)
}

# Same convention as analysis/risk_audit.py: uncapped weights, the exact left
# limit for deaths, and zero weight for patients censored at or before the horizon.
r2_ipcw <- function(time, event, horizon) {
  g <- 1
  observed <- 1
  weight <- numeric(length(time))
  target <- as.integer(time <= horizon & event == 1)
  for (t in sort(unique(time[time <= horizon]))) {
    at_risk <- sum(time >= t)
    died <- time == t & event == 1
    weight[died] <- 1 / g
    observed <- observed * (1 - sum(died) / at_risk)
    g <- g * (1 - sum(time == t & event == 0) / at_risk)
  }
  weight[time > horizon] <- 1 / g
  list(target = target, weight = weight, censor_survival = g,
       supported = g > 0 && (observed == 0 || any(time >= horizon)))
}

r2_brier <- function(ipcw, risk) {
  if (!ipcw$supported) return(NA_real_)
  mean(ipcw$weight * (ipcw$target - risk)^2)
}

# ---- resampling ---------------------------------------------------------------

# Patients are dealt within event status to the fold holding the fewest rows of
# that status, most frequently drawn patients first. Copies never separate.
r2_grouped_folds <- function(rows, event, k) {
  patients <- sort(unique(rows))
  copies <- tabulate(match(rows, patients), length(patients))
  fold <- integer(length(patients))
  for (status in c(1, 0)) {
    members <- which(event[patients] == status)
    members <- members[sample.int(length(members))]
    members <- members[order(-copies[members], method = "radix")]
    load <- numeric(k)
    for (i in members) {
      fold[i] <- which.min(load)
      load[fold[i]] <- load[fold[i]] + copies[i]
    }
  }
  fold[match(rows, patients)]
}

r2_draw_streams <- function(seed, draws) {
  old_kind <- RNGkind()
  old_seed <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (!is.null(old_seed)) assign(".Random.seed", old_seed, envir = globalenv())
  })
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  set.seed(seed)
  streams <- vector("list", draws)
  current <- get(".Random.seed", envir = globalenv())
  for (i in seq_len(draws)) {
    streams[[i]] <- current
    current <- parallel::nextRNGStream(current)
  }
  streams
}

r2_draw_sample <- function(stream, event, k) {
  assign(".Random.seed", stream, envir = globalenv())
  n <- length(event)
  rows <- sort(sample.int(n, n, replace = TRUE))
  list(rows = rows, folds = r2_grouped_folds(rows, event, k),
       oob = setdiff(seq_len(n), rows))
}

# Everything learned from one draw. Only training rows of the cohort are read.
r2_fit_draw <- function(cohort, rows, folds, spec) {
  time <- cohort$patients$os_time
  event <- cohort$patients$os_event
  tuning <- matrix(0, 2L, length(spec$lambda))
  inner_dropped <- 0L
  kkt <- 0
  for (fold in seq_len(spec$inner_folds)) {
    train <- rows[folds != fold]
    held <- rows[folds == fold]
    if (length(intersect(train, held))) stop("A patient crosses the inner folds.")
    r2_check_levels(cohort$patients, train, spec$levels, sprintf("inner fit holding out fold %d", fold))
    prep <- r2_fit_preprocess(cohort, train, spec)
    inner_dropped <- inner_dropped + (length(prep$dropped_columns) > 0L)
    path <- r2_fit_ridge(r2_apply_preprocess(prep, cohort, train), time[train], event[train],
                         spec$lambda, spec)
    kkt <- max(kkt, path$kkt)
    lp <- r2_ridge_lp(path, r2_apply_preprocess(prep, cohort, held))
    tuning <- tuning + apply(lp, 2, function(score) r2_pairs(time[held], event[held], score))
  }
  inner_c <- tuning[1, ] / tuning[2, ]
  best <- which.max(inner_c)  # first maximum, hence the larger lambda on ties

  r2_check_levels(cohort$patients, rows, spec$levels, "final fit")
  prep <- r2_fit_preprocess(cohort, rows, spec)
  design <- r2_apply_preprocess(prep, cohort, rows)
  clinical <- r2_fit_clinical(design, time[rows], event[rows])
  ridge <- r2_fit_ridge(design, time[rows], event[rows], spec$lambda[best], spec)
  baseline <- function(lp) r2_efron_cumhaz(time[rows], event[rows], lp, spec$horizon)
  list(
    prep = prep,
    clinical = clinical,
    ridge = ridge,
    clinical_cumhaz = baseline(drop(design$clinical %*% clinical$coefficients)),
    ridge_cumhaz = baseline(drop(r2_ridge_lp(ridge, design))),
    lambda_index = best,
    inner_c = inner_c,
    inner_pairs = tuning[2, best],
    inner_dropped = inner_dropped,
    kkt = max(kkt, ridge$kkt)
  )
}

r2_predict_draw <- function(fit, cohort, rows) {
  design <- r2_apply_preprocess(fit$prep, cohort, rows)
  out <- data.frame(clinical_lp = drop(design$clinical %*% fit$clinical$coefficients),
                    ridge_lp = drop(r2_ridge_lp(fit$ridge, design)))
  out$clinical_risk <- 1 - exp(-fit$clinical_cumhaz * exp(out$clinical_lp))
  out$ridge_risk <- 1 - exp(-fit$ridge_cumhaz * exp(out$ridge_lp))
  if (any(!is.finite(as.matrix(out)))) stop("A held-out prediction is not finite.")
  out
}

r2_empty_row <- function() {
  data.frame(
    draw = NA_integer_, status = NA_character_, reason = NA_character_, rng_stream = NA_character_,
    train_rows = NA_integer_, train_unique = NA_integer_, train_event_rows = NA_integer_,
    train_unique_events = NA_integer_, oob_n = NA_integer_, oob_events = NA_integer_,
    horizon_days = NA_real_, oob_events_by_horizon = NA_integer_,
    oob_followed_past_horizon = NA_integer_, oob_censored_by_horizon = NA_integer_,
    oob_censor_survival = NA_real_, oob_max_weight = NA_real_, ipcw_supported = NA_integer_,
    genes_passing_filter = NA_integer_, genes_retained = NA_integer_, lambda = NA_real_,
    lambda_index = NA_integer_, inner_pairs = NA_real_, inner_c = NA_real_,
    max_kkt = NA_real_, absent_levels = NA_character_, dropped_columns = NA_character_,
    inner_fits_with_dropped_columns = NA_integer_, clinical_fit_notes = NA_character_,
    oob_pairs = NA_real_, clinical_c = NA_real_, ridge_c = NA_real_, delta_c = NA_real_,
    clinical_brier3 = NA_real_, ridge_brier3 = NA_real_, delta_brier3 = NA_real_,
    stringsAsFactors = FALSE
  )
}

r2_run_draw <- function(cohort, draw, stream, spec) {
  time <- cohort$patients$os_time
  event <- cohort$patients$os_event
  row <- r2_empty_row()
  row$draw <- draw
  row$rng_stream <- paste(stream[-1], collapse = " ")
  tryCatch({
    sampled <- r2_draw_sample(stream, event, spec$inner_folds)
    rows <- sampled$rows
    oob <- sampled$oob
    ipcw <- r2_ipcw(time[oob], event[oob], spec$horizon)
    row$train_rows <- length(rows)
    row$train_unique <- length(unique(rows))
    row$train_event_rows <- as.integer(sum(event[rows]))
    row$train_unique_events <- as.integer(sum(event[unique(rows)]))
    row$oob_n <- length(oob)
    row$oob_events <- as.integer(sum(event[oob]))
    row$horizon_days <- spec$horizon
    row$oob_events_by_horizon <- sum(ipcw$target)
    row$oob_followed_past_horizon <- sum(time[oob] > spec$horizon)
    row$oob_censored_by_horizon <- sum(time[oob] <= spec$horizon & event[oob] == 0)
    row$oob_censor_survival <- ipcw$censor_survival
    row$oob_max_weight <- max(ipcw$weight)
    row$ipcw_supported <- as.integer(ipcw$supported)

    fit <- r2_fit_draw(cohort, rows, sampled$folds, spec)
    row$genes_passing_filter <- fit$prep$genes_passing
    row$genes_retained <- length(fit$prep$genes)
    row$lambda <- spec$lambda[fit$lambda_index]
    row$lambda_index <- fit$lambda_index
    row$inner_pairs <- fit$inner_pairs
    row$inner_c <- fit$inner_c[fit$lambda_index]
    row$max_kkt <- fit$kkt
    row$absent_levels <- paste(fit$prep$absent_levels, collapse = ";")
    row$dropped_columns <- paste(fit$prep$dropped_columns, collapse = ";")
    row$inner_fits_with_dropped_columns <- fit$inner_dropped
    row$clinical_fit_notes <- paste(fit$clinical$notes, collapse = ";")

    risk <- r2_predict_draw(fit, cohort, oob)
    clinical <- r2_pairs(time[oob], event[oob], risk$clinical_lp)
    ridge <- r2_pairs(time[oob], event[oob], risk$ridge_lp)
    if (clinical["pairs"] != ridge["pairs"] || clinical["pairs"] == 0) {
      stop("The two arms do not share comparable pairs.")
    }
    row$oob_pairs <- unname(clinical["pairs"])
    row$clinical_c <- unname(clinical["credit"] / clinical["pairs"])
    row$ridge_c <- unname(ridge["credit"] / ridge["pairs"])
    row$delta_c <- row$ridge_c - row$clinical_c
    row$clinical_brier3 <- r2_brier(ipcw, risk$clinical_risk)
    row$ridge_brier3 <- r2_brier(ipcw, risk$ridge_risk)
    row$delta_brier3 <- row$ridge_brier3 - row$clinical_brier3
    row$status <- if (ipcw$supported) "ok" else "brier_unsupported"
    row$reason <- if (ipcw$supported) "" else "OOB censoring support vanishes by the horizon"
    row
  }, error = function(e) {
    row$status <- "failed"
    row$reason <- gsub("[\r\n]+", " ", conditionMessage(e))
    row
  })
}

# ---- checkpoints --------------------------------------------------------------

r2_write_atomic <- function(object, path) {
  temporary <- paste0(path, ".tmp")
  saveRDS(object, temporary)
  if (!file.rename(temporary, path)) stop("Could not move a draw record into place: ", path)
}

r2_read_record <- function(path, key) {
  if (!file.exists(path)) return(NULL)
  record <- tryCatch(readRDS(path), error = function(e) NULL)
  if (!is.list(record) || !identical(record$key, key)) NULL else record
}

r2_run_draws <- function(cohort, streams, spec, key, directory,
                         run = r2_run_draw, progress = function(...) NULL) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  lapply(seq_along(streams), function(draw) {
    path <- file.path(directory, sprintf("draw_%03d.rds", draw))
    draw_key <- c(key, list(draw = draw, stream = streams[[draw]]))
    record <- r2_read_record(path, draw_key)
    reused <- !is.null(record)
    if (!reused) {
      started <- proc.time()[["elapsed"]]
      row <- run(cohort, draw, streams[[draw]], spec)
      record <- list(key = draw_key, row = row, seconds = proc.time()[["elapsed"]] - started)
      r2_write_atomic(record, path)
    }
    progress(draw, record$row$status, record$seconds, reused)
    c(record[c("row", "seconds")], reused = reused)
  })
}

# ---- summary ------------------------------------------------------------------

r2_summarize <- function(draws, spec) {
  roles <- c(delta_c = "primary", delta_brier3 = "secondary", clinical_c = "arm", ridge_c = "arm",
             clinical_brier3 = "arm", ridge_brier3 = "arm", train_unique = "descriptor",
             train_unique_events = "descriptor", oob_n = "descriptor", oob_events = "descriptor",
             oob_events_by_horizon = "descriptor", oob_pairs = "descriptor",
             oob_censor_survival = "descriptor", oob_max_weight = "descriptor",
             genes_passing_filter = "descriptor", genes_retained = "descriptor",
             lambda = "descriptor", max_kkt = "descriptor")
  do.call(rbind, lapply(names(roles), function(name) {
    values <- draws[[name]][is.finite(draws[[name]])]
    n <- length(values)
    reported <- n > 1L && n / nrow(draws) >= spec$min_valid_fraction
    limits <- if (reported) stats::quantile(values, c(0.025, 0.975), names = FALSE, type = 7) else c(NA, NA)
    paired <- roles[[name]] %in% c("primary", "secondary")
    data.frame(
      metric = name, role = roles[[name]], planned_draws = nrow(draws), valid_draws = n,
      interval_reported = as.integer(reported),
      mean = if (n) mean(values) else NA_real_,
      median = if (n) stats::median(values) else NA_real_,
      sd = if (n > 1L) stats::sd(values) else NA_real_,
      percentile_2_5 = limits[1], percentile_97_5 = limits[2],
      draws_above_zero = if (paired) sum(values > 0) else NA_integer_,
      seed = spec$seed, stringsAsFactors = FALSE
    )
  }))
}
