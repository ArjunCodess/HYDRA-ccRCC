# Round 4 WP3 ("endpoints"): pathologic-M0 analysis and DSS/PFI endpoints.
# Frozen choices: analysis/r4/endpoints/PRESPEC.md. Research use only.
#
# Callers source analysis/00_config.R and analysis/functions/{io, tcga_metadata,
# patient_samples, frozen_normalization, nested_benchmark, r2_refit,
# r3_baselines_data, r3_baselines_eval, r3_full_refit}.R first and attach
# survival. Those files are read-only dependencies.

r4_spec <- function() {
  list(
    version = "r4-endpoints-1",
    seed = 2026122303L,
    repeats = 10L,
    folds = 5L,
    inner_folds = 5L,
    horizon = 1095,
    bootstrap_draws = 2000L,
    bootstrap_offset = 9L,
    min_level = 5L,
    min_events = 40L,
    min_at_risk = 10L,
    cif_horizons = c(365, 1095, 1825),
    ci = c(0.025, 0.975),
    analyses = list(m0 = list(code = 1L, endpoints = "os"),
                    endpoints = list(code = 2L, endpoints = c("dss", "pfi"))),
    endpoint_code = c(os = 0L, dss = 1L, pfi = 2L),
    arms = c("clinical", "richer", "hydra", "ridge"),
    runtime_fault_pattern = paste(c("cannot allocate", "std::bad_alloc", "could not allocate",
                                    "cannot change value of locked binding", "embedded nul",
                                    "invalid or incomplete compressed data",
                                    "default method not implemented for type 'expression'",
                                    "must be one of \"cast\" or \"error\"",
                                    "'arg' must be NULL or a character vector"), collapse = "|"),
    runtime_retries = 5L
  )
}

# ---- endpoint table ----------------------------------------------------------

r4_number <- function(x) {
  x <- trimws(as.character(x))
  x[x %in% c("", "#N/A", "NA", "[Not Available]")] <- NA_character_
  out <- suppressWarnings(as.numeric(x))
  if (any(is.na(out) & !is.na(x))) stop("Unexpected non-numeric value in the endpoint table.")
  out
}

# One row per requested barcode, joined one-to-one from the two KIRC sheets.
r4_join_endpoints <- function(cdr, extra, barcodes) {
  for (table in list(cdr, extra)) {
    if (anyDuplicated(table$bcr_patient_barcode)) stop("Duplicate patient barcode in the endpoint table.")
    if (!all(table$type == "KIRC")) stop("A non-KIRC row is present.")
  }
  if (anyDuplicated(barcodes)) stop("Duplicate barcode requested.")
  i <- match(barcodes, cdr$bcr_patient_barcode)
  j <- match(barcodes, extra$bcr_patient_barcode)
  if (anyNA(i) || anyNA(j)) stop("A cohort patient is absent from the endpoint table.")
  a <- cdr[i, ]
  b <- extra[j, ]
  out <- data.frame(
    patient_barcode = barcodes,
    os_event_cdr = r4_number(a$OS), os_time_cdr = r4_number(a$OS.time),
    dss_flag = r4_number(a$DSS), dss_time = r4_number(a$DSS.time),
    dss_state = r4_number(b$DSS_cr), dss_time_cr = r4_number(b$DSS.time.cr),
    pfi_flag = r4_number(a$PFI), pfi_time = r4_number(a$PFI.time),
    pfi_state = r4_number(b$PFI.cr), pfi_time_cr = r4_number(b$PFI.time.cr),
    vital_status = a$vital_status, tumor_status = a$tumor_status,
    cause_of_death = a$cause_of_death, redaction = a$Redaction,
    stringsAsFactors = FALSE)
  # The two sheets must agree, so competing deaths are distinguishable.
  same <- function(x, y) identical(is.na(x), is.na(y)) && all(x[!is.na(x)] == y[!is.na(y)])
  if (!same(out$dss_flag, ifelse(is.na(out$dss_state), NA, as.numeric(out$dss_state == 1)))) {
    stop("DSS and DSS_cr disagree.")
  }
  if (!same(out$pfi_flag, ifelse(is.na(out$pfi_state), NA, as.numeric(out$pfi_state == 1)))) {
    stop("PFI and PFI.cr disagree.")
  }
  if (!same(out$dss_time, out$dss_time_cr) || !same(out$pfi_time, out$pfi_time_cr)) {
    stop("Endpoint times differ between the sheets.")
  }
  if (!all(out$dss_state %in% c(0, 1, 2, NA)) || !all(out$pfi_state %in% c(0, 1, 2, NA))) {
    stop("Unexpected competing-risk code.")
  }
  out
}

r4_eligible <- function(time, state) !is.na(time) & time > 0 & !is.na(state)

# ---- covariates --------------------------------------------------------------

r4_levels <- function() {
  list(sex = c("female", "male"), stage = c("Stage I", "Stage II", "Stage III", "Stage IV"),
       grade = c("High grade", "Low grade"), grade3 = c("G1-2", "G3", "G4"),
       pT = c("T1", "T2", "T3", "T4"), pN = c("Not N1", "N1"), pM = c("Not M1", "M1"))
}

r4_merged_label <- function(a, b) {
  first <- strsplit(a, "-", fixed = TRUE)[[1]][1]
  last <- utils::tail(strsplit(b, "-", fixed = TRUE)[[1]], 1)
  paste0(first, "-", sub("^(Stage |T)", "", last))
}

# Merge any level with fewer than `min_n` patients with the adjacent lower level
# (the next one up if it is the first). Counts only; outcomes are not read.
r4_merge_levels <- function(x, min_n) {
  x <- droplevels(x)
  repeat {
    counts <- table(x)
    small <- which(counts < min_n)
    if (!length(small) || nlevels(x) < 2L) return(x)
    i <- small[[1]]
    pair <- if (i == 1L) c(1L, 2L) else c(i - 1L, i)
    lv <- levels(x)
    label <- r4_merged_label(lv[pair[1]], lv[pair[2]])
    lv[pair] <- label
    levels(x) <- lv
  }
}

# `frame` is r3_covariate_frame() restricted to one analysis cohort.
r4_prepare_covariates <- function(frame, min_level) {
  names_ <- c("sex", "stage", "grade", "grade3", "pT", "pN", "pM")
  merged <- character()
  for (name in names_) {
    before <- levels(droplevels(frame[[name]]))
    frame[[name]] <- r4_merge_levels(frame[[name]], min_level)
    after <- levels(frame[[name]])
    if (!identical(before, after)) {
      merged <- c(merged, sprintf("%s: %s -> %s", name, paste(before, collapse = "/"),
                                  paste(after, collapse = "/")))
    }
  }
  richer <- c("age", "sex", "pT", "pN", "pM", "grade3")
  constant <- richer[vapply(richer, function(v) v != "age" && nlevels(frame[[v]]) < 2L, logical(1))]
  list(data = frame, richer_terms = setdiff(richer, constant), removed_terms = constant,
       merged = merged)
}

r4_clinical_terms <- c("age", "sex", "stage", "grade")

# ---- folds -------------------------------------------------------------------

# Patients are sorted by (primary, secondary) stratum in random order and dealt
# to folds in turn, so every stratum and every primary group is split within one.
r4_stratified_folds <- function(primary, secondary, k, seed) {
  n <- length(primary)
  if (length(secondary) != n || n < k) stop("Fold strata are misaligned.")
  if (anyNA(primary) || anyNA(secondary)) stop("Fold strata have missing values.")
  with_random_seed(seed, {
    order_ <- order(as.character(primary), as.character(secondary), stats::runif(n), method = "radix")
    labels <- sample.int(k)
    fold <- integer(n)
    fold[order_] <- labels[(seq_len(n) - 1L) %% k + 1L]
    fold
  })
}

r4_outer_folds <- function(data, analysis, repeat_id, spec) {
  code <- spec$analyses[[analysis]]$code
  primary <- if (analysis == "m0") {
    data$os_event
  } else {
    paste(ifelse(is.na(data$dss_state), "u", data$dss_state), ifelse(is.na(data$pfi_state), "u",
                                                                  as.numeric(data$pfi_state == 1)))
  }
  r4_stratified_folds(primary, data$stage, spec$folds, spec$seed + 1000L * code + repeat_id)
}

r4_inner_seed <- function(spec, analysis, endpoint, repeat_id, fold) {
  spec$seed + 100000L * spec$analyses[[analysis]]$code + 1000L * spec$endpoint_code[[endpoint]] +
    10L * repeat_id + fold
}

# ---- fits --------------------------------------------------------------------

r4_endpoint_frame <- function(data, endpoint) {
  time <- switch(endpoint, os = data$os_time_repo, dss = data$dss_time, pfi = data$pfi_time)
  state <- switch(endpoint, os = data$os_event_repo, dss = data$dss_state, pfi = data$pfi_state)
  data$os_time <- time
  # Cause-specific coding: state 2 (competing death) is censored.
  data$os_event <- ifelse(is.na(state), NA_integer_, as.integer(state == 1))
  data$eligible <- r4_eligible(time, state)
  data
}

r4_check_levels <- function(data, rows, terms, label) {
  training <- data[rows, , drop = FALSE]
  problems <- unlist(lapply(setdiff(terms, "age"), function(name) {
    value <- as.character(training[[name]])
    deaths <- vapply(levels(data[[name]]), function(l) sum(training$os_event[value == l]), numeric(1))
    if (any(deaths == 0)) sprintf("%s=%s", name, levels(data[[name]])[deaths == 0])
  }))
  if (length(problems)) {
    stop("level_without_event in the ", label, ": ", paste(problems, collapse = "; "), call. = FALSE)
  }
  invisible(TRUE)
}

r4_coxph <- function(train, terms) {
  notes <- character()
  fit <- withCallingHandlers(
    survival::coxph(stats::as.formula(paste("survival::Surv(os_time, os_event) ~",
                                            paste(terms, collapse = " + "))), data = train),
    warning = function(w) {
      notes <<- c(notes, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  if (any(!is.finite(stats::coef(fit))) || any(grepl("did not converge|infinite", notes))) {
    stop("Cox fit without finite converged coefficients: ", paste(notes, collapse = " | "))
  }
  fit
}

r4_covariate_arm <- function(data, train_rows, test_rows, terms, horizon) {
  r4_check_levels(data, train_rows, terms, "training fold")
  fit <- r4_coxph(data[train_rows, , drop = FALSE], terms)
  c(cox_risk(fit, data[test_rows, , drop = FALSE], horizon),
    list(info = list(gene = NA_character_, n_pass = NA_integer_, fallback = FALSE,
                     n_genes = 0L, lambda = NA_real_)))
}

# The stage-31 HYDRA rule with the outcome of the endpoint being fitted, and
# the one-gene prediction exactly as predict_gene() in stage 31.
r4_hydra_arm <- function(data, fd, train_rows, test_rows, thresholds, horizon) {
  r4_check_levels(data, train_rows, r4_clinical_terms, "training fold")
  train <- data[train_rows, , drop = FALSE]
  test <- data[test_rows, , drop = FALSE]
  clinical_fit <- r4_coxph(train, r4_clinical_terms)
  expr_train <- fd$expr[, train_rows, drop = FALSE]
  chosen <- select_hydra_gene(fd$de, expr_train, train, thresholds)
  risk <- NULL
  if (!is.na(chosen$gene_id)) {
    x <- as.numeric(expr_train[chosen$gene_id, ])
    if (is.finite(stats::sd(x)) && stats::sd(x) > 0) {
      scaled <- scale(x)
      train$expr <- as.numeric(scaled)
      test$expr <- (as.numeric(fd$expr[chosen$gene_id, test_rows]) -
                      attr(scaled, "scaled:center")) / attr(scaled, "scaled:scale")
      fit <- gene_cox(train, train$expr, r4_clinical_terms)
      if (!is.null(fit)) risk <- cox_risk(fit, test, horizon)
    }
  }
  fallback <- is.null(risk)
  if (fallback) risk <- cox_risk(clinical_fit, test, horizon)
  c(risk, list(info = list(gene = chosen$gene_id, n_pass = as.integer(chosen$n_pass),
                           fallback = fallback, n_genes = as.integer(!fallback), lambda = NA_real_)))
}

r4_ridge_arm <- function(data, fd, train_rows, test_rows, inner_seed, spec) {
  r4_check_levels(data, train_rows, r4_clinical_terms, "training fold")
  train <- data[train_rows, , drop = FALSE]
  matrix_ <- stats::model.matrix(~ age + sex + stage + grade, data = data)
  matrix_ <- matrix_[, colnames(matrix_) != "(Intercept)", drop = FALSE]
  train_sd <- apply(matrix_[train_rows, , drop = FALSE], 2, stats::sd)
  if (any(!is.finite(train_sd) | train_sd == 0)) stop("A clinical column is constant in the training fold.")
  genes <- intersect(fd$de$gene_id, rownames(fd$expr))
  if (length(genes)) {
    gene_sd <- apply(fd$expr[genes, train_rows, drop = FALSE], 1, stats::sd)
    genes <- genes[is.finite(gene_sd) & gene_sd > 0]
  }
  if (!length(genes)) stop("No reproducible DEG in the training fold.")
  inner <- r4_stratified_folds(train$os_event, train$stage, spec$inner_folds, inner_seed)
  for (k in seq_len(spec$inner_folds)) {
    r4_check_levels(data, train_rows[inner != k], r4_clinical_terms,
                    sprintf("ridge inner fit holding out fold %d", k))
  }
  x_train <- cbind(matrix_[train_rows, , drop = FALSE], t(fd$expr[genes, train_rows, drop = FALSE]))
  x_test <- cbind(matrix_[test_rows, , drop = FALSE], t(fd$expr[genes, test_rows, drop = FALSE]))
  colnames(x_train) <- colnames(x_test) <-
    c(paste0("c", seq_len(ncol(matrix_))), paste0("g", seq_along(genes)))
  ridge <- with_random_seed(inner_seed, fit_ridge_cox(
    x_train = x_train, x_test = x_test, time = train$os_time, event = train$os_event,
    foldid = inner, n_unpenalized = ncol(matrix_), horizon = spec$horizon))
  list(lp = ridge$lp_test, risk3 = ridge$risk_test,
       info = list(gene = NA_character_, n_pass = NA_integer_, fallback = FALSE,
                   n_genes = as.integer(length(genes)), lambda = ridge$lambda))
}

# All arms of all endpoints for one outer fold. `fd` comes from training rows
# only (r3_fit_de), shared by the endpoints. A failed arm keeps its reason.
r4_fold_arms <- function(prepared, fd, fold_id, analysis, repeat_id, fold, spec,
                         thresholds = THRESHOLDS) {
  predictions <- list()
  audit <- list()
  for (endpoint in spec$analyses[[analysis]]$endpoints) {
    data <- r4_endpoint_frame(prepared$data, endpoint)
    train_rows <- which(fold_id != fold & data$eligible)
    test_rows <- which(fold_id == fold & data$eligible)
    for (arm in spec$arms) {
      started <- proc.time()[["elapsed"]]
      result <- tryCatch(switch(
        arm,
        clinical = r4_covariate_arm(data, train_rows, test_rows, r4_clinical_terms, spec$horizon),
        richer = r4_covariate_arm(data, train_rows, test_rows, prepared$richer_terms, spec$horizon),
        hydra = r4_hydra_arm(data, fd, train_rows, test_rows, thresholds, spec$horizon),
        ridge = r4_ridge_arm(data, fd, train_rows, test_rows,
                             r4_inner_seed(spec, analysis, endpoint, repeat_id, fold), spec)),
        error = function(e) e)
      failed <- inherits(result, "error")
      if (!failed && any(!is.finite(result$lp))) {
        result <- simpleError("A held-out linear predictor is not finite.")
        failed <- TRUE
      }
      info <- if (failed) list(gene = NA_character_, n_pass = NA_integer_, fallback = NA,
                               n_genes = NA_integer_, lambda = NA_real_) else result$info
      key <- paste(endpoint, arm)
      audit[[key]] <- data.frame(
        analysis = analysis, endpoint = endpoint, arm = arm, repeat_id = repeat_id, fold = fold,
        n_train = length(train_rows), train_events = sum(data$os_event[train_rows]),
        n_test = length(test_rows), test_events = sum(data$os_event[test_rows]),
        status = if (failed) "failed" else "ok",
        reason = if (failed) gsub("[\r\n]+", " ", conditionMessage(result)) else "",
        selected_gene = info$gene, genes_passing = info$n_pass, fallback_to_clinical = info$fallback,
        model_genes = info$n_genes, lambda = info$lambda,
        reproducible_degs = nrow(fd$de), seconds = proc.time()[["elapsed"]] - started,
        stringsAsFactors = FALSE)
      if (!failed) {
        predictions[[key]] <- data.frame(
          patient_index = test_rows, endpoint = endpoint, arm = arm, repeat_id = repeat_id,
          fold = fold, lp = as.numeric(result$lp),
          risk3 = if (endpoint == "os") as.numeric(result$risk3) else NA_real_,
          stringsAsFactors = FALSE)
      }
    }
  }
  list(predictions = do.call(rbind, predictions), audit = do.call(rbind, audit))
}
