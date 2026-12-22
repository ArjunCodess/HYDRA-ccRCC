# In-fold fits for the Round 3 baselines.
# Layer 1: covariate-only Cox models, fitted on each stored training fold and
#          scored on the stored test fold with the stage-31 risk code.
# Layer 2: the same covariates, unpenalized, with and without ridge-penalized
#          expression (Round 2 reduced pipeline) on the same folds.

# ---- layer 1 ------------------------------------------------------------------

r3_fit_covariate_fold <- function(patients, rows, terms, horizon) {
  r3_check_levels(patients, rows$train, terms, "training fold")
  train <- patients[rows$train, , drop = FALSE]
  test <- patients[rows$test, , drop = FALSE]
  notes <- character()
  fit <- withCallingHandlers(
    survival::coxph(stats::as.formula(paste("Surv(os_time, os_event) ~", terms)),
                    data = train),
    warning = function(w) {
      notes <<- c(notes, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  if (any(!is.finite(stats::coef(fit))) || any(grepl("did not converge|infinite", notes))) {
    stop("The Cox fit did not converge to finite coefficients: ", paste(notes, collapse = " | "))
  }
  risk <- cox_risk(fit, test, horizon)
  list(prediction = data.frame(patient_index = rows$test, lp = risk$lp, risk3 = risk$risk3),
       notes = paste(notes, collapse = " | "),
       train_deaths = sum(train$os_event))
}

r3_run_covariate_layer <- function(benchmark, models, spec) {
  predictions <- list()
  audit <- list()
  for (m in seq_len(nrow(models))) {
    for (r in benchmark$repeats) {
      for (fold in 1:5) {
        rows <- r3_fold_rows(benchmark, r, fold)
        key <- paste(models$model_id[m], r, fold)
        out <- tryCatch(
          r3_fit_covariate_fold(benchmark$patients, rows, models$terms[m], spec$horizon),
          error = function(e) e
        )
        failed <- inherits(out, "error")
        audit[[key]] <- data.frame(
          layer = "covariate", model_id = models$model_id[m], repeat_id = r, fold = fold,
          n_train = length(rows$train), n_test = length(rows$test),
          train_deaths = sum(benchmark$patients$os_event[rows$train]),
          status = if (failed) "failed" else "ok",
          reason = if (failed) gsub("[\r\n]+", " ", conditionMessage(out)) else out$notes,
          lambda = NA_real_, inner_c = NA_real_, max_kkt = NA_real_, genes_retained = NA_integer_,
          stringsAsFactors = FALSE)
        if (!failed) {
          predictions[[key]] <- cbind(out$prediction, arm = models$model_id[m], repeat_id = r, fold = fold)
        }
      }
    }
  }
  list(predictions = do.call(rbind, predictions), audit = do.call(rbind, audit))
}

# ---- layer 2 ------------------------------------------------------------------

# Model matrix without intercept. Levels are fixed in the cohort, so columns are
# identical in every fold. Age is the only continuous column.
r3_design_all <- function(patients, terms) {
  x <- stats::model.matrix(stats::as.formula(paste("~", terms)), data = patients)
  x[, colnames(x) != "(Intercept)", drop = FALSE]
}

# Age is divided by its training standard deviation and is not centered, so the
# linear predictor equals the one of a model fitted on age in years. Centering would
# move each fold's linear predictor by a constant, which matters because C is pooled
# across the five test folds.
r3_scale_age <- function(x, train_rows) {
  if ("age" %in% colnames(x)) x[, "age"] <- x[, "age"] / stats::sd(x[train_rows, "age"])
  x
}

r3_gene_block <- function(prep, cohort, rows) {
  genes <- (cohort$log_cpm[prep$genes, rows, drop = FALSE] - prep$gene_center) / prep$gene_scale
  unname(t(genes))
}

r3_inner_folds <- function(event_train, repeat_id, fold, spec) {
  with_random_seed(spec$inner_seed + 1000L * repeat_id + fold,
                   event_stratified_folds(event_train, spec$inner_folds))
}

# One outer fold, all models. Gene preprocessing depends on the training rows
# only, so it is shared by every model.
r3_expression_fold <- function(cohort, benchmark, models, repeat_id, fold, spec, expr_spec) {
  patients <- cohort$patients
  time <- patients$os_time
  event <- patients$os_event
  rows <- r3_fold_rows(benchmark, repeat_id, fold)
  train <- rows$train
  test <- rows$test
  inner_id <- r3_inner_folds(event[train], repeat_id, fold, spec)
  designs <- lapply(models$terms, function(terms) r3_design_all(patients, terms))
  names(designs) <- models$model_id

  # Level and rank checks for the final and every inner training set, before any fit.
  splits <- c(list(list(train = train, held = test, label = "final fit")),
              lapply(seq_len(spec$inner_folds), function(k) {
                list(train = train[inner_id != k], held = train[inner_id == k],
                     label = sprintf("inner fit holding out fold %d", k))
              }))
  for (m in seq_len(nrow(models))) {
    for (s in splits) {
      r3_check_levels(patients, s$train, models$terms[m], paste(models$model_id[m], s$label))
      if (length(r2_independent_columns(designs[[m]][s$train, , drop = FALSE])) != ncol(designs[[m]])) {
        stop("rank_deficient design for ", models$model_id[m], " in the ", s$label)
      }
    }
  }

  prep_for <- function(train_rows) {
    prep <- r2_fit_preprocess(cohort, train_rows, expr_spec)
    list(prep = prep, genes_train = r3_gene_block(prep, cohort, train_rows))
  }
  inner_prep <- lapply(splits[-1], function(s) prep_for(s$train))
  final_prep <- prep_for(train)

  out <- lapply(seq_len(nrow(models)), function(m) {
    id <- models$model_id[m]
    x_all <- designs[[m]]
    tuning <- matrix(0, 2L, length(expr_spec$lambda))
    kkt <- 0
    for (k in seq_len(spec$inner_folds)) {
      s <- splits[[k + 1L]]
      xs <- r3_scale_age(x_all, s$train)
      fit <- r2_fit_ridge(list(clinical = xs[s$train, , drop = FALSE],
                               genes = inner_prep[[k]]$genes_train),
                          time[s$train], event[s$train], expr_spec$lambda, expr_spec)
      kkt <- max(kkt, fit$kkt)
      held <- list(clinical = xs[s$held, , drop = FALSE],
                   genes = r3_gene_block(inner_prep[[k]]$prep, cohort, s$held))
      lp <- r2_ridge_lp(fit, held)
      tuning <- tuning + apply(lp, 2, function(score) r2_pairs(time[s$held], event[s$held], score))
    }
    inner_c <- tuning[1, ] / tuning[2, ]
    best <- which.max(inner_c)  # first maximum: the larger lambda on ties

    xs <- r3_scale_age(x_all, train)
    design_train <- list(clinical = xs[train, , drop = FALSE], genes = final_prep$genes_train)
    design_test <- list(clinical = xs[test, , drop = FALSE],
                        genes = r3_gene_block(final_prep$prep, cohort, test))
    ref <- r2_fit_clinical(design_train, time[train], event[train])
    ridge <- r2_fit_ridge(design_train, time[train], event[train], expr_spec$lambda[best], expr_spec)
    lp_ref_train <- drop(design_train$clinical %*% ref$coefficients)
    lp_expr_train <- drop(r2_ridge_lp(ridge, design_train))
    lp_ref <- drop(design_test$clinical %*% ref$coefficients)
    lp_expr <- drop(r2_ridge_lp(ridge, design_test))
    h_ref <- r2_efron_cumhaz(time[train], event[train], lp_ref_train, spec$horizon)
    h_expr <- r2_efron_cumhaz(time[train], event[train], lp_expr_train, spec$horizon)
    pred <- rbind(
      data.frame(patient_index = test, lp = lp_ref, risk3 = 1 - exp(-h_ref * exp(lp_ref)),
                 arm = paste0("ref_", id), repeat_id = repeat_id, fold = fold),
      data.frame(patient_index = test, lp = lp_expr, risk3 = 1 - exp(-h_expr * exp(lp_expr)),
                 arm = paste0("expr_", id), repeat_id = repeat_id, fold = fold))
    if (any(!is.finite(as.matrix(pred[c("lp", "risk3")])))) stop("A held-out prediction is not finite for ", id)
    audit <- data.frame(
      layer = "expression", model_id = id, repeat_id = repeat_id, fold = fold,
      n_train = length(train), n_test = length(test), train_deaths = sum(event[train]),
      status = "ok", reason = paste(ref$notes, collapse = " | "),
      lambda = expr_spec$lambda[best], inner_c = inner_c[best],
      max_kkt = max(kkt, ridge$kkt), genes_retained = length(final_prep$prep$genes),
      stringsAsFactors = FALSE)
    list(prediction = pred, audit = audit)
  })
  list(predictions = do.call(rbind, lapply(out, `[[`, "prediction")),
       audit = do.call(rbind, lapply(out, `[[`, "audit")))
}

# Environmental faults (memory, corrupt reads, and the intermittent base-R faults described
# in R2_REFIT.md; the last pattern was seen once, on a fold that succeeded in another run) are retried on the same fold with the
# same seeds. A statistical failure, such as a level without a death, is never retried.
r3_environmental_error <- function(message) {
  grepl(paste0("cannot allocate|embedded nul|invalid or incomplete compressed data|could not allocate|",
               "'arg' must be NULL or a character vector"),
        message, ignore.case = TRUE)
}

r3_try_fold <- function(attempts = 5L, ...) {
  for (attempt in seq_len(attempts)) {
    result <- tryCatch(r3_expression_fold(...), error = function(e) e)
    if (!inherits(result, "error") || !r3_environmental_error(conditionMessage(result))) break
    message("Retrying a fold after an environmental error (attempt ", attempt, "): ", conditionMessage(result))
    invisible(gc())
    Sys.sleep(10)
  }
  result
}

# A fold that fails keeps its audit row and stops the run: baselines are only
# comparable if every arm is scored on every fold.
r3_run_expression_layer <- function(cohort, benchmark, models, spec, expr_spec, workers = 1L,
                                    progress = function(...) NULL) {
  tasks <- expand.grid(fold = 1:5, repeat_id = benchmark$repeats)
  run_one <- function(i) {
    started <- proc.time()[["elapsed"]]
    result <- r3_try_fold(5L, cohort, benchmark, models, tasks$repeat_id[i], tasks$fold[i], spec, expr_spec)
    list(result = result, seconds = proc.time()[["elapsed"]] - started)
  }
  results <- if (workers > 1L) {
    cluster <- parallel::makeCluster(workers)
    on.exit(parallel::stopCluster(cluster), add = TRUE)
    parallel::clusterExport(cluster, c("cohort", "benchmark", "models", "spec", "expr_spec", "tasks"),
                            envir = environment())
    parallel::clusterEvalQ(cluster, {
      for (f in c("analysis/00_config.R", "analysis/functions/io.R", "analysis/functions/tcga_metadata.R",
                  "analysis/functions/patient_samples.R", "analysis/functions/nested_benchmark.R",
                  "analysis/functions/r2_refit.R", "analysis/functions/r3_baselines_spec.R",
                  "analysis/functions/r3_baselines_data.R", "analysis/functions/r3_baselines_fit.R")) {
        source(f)
      }
      NULL
    })
    parallel::parLapplyLB(cluster, seq_len(nrow(tasks)), function(i) {
      started <- proc.time()[["elapsed"]]
      result <- r3_try_fold(5L, cohort, benchmark, models, tasks$repeat_id[i], tasks$fold[i], spec, expr_spec)
      list(result = result, seconds = proc.time()[["elapsed"]] - started)
    })
  } else {
    lapply(seq_len(nrow(tasks)), function(i) {
      value <- run_one(i)
      progress(i, nrow(tasks), value$seconds, inherits(value$result, "error"))
      value
    })
  }
  failed <- which(vapply(results, function(x) inherits(x$result, "error"), logical(1)))
  if (length(failed)) {
    stop("Expression layer failed in ", length(failed), " fold(s); first: repeat ",
         tasks$repeat_id[failed[1]], " fold ", tasks$fold[failed[1]], ": ",
         conditionMessage(results[[failed[1]]]$result), call. = FALSE)
  }
  list(predictions = do.call(rbind, lapply(results, function(x) x$result$predictions)),
       audit = do.call(rbind, lapply(results, function(x) x$result$audit)),
       seconds = vapply(results, `[[`, numeric(1), "seconds"))
}
