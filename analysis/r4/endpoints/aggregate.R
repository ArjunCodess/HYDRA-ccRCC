# Round 4 WP3: collect the fold checkpoints and write the aggregate tables and
# figures. Sourced by run.R; uses its spec, paths and helpers. Only aggregate
# rows are written. Research use only.

r4_comparisons <- list(c("richer", "clinical"), c("hydra", "clinical"), c("ridge", "clinical"),
                       c("hydra", "richer"), c("ridge", "richer"), c("ridge", "hydra"))

read_records <- function(prepared) {
  key <- fit_key(prepared)
  tasks <- task_list(prepared)
  lapply(seq_len(nrow(tasks)), function(i) {
    record <- r3_read_record(task_path(tasks$analysis[i], tasks$repeat_id[i], tasks$fold[i]),
                             c(key, list(analysis = tasks$analysis[i], repeat_id = tasks$repeat_id[i],
                                         fold = tasks$fold[i])))
    if (is.null(record)) {
      stop("Missing fold checkpoint: ", tasks$analysis[i], " repeat ", tasks$repeat_id[i],
           " fold ", tasks$fold[i], ". Run --stage fits first.")
    }
    record
  })
}

# patients x repeats matrices for one arm over the eligible patients `rows`.
arm_matrices <- function(predictions, fold_of, rows) {
  n <- length(rows)
  lp <- risk <- fold <- matrix(NA_real_, n, spec$repeats)
  for (r in seq_len(spec$repeats)) {
    x <- predictions[predictions$repeat_id == r, ]
    position <- match(x$patient_index, rows)
    if (anyNA(position) || nrow(x) != n || anyDuplicated(position)) {
      stop("An arm does not hold every eligible patient exactly once.")
    }
    lp[position, r] <- x$lp
    risk[position, r] <- x$risk3
    fold[, r] <- fold_of[[r]][rows]
  }
  list(lp = lp, risk3 = risk, fold = fold)
}

# Full-cohort OS-trained out-of-fold scores: stored stage-31 arms, plus the
# richer model fitted to OS on the stored folds. Indices are base-cohort rows.
os_trained_scores <- function(prepared) {
  stored <- utils::read.csv(predictions_path, stringsAsFactors = FALSE)
  ids <- prepared$cohort$patients$patient_barcode
  fold_of <- lapply(seq_len(spec$repeats), function(r) {
    x <- stored[stored$strategy == "clinical" & stored$repeat_id == r, ]
    out <- x$fold[match(ids, x$patient_barcode)]
    if (anyNA(out)) stop("A stored fold assignment is incomplete.")
    out
  })
  arms <- lapply(c(clinical = "clinical", hydra = "hydra", ridge = "ridge_eligible"), function(strategy) {
    x <- stored[stored$strategy == strategy, ]
    data.frame(patient_index = match(x$patient_barcode, ids), repeat_id = x$repeat_id,
               lp = x$lp, risk3 = x$risk3)
  })
  covariates <- r4_prepare_covariates(prepared$frame, spec$min_level)
  data <- r4_endpoint_frame(covariates$data, "os")
  reasons <- character()
  richer <- do.call(rbind, lapply(seq_len(spec$repeats), function(r) {
    do.call(rbind, lapply(seq_len(spec$folds), function(f) {
      test <- which(fold_of[[r]] == f)
      out <- tryCatch(r4_covariate_arm(data, which(fold_of[[r]] != f), test, covariates$richer_terms,
                                       spec$horizon), error = function(e) e)
      if (inherits(out, "error")) {
        reasons <<- c(reasons, sprintf("repeat %d fold %d: %s", r, f, conditionMessage(out)))
        return(NULL)
      }
      data.frame(patient_index = test, repeat_id = r, lp = out$lp, risk3 = out$risk3)
    }))
  }))
  arms$richer <- richer
  list(arms = arms[spec$arms], fold_of = fold_of,
       failures = list(richer = reasons), covariates = covariates)
}

# Scores every available arm of one evaluation set (same patients for all).
score_set <- function(label, time, event, sources, rows, survival_scores) {
  weights <- r4_bootstrap_weights(length(rows), spec$bootstrap_draws, spec$seed + spec$bootstrap_offset)
  scores <- list()
  for (source_name in names(sources)) {
    source_ <- sources[[source_name]]
    for (arm in spec$arms) {
      if (!is.null(source_$suppressed[[arm]])) next
      m <- source_$matrices[[arm]]
      say("Scoring ", label, " / ", source_name, " / ", arm)
      scores[[paste(source_name, arm)]] <- r4_score_arm(
        time, event, m$lp, m$risk3, m$fold, weights, spec$horizon, survival_scores)
    }
  }
  scores
}

metric_rows <- function(analysis, endpoint, sources, scores, time, event, competing) {
  do.call(rbind, lapply(names(sources), function(source_name) {
    do.call(rbind, lapply(spec$arms, function(arm) {
      s <- scores[[paste(source_name, arm)]]
      reason <- sources[[source_name]]$suppressed[[arm]]
      p <- s$per_repeat
      qc <- if (is.null(s)) c(NA_real_, NA_real_) else r4_quantiles(s$boot_c, spec$ci)
      qb <- if (is.null(s)) c(NA_real_, NA_real_) else r4_quantiles(s$boot_brier, spec$ci)
      value <- function(column) if (is.null(s)) NA_real_ else mean(p[[column]])
      data.frame(
        analysis = analysis, endpoint = endpoint, score_source = source_name, arm = arm,
        n = length(time), events = sum(event), competing_events = competing,
        repeats = if (is.null(s)) 0L else nrow(p),
        mean_c = value("c"), c_ci_low = qc[1], c_ci_high = qc[2],
        mean_c_within_fold = value("c_within_fold"),
        mean_brier3 = value("brier3"), brier3_ci_low = qb[1], brier3_ci_high = qb[2],
        mean_calibration_slope = value("calibration_slope"),
        status = if (is.null(s)) "suppressed" else "ok",
        reason = if (is.null(reason)) "" else reason, stringsAsFactors = FALSE)
    }))
  }))
}

paired_rows <- function(analysis, endpoint, sources, scores, time, event) {
  pairs <- list()
  add <- function(type, a_source, a, b_source, b) {
    x <- scores[[paste(a_source, a)]]
    y <- scores[[paste(b_source, b)]]
    reason <- ""
    if (is.null(x) || is.null(y)) {
      reason <- paste("suppressed:", paste(c(sources[[a_source]]$suppressed[[a]],
                                             sources[[b_source]]$suppressed[[b]]), collapse = " | "))
      columns <- c("reference_c", "comparator_c", "delta_c", "delta_c_ci_low", "delta_c_ci_high",
                   "repeats_delta_c_above_zero", "repeats", "delta_c_within_fold", "delta_brier3",
                   "delta_brier3_ci_low", "delta_brier3_ci_high", "bootstrap_draws")
      values <- as.data.frame(stats::setNames(as.list(rep(NA_real_, length(columns))), columns))
    } else {
      values <- r4_paired_row(x, y, spec)
    }
    pairs[[length(pairs) + 1L]] <<- cbind(data.frame(
      analysis = analysis, endpoint = endpoint, comparison_type = type,
      comparator = a, comparator_source = a_source, reference = b, reference_source = b_source,
      n = length(time), events = sum(event), status = if (nzchar(reason)) "suppressed" else "ok",
      reason = reason, stringsAsFactors = FALSE), values)
  }
  for (source_name in names(sources)) {
    for (p in r4_comparisons) add("between_models", source_name, p[1], source_name, p[2])
  }
  if (all(c("refit", "os_trained") %in% names(sources))) {
    type <- if (analysis == "m0") "m0_refit_minus_full_cohort_trained" else "endpoint_refit_minus_os_trained"
    for (arm in spec$arms) add(type, "refit", arm, "os_trained", arm)
  }
  do.call(rbind, pairs)
}

aggregate_results <- function(prepared) {
  records <- read_records(prepared)
  predictions <- do.call(rbind, lapply(records, function(r) {
    cbind(analysis = r$key$analysis, r$predictions)
  }))
  audit <- do.call(rbind, lapply(records, `[[`, "audit"))
  # Spread of each cell's held-out linear predictor. A diagnostic only: a fit
  # that returns without an error can still have diverged or be empty.
  cell <- function(x) paste(x$analysis, x$endpoint, x$arm, x$repeat_id, x$fold)
  spread <- tapply(predictions$lp, cell(predictions), stats::sd)
  audit$lp_sd <- as.numeric(spread[cell(audit)])
  os_trained <- os_trained_scores(prepared)
  analyses <- prepared$analyses
  base <- prepared$frame
  blocked <- is.null(prepared$cdr)

  refit_source <- function(analysis, endpoint, rows) {
    a <- analyses[[analysis]]
    fold_of <- lapply(seq_len(spec$repeats), function(r) r4_outer_folds(a$data, analysis, r, spec))
    for (record in records) {
      if (record$key$analysis != analysis) next
      if (!identical(record$fold_id, fold_of[[record$key$repeat_id]])) stop("Stored folds differ from the specification.")
    }
    data <- r4_endpoint_frame(a$data, endpoint)
    events <- sum(data$os_event[rows])
    suppressed <- list()
    matrices <- list()
    for (arm in spec$arms) {
      failed <- audit[audit$analysis == analysis & audit$endpoint == endpoint & audit$arm == arm &
                        audit$status != "ok", ]
      if (events < spec$min_events) {
        suppressed[[arm]] <- sprintf("fewer than %d events", spec$min_events)
      } else if (nrow(failed)) {
        suppressed[[arm]] <- sprintf("%d of %d folds failed; first: %s", nrow(failed),
                                     spec$folds * spec$repeats, failed$reason[1])
      } else {
        x <- predictions[predictions$analysis == analysis & predictions$endpoint == endpoint &
                           predictions$arm == arm, ]
        matrices[[arm]] <- arm_matrices(x, fold_of, rows)
      }
    }
    list(matrices = matrices, suppressed = suppressed)
  }

  os_source <- function(base_rows) {
    suppressed <- list()
    matrices <- list()
    for (arm in spec$arms) {
      reasons <- os_trained$failures[[arm]]
      if (length(reasons)) {
        suppressed[[arm]] <- paste0(length(reasons), " folds failed; first: ", reasons[1])
        next
      }
      x <- os_trained$arms[[arm]]
      x <- x[x$patient_index %in% base_rows, ]
      matrices[[arm]] <- arm_matrices(x, os_trained$fold_of, base_rows)
    }
    list(matrices = matrices, suppressed = suppressed)
  }

  evaluations <- list()
  evaluate <- function(analysis, endpoint, time, event, competing, sources, rows) {
    scores <- score_set(paste(analysis, endpoint), time, event, sources, rows, endpoint == "os")
    evaluations[[paste(analysis, endpoint)]] <<- list(
      metrics = metric_rows(analysis, endpoint, sources, scores, time, event, competing),
      paired = paired_rows(analysis, endpoint, sources, scores, time, event),
      repeats = do.call(rbind, lapply(names(scores), function(name) {
        parts <- strsplit(name, " ", fixed = TRUE)[[1]]
        cbind(analysis = analysis, endpoint = endpoint, score_source = parts[1], arm = parts[2],
              scores[[name]]$per_repeat)
      })))
  }

  # Reference: the full cohort on OS. Reproduces the stored benchmark and repeats
  # it with the curated table's OS times.
  all_rows <- seq_len(nrow(base))
  evaluate("full_cohort", "os", base$os_time_repo, base$os_event_repo, 0L,
           list(os_trained = os_source(all_rows)), all_rows)
  if (!blocked) {
    evaluate("full_cohort_curated_os_times", "os", base$os_time_cdr, base$os_event_cdr, 0L,
             list(os_trained = os_source(all_rows)), all_rows)
  }

  m0 <- analyses$m0
  m0_local <- seq_len(nrow(m0$data))
  refit <- refit_source("m0", "os", m0_local)
  evaluate("m0", "os", m0$data$os_time_repo, m0$data$os_event_repo, 0L,
           list(os_trained = os_source(m0$rows), refit = refit), m0_local)

  if (!blocked) {
    for (endpoint in c("dss", "pfi")) {
      data <- r4_endpoint_frame(analyses$endpoints$data, endpoint)
      rows <- which(data$eligible)
      state <- if (endpoint == "dss") data$dss_state else data$pfi_state
      evaluate("endpoints", endpoint, data$os_time[rows], data$os_event[rows], sum(state[rows] == 2),
               list(os_trained = os_source(rows), refit = refit_source("endpoints", endpoint, rows)), rows)
    }
  }

  bind <- function(name) do.call(rbind, lapply(evaluations, `[[`, name))
  metrics <- bind("metrics")
  paired <- bind("paired")
  repeats <- bind("repeats")

  # ---- consistency with the stored benchmark ----------------------------------
  stored_summary <- utils::read.csv(file.path(DIRS$tables, "nested_benchmark_summary.csv"),
                                    stringsAsFactors = FALSE)
  consistency <- do.call(rbind, lapply(c(clinical = "clinical", hydra = "hydra", ridge = "ridge_eligible"),
                                       function(strategy) {
    arm <- if (strategy == "ridge_eligible") "ridge" else strategy
    now <- metrics[metrics$analysis == "full_cohort" & metrics$arm == arm, ]
    was <- stored_summary[stored_summary$strategy == strategy, ]
    data.frame(check = paste("full-cohort OS,", arm, "vs stored stage-31 summary"),
               mean_c_difference = now$mean_c - was$mean_c,
               mean_brier3_difference = now$mean_brier3 - was$mean_brier3)
  }))
  if (max(abs(as.matrix(consistency[, -1]))) > 1e-8) stop("The stored benchmark is not reproduced.")

  # ---- folds, selection, flow ---------------------------------------------------
  seconds <- audit[c("analysis", "endpoint", "arm", "repeat_id", "fold", "seconds")]
  audit$seconds <- NULL
  audit <- audit[order(audit$analysis, audit$endpoint, audit$arm, audit$repeat_id, audit$fold,
                       method = "radix"), ]
  symbols <- prepared$cohort$symbols
  symbol_of <- function(id) symbols$SYMBOL[match(sub("\\..*$", "", id), symbols$ENSEMBL)]
  audit$selected_symbol <- symbol_of(audit$selected_gene)
  hydra <- audit[audit$arm == "hydra" & audit$status == "ok", ]
  hydra$gene <- ifelse(is.na(hydra$selected_gene), "none", hydra$selected_gene)
  selection <- do.call(rbind, lapply(split(hydra, paste(hydra$analysis, hydra$endpoint)), function(x) {
    counts <- table(x$gene)
    data.frame(analysis = x$analysis[1], endpoint = x$endpoint[1], gene_id = names(counts),
               symbol = ifelse(names(counts) == "none", NA_character_, symbol_of(names(counts))),
               folds_selected = as.integer(counts), folds = nrow(x), stringsAsFactors = FALSE)
  }))
  selection <- selection[order(selection$analysis, selection$endpoint, -selection$folds_selected,
                               selection$gene_id, method = "radix"), ]

  step <- function(flow, stage, rows, event, time_state = NULL, note = "") {
    data.frame(flow = flow, step = stage, patients = length(rows), os_deaths = sum(event[rows]),
               note = note, stringsAsFactors = FALSE)
  }
  os <- base$os_event_repo
  flow <- rbind(
    step("m0", "stage-31 benchmark cohort", all_rows, os),
    step("m0", "excluded: pathologic M1", which(base$pM_raw == "M1"), os),
    step("m0", "excluded: pathologic MX", which(base$pM_raw == "MX"), os),
    step("m0", "excluded: pathologic M missing", which(!base$pM_raw %in% c("M0", "M1", "MX")), os),
    step("m0", "included: documented pathologic M0", m0$rows, os),
    step("m0", "tumor-adjacent normals available to DE (all patients)",
         seq_len(0), os, note = sprintf("%d of %d selected normals are from documented M0 patients and are used",
                                        length(m0$normals), nrow(prepared$cohort$normals))))
  flow$patients[nrow(flow)] <- NA_integer_
  flow$os_deaths[nrow(flow)] <- NA_integer_
  if (!blocked) {
    for (endpoint in c("dss", "pfi")) {
      time <- base[[paste0(endpoint, "_time")]]
      state <- base[[paste0(endpoint, "_state")]]
      eligible <- r4_eligible(time, state)
      part <- function(k) which(eligible & state == k)
      flow <- rbind(flow,
        step(endpoint, "stage-31 benchmark cohort", all_rows, os),
        step(endpoint, "excluded: endpoint status missing", which(is.na(state)), os),
        step(endpoint, "excluded: status present, time missing or not positive",
             which(!is.na(state) & !eligible), os),
        step(endpoint, "eligible", which(eligible), os),
        step(endpoint, "eligible: event of interest", part(1), os),
        step(endpoint, "eligible: competing death without the event", part(2), os),
        step(endpoint, "eligible: censored", part(0), os),
        step(endpoint, "eligible and documented M0", which(eligible & base$pM_raw == "M0"), os),
        step(endpoint, "documented M0 with event of interest",
             which(eligible & base$pM_raw == "M0" & state %in% 1), os))
    }
  }

  # ---- endpoint table documentation -----------------------------------------------
  if (!blocked) {
    missingness <- do.call(rbind, lapply(c("dss", "pfi"), function(endpoint) {
      do.call(rbind, lapply(c("state", "time"), function(variable) {
        value <- base[[paste0(endpoint, "_", variable)]]
        absent <- which(is.na(value))
        data.frame(endpoint = endpoint, variable = variable, patients = nrow(base), missing = length(absent),
                   missing_alive = sum(base$vital_status[absent] == "Alive"),
                   missing_dead = sum(base$vital_status[absent] == "Dead"),
                   missing_tumor_status_unavailable = sum(base$tumor_status[absent] == "#N/A"),
                   missing_tumor_status_discrepancy = sum(base$tumor_status[absent] == "[Discrepancy]"),
                   stringsAsFactors = FALSE)
      }))
    }))
    missingness <- rbind(missingness, data.frame(
      endpoint = "dss", variable = "cause_of_death (source field)", patients = nrow(base),
      missing = sum(base$cause_of_death %in% c("[Not Available]", "#N/A", "")),
      missing_alive = sum(base$cause_of_death %in% c("[Not Available]", "#N/A", "") & base$vital_status == "Alive"),
      missing_dead = sum(base$cause_of_death %in% c("[Not Available]", "#N/A", "") & base$vital_status == "Dead"),
      missing_tumor_status_unavailable = NA_integer_, missing_tumor_status_discrepancy = NA_integer_))

    difference <- base$os_time_cdr - base$os_time_repo
    differs <- which(difference != 0)
    reconciliation <- data.frame(
      group = c("all", "alive (censored)", "dead"),
      patients = c(nrow(base), sum(os == 0), sum(os == 1)))
    groups <- list(all_rows, which(os == 0), which(os == 1))
    reconciliation$event_status_disagreements <- vapply(groups, function(g) sum(base$os_event_cdr[g] != os[g]), numeric(1))
    reconciliation$times_identical <- vapply(groups, function(g) sum(difference[g] == 0), numeric(1))
    reconciliation$curated_time_longer <- vapply(groups, function(g) sum(difference[g] > 0), numeric(1))
    reconciliation$curated_time_shorter <- vapply(groups, function(g) sum(difference[g] < 0), numeric(1))
    reconciliation$min_difference_days <- vapply(groups, function(g) min(difference[g]), numeric(1))
    reconciliation$max_difference_days <- vapply(groups, function(g) max(difference[g]), numeric(1))
    reconciliation$decision <- "repository OS kept (frozen benchmark endpoint); curated OS used as a sensitivity only"

    cells <- function(endpoint) {
      x <- data.frame(state = base[[paste0(endpoint, "_state")]], vital = base$vital_status,
                      tumor = base$tumor_status)
      x[is.na(x)] <- "missing"
      out <- as.data.frame(table(state = x$state, vital_status = x$vital, tumor_status = x$tumor),
                           stringsAsFactors = FALSE)
      cbind(endpoint = endpoint, out[out$Freq > 0, ])
    }
    crosstab <- rbind(cells("dss"), cells("pfi"))
    names(crosstab)[names(crosstab) == "Freq"] <- "patients"

    notes_text <- function(x, sheet) {
      text <- apply(x, 1, function(row) trimws(paste(row[nzchar(row)], collapse = " ")))
      text <- text[nzchar(text)]
      data.frame(sheet = sheet, line = seq_along(text), text = unname(text), stringsAsFactors = FALSE)
    }
    definitions <- rbind(notes_text(prepared$cdr$notes, "TCGA-CDR_Notes"),
                         notes_text(prepared$cdr$extra_notes, "ExtraEndpoints_Notes"))

    # ---- cumulative incidence ------------------------------------------------------
    cif <- list()
    curves <- list()
    for (cohort_name in c("full_cohort", "m0")) {
      members <- if (cohort_name == "m0") base$pM_raw == "M0" else rep(TRUE, nrow(base))
      for (endpoint in c("dss", "pfi")) {
        time <- base[[paste0(endpoint, "_time")]]
        state <- base[[paste0(endpoint, "_state")]]
        eligible <- members & r4_eligible(time, state)
        groups <- c(list(all = eligible),
                    lapply(stats::setNames(nm = levels(base$stage)), function(s) eligible & base$stage == s))
        for (group in names(groups)) {
          g <- which(groups[[group]])
          if (length(g) < spec$min_at_risk) {
            cif[[length(cif) + 1L]] <- data.frame(
              cohort = cohort_name, endpoint = endpoint, group = group, cause = NA, horizon_days = NA,
              n = length(g), events_of_cause = NA, at_risk = NA, cumulative_incidence = NA,
              ci_low = NA, ci_high = NA, status = "suppressed: group smaller than the minimum at risk")
            next
          }
          cif[[length(cif) + 1L]] <- cbind(
            cohort = cohort_name, endpoint = endpoint, group = group,
            r4_cumulative_incidence(time[g], state[g], spec$cif_horizons, spec$min_at_risk))
          curve <- r4_cif_curve(time[g], state[g])
          curves[[length(curves) + 1L]] <- cbind(cohort = cohort_name, endpoint = endpoint, group = group,
                                                curve[curve$at_risk >= spec$min_at_risk, ])
        }
      }
    }
    write_table(do.call(rbind, cif), "r4_endpoints_cumulative_incidence.csv")
    write_table(missingness, "r4_endpoints_missingness.csv")
    write_table(reconciliation, "r4_endpoints_os_reconciliation.csv")
    write_table(crosstab, "r4_endpoints_status_crosstab.csv")
    write_table(definitions, "r4_endpoints_definitions.csv")
    write_table(prepared$cdr$source, "r4_endpoints_source.csv")
    figure_cif(do.call(rbind, curves))
  } else {
    write_table(data.frame(item = "TCGA-CDR-SupplementalTableS1.xlsx", landing_page = cdr_page,
                           file_url = cdr_url, status = "blocked", note = prepared$blocked_reason),
                "r4_endpoints_source.csv")
  }

  packages <- c("survival", "glmnet", "DESeq2", "SummarizedExperiment", "org.Hs.eg.db", "dplyr",
                "readr", "ggplot2")
  source_files <- c(r4_sources, "analysis/r4/endpoints/score.R", "analysis/r4/endpoints/aggregate.R",
                    "analysis/r4/endpoints/run.R", "analysis/r4/endpoints/extract_cdr.py",
                    "analysis/r4/endpoints/PRESPEC.md")
  text_md5 <- function(path) {
    # Line endings are normalized so a checkout on another platform hashes alike.
    unname(tools::md5sum(bytes = charToRaw(paste(readLines(path, warn = FALSE), collapse = "\n"))))
  }
  covariate_notes <- unlist(lapply(names(analyses), function(a) {
    stats::setNames(
      c(paste(analyses[[a]]$merged, collapse = "; "), paste(analyses[[a]]$richer_terms, collapse = " + "),
        paste(analyses[[a]]$removed_terms, collapse = " ")),
      paste0(a, c("_merged_levels", "_richer_terms", "_removed_constant_terms")))
  }))
  provenance <- data.frame(
    key = c("version", "seed", "repeats", "outer_folds", "inner_folds", "bootstrap_draws", "bootstrap_seed",
            "horizon_days", names(covariate_notes), "cohort_digest", "R", paste0("package_", packages),
            paste0("input_md5:", names(prepared$inputs)), "input_sha256:TCGA-CDR",
            paste0("source_md5_lf:", source_files)),
    value = c(spec$version, spec$seed, spec$repeats, spec$folds, spec$inner_folds, spec$bootstrap_draws,
              spec$seed + spec$bootstrap_offset, spec$horizon, covariate_notes,
              paste(prepared$digest, collapse = " "), as.character(getRversion()),
              vapply(packages, function(p) as.character(utils::packageVersion(p)), character(1)),
              unname(prepared$inputs), prepared$cdr_sha, vapply(source_files, text_md5, character(1))),
    stringsAsFactors = FALSE)

  write_table(metrics, "r4_endpoints_metrics.csv")
  write_table(paired, "r4_endpoints_paired.csv")
  write_table(repeats, "r4_endpoints_repeat_metrics.csv")
  write_table(consistency, "r4_endpoints_consistency.csv")
  write_table(audit, "r4_endpoints_fold_audit.csv")
  write_table(selection, "r4_endpoints_hydra_selection.csv")
  write_table(flow, "r4_endpoints_flow.csv")
  write_table(provenance, "r4_endpoints_provenance.csv")
  # Timing differs between runs, so it is kept out of the deterministic tables.
  runtime <- stats::aggregate(seconds ~ analysis + endpoint + arm, data = seconds, FUN = sum)
  runtime <- rbind(runtime, data.frame(
    analysis = vapply(records, function(r) r$key$analysis, character(1)), endpoint = "all",
    arm = "whole fold including DESeq2", seconds = vapply(records, `[[`, numeric(1), "seconds")) |>
      stats::aggregate(seconds ~ analysis + endpoint + arm, FUN = sum, data = _))
  runtime$runtime_faults_reexecuted <- sum(vapply(records, function(r) length(r$runtime_faults), integer(1)))
  write_table(runtime, "r4_endpoints_runtime.csv")
  figure_paired(paired)
}

# ---- figures --------------------------------------------------------------------
r4_theme <- function() {
  ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   plot.background = ggplot2::element_rect(fill = "white", colour = NA),
                   strip.text = ggplot2::element_text(face = "bold"),
                   plot.title.position = "plot", plot.caption.position = "plot",
                   legend.position = "bottom")
}

figure_paired <- function(paired) {
  labels <- c(richer = "Richer clinical", hydra = "HYDRA", ridge = "Ridge")
  panels <- c("m0 os refit" = "M0 overall survival (refit)", "endpoints dss refit" = "Disease-specific survival (refit)",
              "endpoints pfi refit" = "Progression-free interval (refit)")
  all_ <- paired[paired$comparison_type == "between_models" & paired$reference == "clinical" &
                   paired$comparator_source == "refit", ]
  all_$panel <- factor(panels[paste(all_$analysis, all_$endpoint, all_$comparator_source)], levels = panels)
  all_$model <- factor(labels[all_$comparator], levels = rev(labels))
  x <- all_[all_$status == "ok", ]
  gone <- all_[all_$status != "ok", ]
  if (!nrow(x)) return(invisible())
  figure <- ggplot2::ggplot(x, ggplot2::aes(delta_c, model, colour = model)) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey55", linewidth = 0.4) +
    ggplot2::geom_linerange(ggplot2::aes(xmin = delta_c_ci_low, xmax = delta_c_ci_high), linewidth = 0.8) +
    ggplot2::geom_point(size = 2.6) +
    ggplot2::geom_text(data = gone, ggplot2::aes(x = 0.002, y = model), inherit.aes = FALSE, hjust = 0,
                       size = 3.2, colour = "grey40", label = "not reported: folds failed to fit") +
    ggplot2::scale_y_discrete(limits = rev(unname(labels))) +
    ggplot2::facet_wrap(~panel, ncol = 1) +
    ggplot2::scale_colour_manual(values = c("Richer clinical" = "#257de0", HYDRA = "#f47230", Ridge = "#00b894"),
                                 guide = "none") +
    ggplot2::labs(x = "Harrell C minus the clinical model (95% patient bootstrap)", y = NULL,
                  title = "Change in discrimination over age, sex, stage and grade",
                  caption = paste("Exploratory, research use only. Intervals are conditional on the out-of-fold",
                                  "predictions.\nThey omit refitting, selection and fold variability.")) +
    r4_theme()
  ggplot2::ggsave(file.path(figure_dir, "r4_endpoints_paired_differences.png"), figure,
                  width = 7, height = 5.6, dpi = 180)
}

figure_cif <- function(curves) {
  x <- curves[curves$cohort == "full_cohort" & curves$group != "all", ]
  x$panel <- factor(c(dss = "Disease-specific", pfi = "Progression or recurrence")[x$endpoint],
                    levels = c("Disease-specific", "Progression or recurrence"))
  x$series <- factor(ifelse(x$cause == "event", "Event of interest", "Competing death"),
                     levels = c("Event of interest", "Competing death"))
  figure <- ggplot2::ggplot(x, ggplot2::aes(time / 365.25, cumulative_incidence, colour = series)) +
    ggplot2::geom_step(linewidth = 0.8) +
    ggplot2::facet_grid(panel ~ group) +
    ggplot2::scale_colour_manual(values = c("Event of interest" = "#257de0", "Competing death" = "#f47230")) +
    ggplot2::scale_x_continuous(breaks = c(0, 3, 6, 9)) +
    ggplot2::labs(x = "Years", y = "Cumulative incidence", colour = NULL,
                  title = "Cumulative incidence with competing death, by AJCC stage",
                  caption = paste0("Aalen-Johansen estimates, all eligible benchmark patients. Curves stop when fewer than ",
                                   spec$min_at_risk, " patients remain at risk.\nExploratory, research use only.")) +
    r4_theme()
  ggplot2::ggsave(file.path(figure_dir, "r4_endpoints_cumulative_incidence.png"), figure,
                  width = 9, height = 5.2, dpi = 180)
}
