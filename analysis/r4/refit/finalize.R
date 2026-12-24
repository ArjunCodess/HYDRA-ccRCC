# Writes the WP4 aggregate tables, figures and the ignored WP5 prediction file
# from the complete set of draw records. Sourced by run.R, after setup.R and
# summarize.R.

r4_finalize <- function(spec, r4, streams, started = Sys.time(), root = R4_ROOT) {
  loaded <- r4_load(spec, r4)
  r4_freeze_key(loaded$key, root)
  cohort <- loaded$cohort
  key <- loaded$key
  k_all <- r4$draws
  ks <- r4$convergence
  ids <- 0:k_all
  records <- r4_read_records(file.path(root, "draws"), ids, key, streams)
  rows <- r4_rows(records)
  if (rows$status[1] != "ok") stop("The full-cohort fit failed: ", rows$reason[1])
  full <- records[[1]]
  selections <- lapply(records[-1L], `[[`, "selection")   # element d is draw d
  time <- cohort$patients$os_time
  event <- cohort$patients$os_event
  gamma <- lapply(stats::setNames(spec$arms, spec$arms), function(arm) {
    r3_no_information_brier(time, event, full$predictions$risk3[, arm], spec$horizon)
  })
  table_path <- function(name) file.path(DIRS$tables, paste0("r4_refit_", name, ".csv"))
  write_table <- function(data, name) write_csv_atomic(r3_round(data), table_path(name))

  # The Round 3 tables rebuilt from draws 0..60 of this run, byte for byte.
  prefix_dir <- file.path(root, "prefix_tables")
  dir.create(prefix_dir, showWarnings = FALSE)
  prefix_rows <- rows[rows$draw <= r4$prefix_draws, , drop = FALSE]
  rebuilt <- list(
    draws = r3_round(prefix_rows),
    summary = r3_round(r3_summarize(prefix_rows, gamma, spec)),
    arms = r3_round(r3_arm_summary(prefix_rows, spec)),
    selection = r3_selection_table(prefix_rows, cohort$symbols)
  )
  prefix_tables <- do.call(rbind, lapply(names(rebuilt), function(name) {
    mine <- file.path(prefix_dir, paste0("r3_full_refit_", name, ".csv"))
    theirs <- file.path(DIRS$tables, paste0("r3_full_refit_", name, ".csv"))
    write_csv_atomic(rebuilt[[name]], mine)
    a <- utils::read.csv(mine, stringsAsFactors = FALSE)
    b <- utils::read.csv(theirs, stringsAsFactors = FALSE)
    data.frame(table = paste0("r3_full_refit_", name, ".csv"),
               committed_md5 = unname(tools::md5sum(theirs)), rebuilt_md5 = unname(tools::md5sum(mine)),
               bytes_identical = unname(tools::md5sum(theirs) == tools::md5sum(mine)),
               values_identical = isTRUE(all.equal(a, b, tolerance = 0)),
               values_within_tolerance = isTRUE(all.equal(a, b, tolerance = r4$prefix_tolerance)),
               stringsAsFactors = FALSE)
  }))
  write_table(prefix_tables, "prefix_tables")
  if (!all(prefix_tables$values_within_tolerance)) stop("The Round 3 tables were not reproduced.")

  prefix_ids <- 0:r4$prefix_draws
  prefix <- r4_prefix_check(records[prefix_ids + 1L], prefix_ids, key, R3_DRAWS)
  write_table(prefix, "prefix_check")
  if (!r4_comparison_passes(prefix, r4$prefix_tolerance)) stop("The Round 3 prefix was not reproduced.")

  rerun_ids <- r4_rerun_ids(r4)
  reruns <- r4_read_records(file.path(root, "rerun", "draws"), rerun_ids, key, streams)
  rerun <- do.call(rbind, lapply(seq_along(rerun_ids), function(i) {
    r4_compare_records(reruns[[i]], records[[rerun_ids[i] + 1L]])
  }))
  write_table(rerun, "rerun_check")

  write_table(r4_estimates(rows, gamma, spec, r4, k_all), "summary")
  convergence <- do.call(rbind, lapply(ks, function(k) r4_estimates(rows, gamma, spec, r4, k)))
  write_table(convergence, "convergence")
  write_table(r4_arm_table(rows, spec), "arms")
  write_table(rows, "draws")
  write_table(r4_validity(rows, spec, ks), "validity")
  stability <- do.call(rbind, lapply(ks, function(k) r4_stability(rows, selections, full$selection, r4, k)))
  write_table(stability, "stability")
  selection <- r4_selection_table(rows, selections, full$selection, cohort$symbols, ks)
  write_table(selection, "selection")

  dir.create(DIRS$figures, showWarnings = FALSE)
  r4_figure_convergence(convergence, file.path(DIRS$figures, "r4_refit_convergence.png"))
  r4_figure_selection(selection, k_all, file.path(DIRS$figures, "r4_refit_selection.png"))

  # Patient-level, ignored: the input of WP5.
  predictions <- r4_oob_predictions(records, cohort$patients, cohort$symbols)
  r4_write_gz(predictions, file.path(root, "oob_predictions.csv.gz"))
  r4_write_gz(cohort$patients[c("patient_barcode", "os_time", "os_event", "age", "sex", "stage", "grade")],
              file.path(root, "patients.csv.gz"))

  seconds <- vapply(records, `[[`, numeric(1), "seconds")
  rerun_seconds <- vapply(reruns, `[[`, numeric(1), "seconds")
  launches <- utils::read.csv(file.path(root, "launches.csv"), stringsAsFactors = FALSE)
  write_table(launches, "launches")
  fault_files <- list.files(root, "^runtime_faults_.*\\.csv$", recursive = TRUE, full.names = TRUE)
  faults <- if (length(fault_files)) do.call(rbind, lapply(fault_files, utils::read.csv)) else NULL
  crash_file <- file.path(root, "logs", "crashes.csv")
  crashes <- if (file.exists(crash_file)) nrow(utils::read.csv(crash_file)) else 0L
  set_aside <- length(list.files(c(r4_set_aside_dir(file.path(root, "draws")),
                                   r4_set_aside_dir(file.path(root, "rerun", "draws")))))
  item <- function(name, value) data.frame(item = name, value = as.character(value), stringsAsFactors = FALSE)
  items <- function(prefix, x) item(paste0(prefix, names(x)), unname(x))
  write_table(rbind(
    item("spec_version", paste0(r4$version, " (fits: ", spec$version, ")")),
    item("stream_seed_round3", spec$seed),
    item("seed_new_randomness", r4$seed_new),
    item("bootstrap_draws", k_all),
    item("rerun_draw_ids", paste(rerun_ids, collapse = " ")),
    item("rerun_draws_identical_row_predictions_gene_sets",
         sum(rerun$row_identical & rerun$predictions_identical & rerun$gene_sets_identical)),
    item("prefix_draws_compared", nrow(prefix)),
    item("prefix_draws_identical_row_and_predictions", sum(prefix$row_identical & prefix$predictions_identical)),
    item("draws_failed", sum(rows$status == "failed")),
    item("draws_brier_unsupported", sum(rows$status == "brier_unsupported")),
    item("runtime_fault_retries_in_kept_and_set_aside_records", if (is.null(faults)) 0L else nrow(faults)),
    item("worker_process_crashes", crashes),
    item("records_set_aside", set_aside),
    item("oob_prediction_rows", nrow(predictions)),
    item("fit_seconds_sum_draws_0_to_500", round(sum(seconds))),
    item("fit_seconds_median", round(stats::median(seconds[-1]), 1)),
    item("fit_seconds_max", round(max(seconds), 1)),
    item("fit_seconds_sum_rerun", round(sum(rerun_seconds))),
    item("first_fit_finished", min(vapply(records, `[[`, character(1), "finished"))),
    item("last_fit_finished", max(vapply(c(records, reruns), `[[`, character(1), "finished"))),
    item("supervised_wall_seconds_sum", sum(launches$wall_seconds)),
    item("first_launch", launches$started[1]),
    item("last_finish", launches$finished[nrow(launches)]),
    item("peak_worker_working_set_mib", max(launches$peak_worker_working_set_mib)),
    items("input_md5:", key$inputs),
    items("source_md5:", key$sources),
    items("version:", key$versions),
    item("cohort_digest", paste(key$cohort, collapse = " ")),
    item("cohort_patients", nrow(cohort$patients)),
    item("cohort_deaths", sum(event)),
    item("finalized", format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"))
  ), "provenance")
  r4_say("Tables, figures and the WP5 prediction file written.")
  invisible(TRUE)
}
