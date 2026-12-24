# Round 4, WP4: the Round 3 v1.1 selection-aware fit, instrumented and checkpointed.
#
# Every fitted quantity comes from analysis/functions/r3_full_refit.R and the
# functions it calls, all unchanged. This file only (a) records the gene sets
# that select_hydra_gene() holds on entry (reproducible DEGs) and on exit (the
# genes passing every gate, the "shortlist"), and (b) writes keyed draw records.
# Its hash is part of the checkpoint key. See docs/R4_REFIT.md.
#
# Callers source analysis/r4/refit/setup.R first.

r4_spec <- function() {
  list(
    version = "r4-refit-1",
    fit_spec_version = "r3-full-refit-1.1",
    draws = 500L,
    prefix_draws = 60L,
    convergence = c(60L, 100L, 250L, 500L),
    seed_new = 2026122304L,          # only for new randomness; never replaces a draw stream
    rerun_draws = 20L,
    prefix_tolerance = 1e-8,
    mc_resamples = 2000L,
    # A failed draw with another message is re-executed on its stream.
    statistical_failure_pattern = paste(c("level_without_death", "No event in the training rows",
                                          "Arms do not share comparable pairs"), collapse = "|"),
    max_reexecutions = 3L
  )
}

# Returns a copy of select_hydra_gene() with two statements prepended: record the
# input genes now, and the genes still in `de` when the function returns. The
# selection code itself is the original body.
r4_instrument_selection <- function(original, capture) {
  statements <- as.list(body(original))
  if (!identical(statements[[1]], as.name("{"))) stop("Unexpected form of select_hydra_gene().")
  instrumented <- original
  body(instrumented) <- as.call(c(
    as.name("{"),
    quote(r4_capture$repro <- de$gene_id),
    quote(on.exit(r4_capture$shortlist <- de$gene_id, add = TRUE)),
    statements[-1L]
  ))
  holder <- new.env(parent = environment(original))
  holder$r4_capture <- capture
  environment(instrumented) <- holder
  instrumented
}

# r3_fit_pipeline() with the instrumented selection visible to it alone.
r4_fit_pipeline <- function(cohort, rows, normal_keep, ridge_foldid, spec, ...) {
  capture <- new.env(parent = emptyenv())
  holder <- new.env(parent = environment(r3_fit_pipeline))
  holder$select_hydra_gene <- r4_instrument_selection(select_hydra_gene, capture)
  pipeline <- r3_fit_pipeline
  environment(pipeline) <- holder
  fit <- pipeline(cohort, rows, normal_keep, ridge_foldid, spec, ...)
  shortlist <- as.character(capture$shortlist)
  repro <- as.character(capture$repro)
  if (length(shortlist) != fit$hydra_n_pass || length(repro) != fit$repro_degs ||
      (length(shortlist) && !identical(shortlist[1], fit$hydra_gene))) {
    stop("The captured gene sets disagree with the fit.")
  }
  fit$shortlist <- shortlist
  fit$repro_ids <- repro
  fit
}

r4_run_draw <- function(cohort, draw, stream, spec, fit_fun = r4_fit_pipeline) {
  captured <- NULL
  wrapped <- function(cohort, rows, normal_keep, folds, spec) {
    fit <- fit_fun(cohort, rows, normal_keep, folds, spec)
    captured <<- list(shortlist = fit$shortlist, repro = fit$repro_ids)
    fit
  }
  result <- r3_run_draw(cohort, draw, stream, spec, wrapped)
  result$selection <- captured
  result
}

# ---- checkpoints ----------------------------------------------------------------

r4_set_aside_dir <- function(directory) file.path(directory, "set_aside")

r4_set_aside_count <- function(directory, draw, why = "failed") {
  length(list.files(r4_set_aside_dir(directory), sprintf("^draw_%03d_%s_", draw, why)))
}

# Moves a record that will be recomputed. Nothing is deleted.
r4_set_aside <- function(directory, draw, why) {
  dir.create(r4_set_aside_dir(directory), showWarnings = FALSE)
  target <- file.path(r4_set_aside_dir(directory),
                      sprintf("draw_%03d_%s_%d.rds", draw, why, r4_set_aside_count(directory, draw, why) + 1L))
  if (!file.rename(r3_draw_path(directory, draw), target)) stop("Could not set aside draw ", draw, ".")
}

# A kept record is one that succeeded, failed for a statistical reason, or has
# already been re-executed the maximum number of times.
r4_is_final <- function(record, r4, set_aside) {
  record$row$status != "failed" || grepl(r4$statistical_failure_pattern, record$row$reason) ||
    set_aside >= r4$max_reexecutions
}

# Runs or reuses one draw. The retry rule is r3_do_draw's: a machine fault
# re-executes the same stream. Records are written atomically and read back.
r4_do_draw <- function(cohort, draw, stream, spec, r4, key, directory, fit_fun = r4_fit_pipeline,
                       pause = 30) {
  path <- r3_draw_path(directory, draw)
  draw_key <- c(key, list(draw = draw, stream = stream))
  if (file.exists(path)) {
    record <- r3_read_record(path, draw_key)
    if (is.null(record)) {
      r4_set_aside(directory, draw, "stale")
    } else if (r4_is_final(record, r4, r4_set_aside_count(directory, draw))) {
      return(list(draw = draw, status = record$row$status, seconds = record$seconds, reused = TRUE,
                  faults = 0L))
    } else {
      r4_set_aside(directory, draw, "failed")
    }
  }
  faults <- 0L
  repeat {
    started <- proc.time()[["elapsed"]]
    result <- r4_run_draw(cohort, draw, stream, spec, fit_fun)
    seconds <- proc.time()[["elapsed"]] - started
    fault <- result$row$status == "failed" && grepl(spec$runtime_fault_pattern, result$row$reason)
    if (!fault) break
    faults <- faults + 1L
    log_path <- file.path(directory, sprintf("runtime_faults_%d.csv", Sys.getpid()))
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
                 selection = result$selection, seconds = seconds, runtime_faults = faults,
                 finished = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"))
  r2_write_atomic(record, path)
  if (!identical(r3_read_record(path, draw_key), record)) stop("Draw ", draw, " did not read back.")
  list(draw = draw, status = record$row$status, seconds = seconds, reused = FALSE, faults = faults)
}
