# Round 3, package A: selection-aware bootstrap refit of the HYDRA pipeline
# (training-only DESeq2, reproducible-DEG filter, survival gates, one-gene Cox,
# ridge tuning), scored against the clinical model. docs/R3_FULL_REFIT.md holds
# the frozen specification.
#
# Full run:   Rscript analysis/r3_full_refit.R --workers 3
# Replicate:  Rscript analysis/r3_full_refit.R --workers 3 --output-dir tmp/r3-full-refit/replicate
# Pilot:      Rscript analysis/r3_full_refit.R --draws 2 --workers 1 --output-dir tmp/r3-full-refit/pilot
#
# A run with fewer than the planned draws writes only a status and timing table,
# so a pilot cannot reveal a comparative metric or overwrite the results tables.

started <- proc.time()[["elapsed"]]
source("analysis/00_config.R")
source("analysis/functions/io.R")
source("analysis/functions/tcga_metadata.R")
source("analysis/functions/patient_samples.R")
source("analysis/functions/frozen_normalization.R")
source("analysis/functions/nested_benchmark.R")
source("analysis/functions/r2_refit.R")
source("analysis/functions/r3_full_refit.R")
suppressPackageStartupMessages({
  library(survival)
  library(DESeq2)
})

spec <- r3_spec()
options <- list(draws = as.character(spec$planned_draws), `output-dir` = "", workers = "1")
arguments <- commandArgs(trailingOnly = TRUE)
while (length(arguments)) {
  name <- sub("^--", "", arguments[1])
  if (length(arguments) < 2L || !startsWith(arguments[1], "--") || !name %in% names(options)) {
    stop("Usage: r3_full_refit.R [--draws N] [--workers W] [--output-dir DIR]")
  }
  options[[name]] <- arguments[2]
  arguments <- arguments[-(1:2)]
}
for (name in c("draws", "workers")) {
  if (!grepl("^[1-9][0-9]*$", options[[name]])) stop("--", name, " must be a positive integer.")
}
n_draws <- as.integer(options$draws)
n_workers <- as.integer(options$workers)
full_run <- n_draws == spec$planned_draws
to_results <- !nzchar(options$`output-dir`)
if (to_results && !full_run) stop("A run with other than the planned ", spec$planned_draws,
                                  " draws needs --output-dir.")
if (n_draws > spec$planned_draws) stop("More draws than the frozen specification plans.")
table_dir <- if (to_results) DIRS$tables else options$`output-dir`
scratch <- if (to_results) file.path("tmp", "r3-full-refit", "full") else options$`output-dir`
draw_dir <- file.path(scratch, "draws")
dir.create(draw_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

say <- function(...) {
  message(format(Sys.time(), "%H:%M:%S "), ...)
  flush(stderr())
}

geo_paths <- file.path(DIRS$tables, c("gse40435_limma_tumor_vs_normal.csv",
                                      "gse53757_limma_tumor_vs_normal.csv"))
inputs <- c(r2_check_inputs(c(FILES$tcga_se, FILES$tcga_clinical),
                            file.path(DIRS$tables, "input_manifest.csv")),
            tools::md5sum(geo_paths))
sources <- c("analysis/r3_full_refit.R", "analysis/functions/r3_full_refit.R",
             "analysis/functions/nested_benchmark.R", "analysis/functions/frozen_normalization.R",
             "analysis/functions/r2_refit.R", "analysis/functions/tcga_metadata.R",
             "analysis/functions/patient_samples.R", "analysis/functions/io.R", "analysis/00_config.R")
packages <- c("DESeq2", "survival", "glmnet", "dplyr", "readr", "SummarizedExperiment",
              "AnnotationDbi", "org.Hs.eg.db")
key <- list(
  spec = spec, inputs = inputs, sources = tools::md5sum(sources),
  versions = c(R = as.character(getRversion()),
               vapply(packages, function(p) as.character(utils::packageVersion(p)), character(1)))
)

cohort <- r3_load_cohort(FILES$tcga_se, FILES$tcga_clinical, geo_paths, spec)
key$cohort <- r3_cohort_digest(cohort)
invisible(gc())
loaded <- proc.time()[["elapsed"]]
say("Cohort digest: ", paste(key$cohort, collapse = " "))
say(sprintf("Cohort: %d patients, %d deaths, %d normals, %d of %d genes kept. Loaded in %.0f s.",
            nrow(cohort$patients), sum(cohort$patients$os_event), nrow(cohort$normals),
            nrow(cohort$tumor_counts), cohort$genes_measured, loaded - started))

# Stream 1 belongs to the full-cohort fit (draw 0); stream b + 1 to draw b.
streams <- r2_draw_streams(spec$seed, n_draws + 1L)
draw_ids <- 0:n_draws
report <- function(x) say(sprintf("Draw %d %s %.0f s%s", x$draw, x$status, x$seconds,
                                  if (x$reused) " (reused)" else ""))
worker_pids <- Sys.getpid()
if (n_workers == 1L) {
  results <- lapply(draw_ids, function(d) {
    x <- r3_do_draw(cohort, d, streams[[d + 1L]], spec, key, draw_dir)
    report(x)
    x
  })
} else {
  cluster <- parallel::makePSOCKcluster(n_workers)
  on.exit(parallel::stopCluster(cluster), add = TRUE)
  root <- getwd()
  parallel::clusterCall(cluster, function(dir) {
    setwd(dir)
    source("analysis/00_config.R")
    source("analysis/functions/io.R")
    source("analysis/functions/tcga_metadata.R")
    source("analysis/functions/patient_samples.R")
    source("analysis/functions/frozen_normalization.R")
    source("analysis/functions/nested_benchmark.R")
    source("analysis/functions/r2_refit.R")
    source("analysis/functions/r3_full_refit.R")
    suppressPackageStartupMessages({
      library(survival)
      library(DESeq2)
    })
    invisible(NULL)
  }, root)
  worker_pids <- c(worker_pids, unlist(parallel::clusterCall(cluster, Sys.getpid)))
  parallel::clusterExport(cluster, c("cohort", "streams", "spec", "key", "draw_dir"))
  results <- parallel::clusterApplyLB(cluster, draw_ids, function(d) {
    r3_do_draw(cohort, d, streams[[d + 1L]], spec, key, draw_dir)
  })
  invisible(lapply(results, report))
}

records <- lapply(draw_ids, function(d) {
  record <- r3_read_record(r3_draw_path(draw_dir, d), c(key, list(draw = d, stream = streams[[d + 1L]])))
  if (is.null(record)) stop("Draw record ", d, " is missing or has a different key.")
  record
})
rows <- do.call(rbind, lapply(records, `[[`, "row"))
seconds <- vapply(records, `[[`, numeric(1), "seconds")
reused <- vapply(results, `[[`, logical(1), "reused")

status <- data.frame(draw = rows$draw, status = rows$status, reason = rows$reason,
                     stringsAsFactors = FALSE)
if (full_run) {
  full <- records[[1]]
  if (rows$status[1] != "ok") stop("The full-cohort fit failed: ", rows$reason[1])
  gamma <- lapply(stats::setNames(spec$arms, spec$arms), function(arm) {
    r3_no_information_brier(cohort$patients$os_time, cohort$patients$os_event,
                            full$predictions$risk3[, arm], spec$horizon)
  })
  summary_table <- r3_round(r3_summarize(rows, gamma, spec))
  arm_table <- r3_round(r3_arm_summary(rows, spec))
  selection <- r3_selection_table(rows, cohort$symbols)
  write_csv_atomic(r3_round(rows), file.path(table_dir, "r3_full_refit_draws.csv"))
  write_csv_atomic(summary_table, file.path(table_dir, "r3_full_refit_summary.csv"))
  write_csv_atomic(arm_table, file.path(table_dir, "r3_full_refit_arms.csv"))
  write_csv_atomic(selection, file.path(table_dir, "r3_full_refit_selection.csv"))
} else {
  write_csv_atomic(status, file.path(table_dir, "r3_full_refit_status.csv"))
}

peak <- if (.Platform$OS.type == "windows") {
  vapply(worker_pids, function(pid) tryCatch(as.numeric(system2("powershell", c("-NoProfile", "-Command",
    shQuote(sprintf("(Get-Process -Id %d).PeakWorkingSet64", pid))), stdout = TRUE)) / 2^20,
    error = function(e) NA_real_), numeric(1))
} else NA_real_
runtime <- data.frame(
  finished = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), draws = n_draws, workers = n_workers,
  reused = sum(reused), failed = sum(rows$status == "failed"), load_seconds = loaded - started,
  fit_seconds_sum = sum(seconds[!reused]), full_fit_seconds = seconds[1],
  median_draw_seconds = stats::median(seconds[-1]), max_draw_seconds = max(seconds[-1]),
  total_seconds = proc.time()[["elapsed"]] - started,
  peak_working_set_mib_max = max(peak, na.rm = TRUE), peak_working_set_mib_sum = sum(peak, na.rm = TRUE),
  scratch_mib = sum(file.size(list.files(scratch, recursive = TRUE, full.names = TRUE))) / 2^20
)
log_path <- file.path(scratch, "runtime.csv")
utils::write.table(runtime, log_path, sep = ",", row.names = FALSE, append = file.exists(log_path),
                   col.names = !file.exists(log_path))
say(paste(names(runtime), vapply(runtime, format, character(1)), sep = "=", collapse = " "))
say("Tables written to ", table_dir)
