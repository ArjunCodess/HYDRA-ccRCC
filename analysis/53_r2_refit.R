# Reduced TCGA clinical versus clinical-plus-ridge refit on patient bootstraps,
# scored out of bag. See docs/R2_REFIT.md for the frozen specification.
#
# Full run:  Rscript analysis/53_r2_refit.R
# Pilot:     Rscript analysis/53_r2_refit.R --draws 10 --output-dir tmp/r2-refit/pilot
#
# This is not the HYDRA pipeline: no differential expression, survival screen,
# external dataset or stage-31 result enters a fit.

started <- proc.time()[["elapsed"]]
source("analysis/00_config.R")
source("analysis/functions/io.R")
source("analysis/functions/tcga_metadata.R")
source("analysis/functions/patient_samples.R")
source("analysis/functions/r2_refit.R")
suppressPackageStartupMessages(library(survival))

spec <- r2_spec()
options <- list(draws = as.character(spec$planned_draws), `output-dir` = "")
arguments <- commandArgs(trailingOnly = TRUE)
while (length(arguments)) {
  name <- sub("^--", "", arguments[1])
  if (length(arguments) < 2L || !startsWith(arguments[1], "--") || !name %in% names(options)) {
    stop("Usage: 53_r2_refit.R [--draws N] [--output-dir DIR]")
  }
  options[[name]] <- arguments[2]
  arguments <- arguments[-(1:2)]
}
if (!grepl("^[1-9][0-9]*$", options$draws)) stop("--draws must be a positive integer.")
n_draws <- as.integer(options$draws)
to_results <- !nzchar(options$`output-dir`)
if (to_results && n_draws < 100L) stop("Fewer than 100 draws need --output-dir.")
table_dir <- if (to_results) DIRS$tables else options$`output-dir`
scratch <- if (to_results) file.path("tmp", "r2-refit", "full") else options$`output-dir`
dir.create(scratch, recursive = TRUE, showWarnings = FALSE)

say <- function(...) {
  message(...)
  flush(stderr())
}

inputs <- r2_check_inputs(c(FILES$tcga_se, FILES$tcga_clinical),
                          file.path(DIRS$tables, "input_manifest.csv"))
sources <- c("analysis/53_r2_refit.R", "analysis/functions/r2_refit.R",
             "analysis/functions/tcga_metadata.R", "analysis/functions/patient_samples.R",
             "analysis/functions/io.R", "analysis/00_config.R")
packages <- c("survival", "SummarizedExperiment", "dplyr", "readr")
key <- list(
  spec = spec, inputs = inputs, sources = tools::md5sum(sources),
  versions = c(R = as.character(getRversion()),
               vapply(packages, function(p) as.character(utils::packageVersion(p)), character(1)))
)

cohort <- r2_load_cohort(FILES$tcga_se, FILES$tcga_clinical, spec)
key$cohort <- r2_cohort_digest(cohort)
invisible(gc())
loaded <- proc.time()[["elapsed"]]
say("Cohort digest (patients, log CPM, detection): ", paste(key$cohort, collapse = " "))
say(sprintf("Cohort: %d patients, %d deaths, %d of %d genes reach the count threshold in some patient. Loaded in %.0f s.",
            nrow(cohort$patients), sum(cohort$patients$os_event), nrow(cohort$log_cpm),
            cohort$genes_measured, loaded - started))

# Progress shows status and time only, so a pilot does not reveal any metric.
records <- r2_run_draws(
  cohort, r2_draw_streams(spec$seed, n_draws), spec, key, file.path(scratch, "draws"),
  progress = function(draw, status, seconds, reused) {
    say(sprintf("Draw %d/%d %s %.1f s%s", draw, n_draws, status, seconds, if (reused) " (reused)" else ""))
  }
)

draws <- do.call(rbind, lapply(records, `[[`, "row"))
numeric <- vapply(draws, is.double, logical(1))
draws[numeric] <- lapply(draws[numeric], signif, digits = 12)
summary_table <- r2_summarize(draws, spec)
numeric <- vapply(summary_table, is.double, logical(1))
summary_table[numeric] <- lapply(summary_table[numeric], signif, digits = 12)
write_csv_atomic(draws, file.path(table_dir, "r2_refit_draws.csv"))
write_csv_atomic(summary_table, file.path(table_dir, "r2_refit_summary.csv"))

peak <- if (.Platform$OS.type == "windows") {
  tryCatch(as.numeric(system2("powershell", c("-NoProfile", "-Command", shQuote(sprintf(
    "(Get-Process -Id %d).PeakWorkingSet64", Sys.getpid()))), stdout = TRUE)) / 2^20,
    error = function(e) NA_real_)
} else NA_real_
seconds <- vapply(records, `[[`, numeric(1), "seconds")
reused <- vapply(records, `[[`, logical(1), "reused")
runtime <- data.frame(
  finished = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), draws = n_draws, reused = sum(reused),
  failed = sum(draws$status == "failed"), load_seconds = loaded - started,
  fit_seconds = sum(seconds[!reused]), median_draw_seconds = stats::median(seconds),
  max_draw_seconds = max(seconds), total_seconds = proc.time()[["elapsed"]] - started,
  peak_working_set_mib = peak,
  scratch_mib = sum(file.size(list.files(scratch, recursive = TRUE, full.names = TRUE))) / 2^20
)
log_path <- file.path(scratch, "runtime.csv")
utils::write.table(runtime, log_path, sep = ",", row.names = FALSE, append = file.exists(log_path),
                   col.names = !file.exists(log_path))
say(paste(names(runtime), vapply(runtime, format, character(1)), sep = "=", collapse = " "))
say("Tables written to ", table_dir)
