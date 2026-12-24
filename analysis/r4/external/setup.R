# Shared setup for the WP6 step scripts. Run every step from the repository root.
invisible(compiler::enableJIT(0L))
stopifnot(Sys.setlocale("LC_ALL", "C") == "C")
options(warn = 1)
source("analysis/00_config.R")
source("analysis/functions/io.R")
source("analysis/functions/tcga_metadata.R")
source("analysis/functions/patient_samples.R")
source("analysis/functions/r2_transfer.R")
source("analysis/functions/r3_external_core.R")
source("analysis/functions/r3_external_inputs.R")
source("analysis/r4/external/functions.R")
suppressPackageStartupMessages(library(survival))

R4X <- list(scratch = "tmp/r4/external", scores = "tmp/r4/external/scores",
            provenance = "tmp/r4/external/provenance", started = proc.time()[["elapsed"]])
for (d in c(R4X$scores, R4X$provenance)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

r4x_table <- function(name) file.path(DIRS$tables, paste0("r4_external_", name, ".csv"))
r4x_read <- function(path) read.csv(path, stringsAsFactors = FALSE)

r4x_write <- function(data, name) {
  for (n in names(data)) if (is.double(data[[n]])) data[[n]] <- signif(data[[n]], 10)
  write_csv_atomic(data, r4x_table(name))
}

r4x_sha256 <- function(path) {
  stopifnot(file.exists(path))
  digest::digest(path, algo = "sha256", file = TRUE)
}

# Input hashes, software versions, seeds, elapsed time and notes of one step.
r4x_finish <- function(step, inputs, seeds = NA_integer_, notes = "") {
  input_rows <- data.frame(step = step, path = inputs, sha256 = vapply(inputs, r4x_sha256, character(1)))
  write_csv_atomic(input_rows, file.path(R4X$provenance, paste0(step, "_inputs.csv")))
  run <- data.frame(step = step, r_version = paste(R.version$major, R.version$minor, sep = "."),
                    survival_version = as.character(utils::packageVersion("survival")),
                    seeds = paste(seeds, collapse = ";"), notes = notes,
                    elapsed_seconds = round(proc.time()[["elapsed"]] - R4X$started, 1))
  write_csv_atomic(run, file.path(R4X$provenance, paste0(step, "_run.csv")))
  message(sprintf("WP6 step %s finished in %.1f seconds.", step, run$elapsed_seconds))
}
