# Run the R tests that need no raw data, and the Round 4 Python tests (analysis/tests/r4_*.py), which
# verify.py's test_*.py pattern does not discover. CI (.github/workflows/r-tests.yml) and local checks use
# this same entry point, from the repository root:
#   Rscript environment/r4/run_r_tests.R
# Options:
#   --library DIR  see only DIR and R's base library (default: environment/R-library plus .libPaths())
#   --only REGEX   run the matching test files
#   --list         print the test files and stop
#   --in-place     run in this checkout. Opt-in: sections that find local data under data/ or tmp/
#                  then run too, apart from those switched off by R3_SKIP_LOCAL and R4_SKIP_LOCAL.
#
# By default the files Git would commit (tracked plus untracked, not ignored) are copied to a
# temporary directory and the tests run there, so data/ and tmp/ are absent exactly as on CI and
# nothing in the checkout is written.

args <- commandArgs(trailingOnly = TRUE)
flag <- function(name) name %in% args
value <- function(name) {
  i <- match(name, args)
  if (is.na(i)) return(NULL)
  if (i == length(args)) stop(name, " needs a value.")
  args[i + 1L]
}
if (!file.exists("environment/r4/run_r_tests.R")) stop("Run from the repository root.")

# Synthetic fixtures (some also read tracked aggregate tables).
synthetic <- c(
  "test_identity_and_endpoints.R", "test_frozen_normalization.R", "test_nested_benchmark.R",
  "test_null_checkpointing.R", "test_run_manifest.R", "test_r2_refit.R", "test_r2_transfer.R",
  "r3_full_refit_test.R", "test_r3_baselines.R", "test_r3_external.R"
)
# Consistency checks of the committed tables and paper macros.
committed <- c("test_limitations_sensitivity.R", "test_plate_sensitivity.R", "test_candidate_ledger.R")

present <- list.files("analysis/tests", pattern = "\\.R$")
round4_tests <- present[grepl("^r4_", present)]
unlisted <- setdiff(present, c(synthetic, committed, round4_tests))
if (length(unlisted)) {
  stop("Add these R tests to environment/r4/run_r_tests.R: ", paste(unlisted, collapse = ", "))
}
absent <- setdiff(c(synthetic, committed), present)
if (length(absent)) stop("Listed R tests are missing: ", paste(absent, collapse = ", "))

# Round 4 packages add tests as analysis/r4/<id>/test.R, analysis/tests/r4_<id>.R or both. A test.R
# that only sources its r4_<id>.R is not run twice.
entry <- Sys.glob("analysis/r4/*/test.R")
body <- vapply(entry, function(f) paste(readLines(f, warn = FALSE), collapse = "\n"), character(1))
covered <- round4_tests[vapply(round4_tests, function(t) any(grepl(t, body, fixed = TRUE)), logical(1))]
python_tests <- Sys.glob("analysis/tests/r4_*.py")
tests <- c(file.path("analysis/tests", c(synthetic, committed, setdiff(round4_tests, covered))), entry,
           python_tests)

only <- value("--only")
if (!is.null(only)) tests <- grep(only, tests, value = TRUE)
if (!length(tests)) stop("No test matches.")
if (flag("--list")) {
  writeLines(tests)
  quit(status = 0L)
}

library_option <- value("--library")
if (is.null(library_option)) {
  local_library <- file.path("environment", "R-library")
  libraries <- c(if (dir.exists(local_library)) local_library, .libPaths())
  libraries <- unique(normalizePath(libraries, winslash = "/", mustWork = TRUE))
  Sys.setenv(R_LIBS = paste(libraries, collapse = .Platform$path.sep))
} else {
  Sys.setenv(R_LIBS = normalizePath(library_option, winslash = "/", mustWork = TRUE),
             R_LIBS_USER = "NULL", R_LIBS_SITE = "NULL")
}
# R_ENABLE_JIT=0 and LC_ALL=C match the settings run_pipeline.ps1 records for its R steps. Several
# tests require Sys.setlocale("LC_ALL", "C") to report "C", which on Linux needs a C-locale start.
Sys.setenv(R3_SKIP_LOCAL = "1", R4_SKIP_LOCAL = "1", R_ENABLE_JIT = "0", LC_ALL = "C",
           OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")

logs <- tempfile("r-test-logs-")
dir.create(logs)
if (!flag("--in-place")) {
  files <- character()
  if (nzchar(Sys.which("git")) && dir.exists(".git")) {
    files <- system2("git", c("-c", "core.quotepath=off", "ls-files", "--cached", "--others",
                              "--exclude-standard"), stdout = TRUE)
  }
  if (!length(files)) {
    # A source copy without Git, such as a downloaded archive: leave out data and libraries by name.
    files <- list.files(".", recursive = TRUE, all.files = TRUE, no.. = TRUE)
    files <- files[!grepl("^(data|tmp|\\.git|renv|environment/R-library)/|__pycache__", files)]
  }
  files <- files[file.exists(files)]
  workspace <- tempfile("hydra-r-tests-")
  for (directory in unique(file.path(workspace, dirname(files)))) {
    dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  }
  copied <- file.copy(files, file.path(workspace, files))
  if (!all(copied)) stop("Could not copy: ", paste(files[!copied], collapse = ", "))
  origin <- setwd(workspace)
  message("Isolated workspace with ", length(files), " files: ", workspace)
}

rscript <- file.path(R.home("bin"), "Rscript")
python <- Filter(nzchar, Sys.which(c("python", "python3")))
if (any(grepl("\\.py$", tests)) && !length(python)) stop("Python was not found on PATH.")
results <- data.frame(test = tests, status = NA_integer_, seconds = NA_real_)
for (i in seq_along(tests)) {
  log <- file.path(logs, paste0(i, ".log"))
  started <- proc.time()[["elapsed"]]
  is_python <- grepl("\\.py$", tests[i])
  results$status[i] <- system2(if (is_python) python[[1L]] else rscript,
                               c(if (is_python) "-B" else "--vanilla", shQuote(tests[i])),
                               stdout = log, stderr = log)
  results$seconds[i] <- round(proc.time()[["elapsed"]] - started, 1)
  lines <- readLines(log, warn = FALSE)
  cat(sprintf("\n%s %s (%.1f s)\n", if (results$status[i] == 0L) "PASS" else "FAIL",
              tests[i], results$seconds[i]))
  if (results$status[i] == 0L) {
    writeLines(grep("skip", lines, ignore.case = TRUE, value = TRUE))
  } else {
    writeLines(utils::tail(lines, 60L))
  }
}

if (!flag("--in-place")) {
  setwd(origin)
  unlink(workspace, recursive = TRUE)
}
unlink(logs, recursive = TRUE)
failed <- results$test[results$status != 0L]
cat(sprintf("\n%d of %d test files passed in %.0f s.\n", nrow(results) - length(failed),
            nrow(results), sum(results$seconds)))
if (length(failed)) {
  cat("Failed:", paste(failed, collapse = ", "), "\n")
  quit(status = 1L)
}
