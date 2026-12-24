# WP6 ('external') entry point. Run from the repository root.
#   Rscript analysis/r4/external/run.R [--step all|reconcile|orientation|precision|simulate|recaeu|figures|
#                                       provenance] [--workers 2]
# Each step runs in its own R process. The two network steps are separate and are not run here:
#   python -I analysis/r4/external/download_recaeu.py   (inputs of the recaeu step)
#   python -I analysis/r4/external/search.py            (dated accession search log)
invisible(compiler::enableJIT(0L))
args <- commandArgs(trailingOnly = TRUE)
value_of <- function(flag, default) if (flag %in% args) args[match(flag, args) + 1L] else default
steps <- c("reconcile", "orientation", "precision", "simulate", "recaeu", "figures", "provenance")
step <- value_of("--step", "all")
workers <- value_of("--workers", "2")
stopifnot(step %in% c("all", steps), workers %in% c("1", "2"))

Sys.setenv(LC_ALL = "C", OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", R_ENABLE_JIT = "0",
           R_NSIZE = "5000000", R_VSIZE = "500M")
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")

# Aggregate the per-step records in scratch into the two tracked files. Elapsed time is kept apart
# from the provenance table so that the latter is identical between reruns on the same inputs.
collect <- function(failed = character()) {
  source("analysis/r4/external/setup.R")
  done <- setdiff(steps, "provenance")
  read_one <- function(name, suffix) {
    path <- file.path(R4X$provenance, paste0(name, "_", suffix, ".csv"))
    if (!file.exists(path)) stop("step has not been run: ", name)
    r4x_read(path)
  }
  runs <- do.call(rbind, lapply(done, read_one, suffix = "run"))
  inputs <- do.call(rbind, lapply(done, read_one, suffix = "inputs"))
  shared <- c("analysis/r4/external/setup.R", "analysis/r4/external/run.R", "analysis/r4/external/test.R",
              "analysis/tests/r4_external.R", "analysis/r4/external/search.py",
              "analysis/r4/external/download_recaeu.py")
  inputs <- rbind(data.frame(step = "shared", path = shared,
                             sha256 = vapply(shared, r4x_sha256, character(1))), inputs)
  out <- data.frame(step = inputs$step, path = inputs$path, sha256 = inputs$sha256)
  at <- match(out$step, runs$step)
  for (n in c("r_version", "survival_version", "seeds")) out[[n]] <- runs[[n]][at]
  write_csv_atomic(out, r4x_table("provenance"))
  # Checkpoint and retry counts describe one execution, so they belong with the run times.
  # The runtime file describes a full run; rebuilding the provenance alone leaves it unchanged.
  if (!is.null(failed)) {
    runs$failed_attempts <- vapply(runs$step, function(s) sum(failed == s), integer(1))
    write_csv_atomic(runs[c("step", "elapsed_seconds", "failed_attempts", "notes")], r4x_table("runtime"))
  }
  message(sprintf("WP6 provenance: %d input rows over %d steps.", nrow(out), nrow(runs)))
}

if (step == "provenance") {
  collect(NULL)
} else {
  # R on the development machine sometimes raises impossible type errors in base code (see
  # docs/R3_FULL_REFIT.md). Every step is seeded and the simulation is
  # checkpointed, so a rerun cannot change a result. Failed attempts are counted in the runtime file.
  failed <- character()
  for (s in if (step == "all") setdiff(steps, "provenance") else step) {
    message("== WP6 step ", s)
    extra <- if (s == "simulate") c("--workers", workers) else character()
    for (attempt in 1:3) {
      status <- system2(rscript, c(file.path("analysis/r4/external", paste0(s, ".R")), extra))
      if (status == 0L) break
      failed <- c(failed, s)
      message("WP6 step ", s, " failed (attempt ", attempt, " of 3, exit ", status, ")")
    }
    if (status != 0L) stop("WP6 step failed three times: ", s)
  }
  if (step == "all") collect(failed)
}
