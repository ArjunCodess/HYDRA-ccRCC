# Round 4, WP4: the Round 3 v1.1 refit extended to 500 draws. docs/R4_REFIT.md.
#
#   Rscript --no-init-file analysis/r4/refit/run.R --draws 500 --workers 2 [--time-budget-min 115]
#   Rscript --no-init-file analysis/r4/refit/run.R --draws 5 --workers 2        # pilot
#
# This process only supervises: it starts worker processes, restarts them after
# they recycle or crash, and stops starting fits before the time budget ends.
# Relaunching the same command resumes from the keyed draw records. In order:
# draws 0..60, the comparison with Round 3 (must pass), draws 61..500, the
# independent rerun of 20 draws, then the tables. A run with fewer than 500 draws
# writes nothing under results/.

source("analysis/r4/refit/setup.R")
source("analysis/r4/refit/summarize.R")

spec <- r3_spec()
r4 <- r4_spec()
options <- list(draws = as.character(r4$draws), workers = "2", `time-budget-min` = "0",
                `min-free-gib` = "6", `max-fits` = "40")
arguments <- commandArgs(trailingOnly = TRUE)
while (length(arguments)) {
  name <- sub("^--", "", arguments[1])
  if (length(arguments) < 2L || !startsWith(arguments[1], "--") || !name %in% names(options)) {
    stop("Usage: run.R [--draws N] [--workers W] [--time-budget-min M] [--min-free-gib G] [--max-fits F]")
  }
  options[[name]] <- arguments[2]
  arguments <- arguments[-(1:2)]
}
n_draws <- as.integer(options$draws)
n_workers <- as.integer(options$workers)
budget <- as.numeric(options$`time-budget-min`)
min_free <- as.numeric(options$`min-free-gib`)
max_fits <- as.integer(options$`max-fits`)
if (!isTRUE(n_draws >= 1L && n_draws <= r4$draws)) stop("--draws must be between 1 and ", r4$draws, ".")
if (!isTRUE(n_workers >= 1L && n_workers <= 2L)) stop("--workers must be 1 or 2.")

started <- Sys.time()
deadline <- if (budget > 0) as.numeric(started) + 60 * budget else 4e9
log_dir <- file.path(R4_ROOT, "logs")
draw_dir <- file.path(R4_ROOT, "draws")
rerun_dir <- file.path(R4_ROOT, "rerun", "draws")
for (path in c(log_dir, draw_dir, rerun_dir)) dir.create(path, recursive = TRUE, showWarnings = FALSE)
streams <- r4_streams(spec, r4)
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")

# TRUE once draw d needs no further work in `directory`.
final_cache <- new.env(parent = emptyenv())
is_done <- function(directory, d) {
  path <- r3_draw_path(directory, d)
  if (!file.exists(path) || !file.exists(file.path(R4_ROOT, "key.rds"))) return(FALSE)
  stamp <- paste(file.mtime(path), file.size(path))
  cached <- final_cache[[path]]
  if (identical(cached$stamp, stamp)) return(cached$done)
  key <- c(readRDS(file.path(R4_ROOT, "key.rds")), list(draw = d, stream = streams[[d + 1L]]))
  record <- r3_read_record(path, key)
  done <- !is.null(record) && r4_is_final(record, r4, r4_set_aside_count(directory, d))
  final_cache[[path]] <- list(stamp = stamp, done = done)
  done
}

append_csv <- function(data, path) {
  utils::write.table(data, path, sep = ",", row.names = FALSE, append = file.exists(path),
                     col.names = !file.exists(path))
}

# Runs `ids` in `directory`. TRUE when complete; FALSE when the time budget ends.
supervise <- function(directory, ids, phase) {
  left <- function() ids[!vapply(ids, function(d) is_done(directory, d), logical(1))]
  pending <- left()
  if (!length(pending)) return(TRUE)
  begun <- Sys.time()
  at_start <- length(pending)
  procs <- vector("list", n_workers)
  peak <- 0
  launched <- 0L
  crashes <- 0L
  fruitless <- 0L
  repeat {
    for (slot in seq_len(n_workers)) {
      p <- procs[[slot]]
      if (!is.null(p) && p$is_alive()) next
      if (!is.null(p)) {
        status <- p$get_exit_status()
        if (!identical(status, 0L)) {
          crashes <- crashes + 1L
          fruitless <- fruitless + 1L
          r4_say(sprintf("worker slot %d exited with status %s; its draw is re-executed on the same stream",
                         slot, format(status)))
          append_csv(data.frame(time = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"), phase = phase, slot = slot,
                                pid = p$get_pid(), exit_status = status), file.path(log_dir, "crashes.csv"))
          unlink(file.path(directory, sprintf("running_%d.txt", p$get_pid())))
          if (fruitless >= 6L) stop("Six worker failures without a completed draw; see ", log_dir, ".")
        }
        procs[slot] <- list(NULL)
      }
      mine <- pending[pending %% n_workers == slot - 1L]
      mine <- mine[!vapply(mine, function(d) is_done(directory, d), logical(1))]  # `pending` may be stale
      if (!length(mine) || as.numeric(Sys.time()) + 420 > deadline) next
      if (ps::ps_system_memory()$avail / 2^30 < min_free) next
      if (ps::ps_disk_usage(normalizePath("."))$available / 2^30 < 0.5) stop("Less than 0.5 GiB of disk left.")
      ids_file <- file.path(log_dir, sprintf("ids_%s_%d.txt", phase, slot))
      writeLines(as.character(mine), ids_file)
      log_file <- file.path(log_dir, sprintf("worker_%s_%d_%s_%d.log", phase, slot,
                                             format(Sys.time(), "%d%H%M%S"), Sys.getpid()))
      procs[[slot]] <- processx::process$new(
        rscript, c("--no-init-file", "analysis/r4/refit/worker.R", directory, ids_file,
                   sprintf("%.0f", deadline), as.character(max_fits)),
        stdout = log_file, stderr = "2>&1", cleanup_tree = TRUE,
        env = c("current", LC_ALL = "C", OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1",
                MKL_NUM_THREADS = "1", R_NSIZE = "5000000", R_VSIZE = "500M"))
      launched <- launched + 1L
      if (launched > 100L) stop("More than 100 worker processes in one launch; see ", log_dir, ".")
      r4_say(sprintf("%s: worker slot %d started (pid %d, %d draws listed)", phase, slot,
                     procs[[slot]]$get_pid(), length(mine)))
      Sys.sleep(45)  # keep the two cohort loads and first DESeq2 peaks apart
    }
    alive <- vapply(procs, function(p) !is.null(p) && p$is_alive(), logical(1))
    for (p in procs[alive]) {
      value <- tryCatch(unname(ps::ps_memory_info(p$as_ps_handle())[["peak_wset"]]) / 2^20,
                        error = function(e) 0)
      peak <- max(peak, value)
    }
    now <- left()
    if (length(now) < length(pending)) {
      fruitless <- 0L
      r4_say(sprintf("%s: %d of %d draws done", phase, length(ids) - length(now), length(ids)))
    }
    pending <- now
    exited_ok <- all(vapply(procs, function(p) is.null(p) || (!p$is_alive() && identical(p$get_exit_status(), 0L)),
                            logical(1)))
    if (!any(alive) && (!length(pending) || (exited_ok && as.numeric(Sys.time()) + 420 > deadline))) break
    Sys.sleep(20)
  }
  append_csv(data.frame(started = format(begun, "%Y-%m-%dT%H:%M:%S"),
                        finished = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"), phase = phase,
                        workers = n_workers, worker_processes = launched, crashes = crashes,
                        draws_completed = at_start - length(pending), draws_left = length(pending),
                        wall_seconds = round(as.numeric(difftime(Sys.time(), begun, units = "secs"))),
                        peak_worker_working_set_mib = round(peak)),
             file.path(R4_ROOT, "launches.csv"))
  !length(pending)
}

stop_for_budget <- function() {
  r4_say("INCOMPLETE: the time budget ended. Relaunch the same command to resume.")
  quit(status = 0L)
}

# ---- draws 0..60 and the prefix comparison --------------------------------------
prefix_ids <- 0:min(n_draws, r4$prefix_draws)
if (!supervise(draw_dir, prefix_ids, "prefix")) stop_for_budget()
key <- readRDS(file.path(R4_ROOT, "key.rds"))
prefix <- r4_prefix_check(r4_read_records(draw_dir, prefix_ids, key, streams), prefix_ids, key, R3_DRAWS)
utils::write.csv(prefix, file.path(R4_ROOT, "prefix_check.csv"), row.names = FALSE)
passes <- r4_comparison_passes(prefix, r4$prefix_tolerance) && all(prefix$same_rng_stream, prefix$same_inputs)
r4_say(sprintf(paste("prefix: %d draws compared with Round 3; %d identical rows, %d identical predictions;",
                     "largest |diff| metrics %.3g, lp %.3g, risk3 %.3g; %s"),
               nrow(prefix), sum(prefix$row_identical), sum(prefix$predictions_identical),
               max(prefix$metrics_max_abs_diff), max(prefix$lp_max_abs_diff), max(prefix$risk3_max_abs_diff),
               if (passes) "PASS" else "FAIL"))
if (!passes) stop("The Round 3 prefix was not reproduced; the extension is not accepted. See ",
                  file.path(R4_ROOT, "prefix_check.csv"), ".")

# ---- draws 61..N ----------------------------------------------------------------
if (n_draws > r4$prefix_draws) {
  if (!supervise(draw_dir, (r4$prefix_draws + 1L):n_draws, "extend")) stop_for_budget()
}
if (n_draws < r4$draws) {
  r4_say("Partial run: draw records and tmp checks only; nothing written under results/.")
  quit(status = 0L)
}

# ---- independent rerun ------------------------------------------------------------
rerun_ids <- r4_rerun_ids(r4)
if (!supervise(rerun_dir, rerun_ids, "rerun")) stop_for_budget()

source("analysis/r4/refit/finalize.R")
r4_finalize(spec, r4, streams, started)
