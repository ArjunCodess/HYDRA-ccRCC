# One WP4 worker process. Started by run.R; processes the listed draws in order.
#   Rscript --no-init-file analysis/r4/refit/worker.R <directory> <ids-file> <deadline-epoch> <max-fits>
source("analysis/r4/refit/setup.R")

arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) != 4L) stop("Usage: worker.R <directory> <ids-file> <deadline> <max-fits>")
directory <- arguments[1]
ids <- scan(arguments[2], what = integer(), quiet = TRUE)
deadline <- as.numeric(arguments[3])
max_fits <- as.integer(arguments[4])

spec <- r3_spec()
r4 <- r4_spec()
streams <- r4_streams(spec, r4)
loaded <- r4_load(spec, r4)
r4_freeze_key(loaded$key)
cohort <- loaded$cohort
key <- loaded$key
r4_say(sprintf("worker %d: %d draws listed, cohort %d patients, %d genes",
               Sys.getpid(), length(ids), nrow(cohort$patients), nrow(cohort$tumor_counts)))

memory_gib <- function() ps::ps_system_memory()$avail / 2^30
fits <- 0L
recent <- numeric()
for (draw in ids) {
  # Do not start a fit that would probably run past the launcher's time budget.
  guard <- if (length(recent)) min(900, 1.25 * max(recent)) else 420
  if (as.numeric(Sys.time()) + guard > deadline || fits >= max_fits) break
  waited <- 0
  while (memory_gib() < 3.5 && waited < 1800) {
    if (!waited) r4_say(sprintf("waiting for memory (%.1f GiB available)", memory_gib()))
    Sys.sleep(60)
    waited <- waited + 60
  }
  writeLines(as.character(draw), file.path(directory, sprintf("running_%d.txt", Sys.getpid())))
  x <- r4_do_draw(cohort, draw, streams[[draw + 1L]], spec, r4, key, directory)
  unlink(file.path(directory, sprintf("running_%d.txt", Sys.getpid())))
  if (!x$reused) {
    fits <- fits + 1L
    recent <- utils::tail(c(recent, x$seconds), 6L)
  }
  invisible(gc())
  info <- ps::ps_memory_info(ps::ps_handle())
  r4_say(sprintf("draw %d %s %.0f s%s faults=%d peak_wset=%.0f MiB avail=%.1f GiB", x$draw, x$status,
                 x$seconds, if (x$reused) " (reused)" else "", x$faults,
                 unname(info[["peak_wset"]]) / 2^20, memory_gib()))
}
r4_say(sprintf("worker %d: exit after %d fits", Sys.getpid(), fits))
