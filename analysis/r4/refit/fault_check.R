# Post hoc check, run after run.R has finished: every draw that met a machine
# fault in the main run (a logged runtime fault, or a worker process that died
# while fitting it) is refitted once more by this fresh process and compared with
# its kept record.
#   Rscript --no-init-file analysis/r4/refit/fault_check.R
source("analysis/r4/refit/setup.R")
source("analysis/r4/refit/summarize.R")

spec <- r3_spec()
r4 <- r4_spec()
streams <- r4_streams(spec, r4)
logs <- list.files(file.path(R4_ROOT, "draws"), "^runtime_faults_.*\\.csv$", full.names = TRUE)
faults <- if (length(logs)) do.call(rbind, lapply(logs, utils::read.csv)) else NULL
logged <- as.integer(faults$draw)

# A worker takes its draws in ascending order, so the draw a crashed worker was
# fitting is the first one its replacement (same phase and slot) reports.
crashed <- integer()
crash_file <- file.path(R4_ROOT, "logs", "crashes.csv")
if (file.exists(crash_file)) {
  workers <- list.files(file.path(R4_ROOT, "logs"), "^worker_.*\\.log$", full.names = TRUE)
  lines <- lapply(stats::setNames(workers, workers), readLines, warn = FALSE)
  slot_of <- sub("^worker_([a-z]+_[0-9]+)_.*", "\\1", basename(workers))
  stamp_of <- as.numeric(sub("^worker_[a-z]+_[0-9]+_([0-9]+)_.*", "\\1", basename(workers)))
  crashes <- utils::read.csv(crash_file)
  crashed <- vapply(seq_len(nrow(crashes)), function(i) {
    dead <- which(vapply(lines, function(x) any(grepl(sprintf("worker %d:", crashes$pid[i]), x)), logical(1)))
    stopifnot(length(dead) == 1L)
    later <- which(slot_of == slot_of[dead] & stamp_of > stamp_of[dead])
    following <- lines[[later[which.min(stamp_of[later])]]]
    first <- grep(" draw [0-9]+ ", following, value = TRUE)[1]
    as.integer(sub(".* draw ([0-9]+) .*", "\\1", first))
  }, integer(1))
}
draws <- sort(unique(c(logged, crashed)))
if (!length(draws)) {
  r4_say("No machine fault was recorded; nothing to check.")
  quit(status = 0L)
}
r4_say("Fault-affected draws: ", paste(draws, collapse = ", "))
loaded <- r4_load(spec, r4)
r4_freeze_key(loaded$key)
directory <- file.path(R4_ROOT, "fault_check", "draws")
dir.create(directory, recursive = TRUE, showWarnings = FALSE)

table <- do.call(rbind, lapply(draws, function(d) {
  x <- r4_do_draw(loaded$cohort, d, streams[[d + 1L]], spec, r4, loaded$key, directory)
  r4_say(sprintf("draw %d %s %.0f s", d, x$status, x$seconds))
  kept <- r4_read_records(file.path(R4_ROOT, "draws"), d, loaded$key, streams)[[1]]
  fresh <- r4_read_records(directory, d, loaded$key, streams)[[1]]
  out <- r4_compare_records(fresh, kept)
  out$logged_runtime_faults <- sum(logged == d)
  out$worker_crashes <- sum(crashed == d)
  out
}))
write_csv_atomic(r3_round(table), file.path(DIRS$tables, "r4_refit_fault_check.csv"))
r4_say(sprintf("%d fault-affected draws refitted; %d identical in rows, predictions and gene sets.",
               nrow(table), sum(table$row_identical & table$predictions_identical & table$gene_sets_identical)))
