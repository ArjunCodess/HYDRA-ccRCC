# Round 4 WP3: pathologic-M0 analysis and DSS/PFI endpoints.
# See docs/R4_ENDPOINTS.md and analysis/r4/endpoints/PRESPEC.md. Research use only.
#
# Full run (resumable; rerun the same command after an interruption):
#   LC_ALL=C Rscript analysis/r4/endpoints/run.R --workers 2
# Pilot (first fold of each analysis, no results/ writes):
#   LC_ALL=C Rscript analysis/r4/endpoints/run.R --pilot
# Independent determinism run:
#   LC_ALL=C Rscript analysis/r4/endpoints/run.R --workers 2 --scratch tmp/r4/endpoints/rerun --table-dir tmp/r4/endpoints/rerun/tables

started <- proc.time()[["elapsed"]]
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")

r4_sources <- c("analysis/00_config.R", "analysis/functions/io.R", "analysis/functions/tcga_metadata.R",
                "analysis/functions/patient_samples.R", "analysis/functions/frozen_normalization.R",
                "analysis/functions/nested_benchmark.R", "analysis/functions/r2_refit.R",
                "analysis/functions/r3_baselines_data.R", "analysis/functions/r3_baselines_eval.R",
                "analysis/functions/r3_full_refit.R", "analysis/r4/endpoints/core.R")
for (file in r4_sources) source(file)
source("analysis/r4/endpoints/score.R")
suppressPackageStartupMessages(library(survival))

options_list <- list(workers = "1", scratch = "tmp/r4/endpoints/main", `table-dir` = "",
                     stage = "all", pilot = "false")
arguments <- commandArgs(trailingOnly = TRUE)
while (length(arguments)) {
  name <- sub("^--", "", arguments[1])
  if (!startsWith(arguments[1], "--") || !name %in% names(options_list)) {
    stop("Usage: run.R [--workers 1|2] [--scratch DIR] [--table-dir DIR] [--stage all|fits|aggregate] [--pilot]")
  }
  if (name == "pilot") {
    options_list$pilot <- "true"
    arguments <- arguments[-1]
  } else {
    if (length(arguments) < 2L) stop("Missing value for ", arguments[1])
    options_list[[name]] <- arguments[2]
    arguments <- arguments[-(1:2)]
  }
}
if (!options_list$workers %in% c("1", "2")) stop("--workers must be 1 or 2.")
if (!options_list$stage %in% c("all", "fits", "aggregate")) stop("Unknown --stage.")
workers <- as.integer(options_list$workers)
pilot <- options_list$pilot == "true"
scratch <- if (pilot) "tmp/r4/endpoints/pilot" else options_list$scratch
to_results <- !nzchar(options_list$`table-dir`) && !pilot
table_dir <- if (to_results) DIRS$tables else if (pilot) file.path(scratch, "tables") else options_list$`table-dir`
figure_dir <- if (to_results) DIRS$figures else table_dir
fold_dir <- file.path(scratch, "folds")
for (d in c(scratch, fold_dir, table_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

spec <- r4_spec()
say <- function(...) {
  message(format(Sys.time(), "%H:%M:%S "), ...)
  flush(stderr())
}
write_table <- function(data, name) write_csv_atomic(r4_round(data), file.path(table_dir, name))
md5 <- function(x) unname(tools::md5sum(x))

# ---- curated endpoint table ----------------------------------------------------
cdr_url <- "https://api.gdc.cancer.gov/data/1b5f413e-a8d1-4d10-92eb-7c4ae739ed81"
cdr_page <- "https://gdc.cancer.gov/about-data/publications/pancanatlas"
download_dir <- "tmp/r4/endpoints/dl_cdr"
workbook <- file.path(download_dir, "TCGA-CDR-SupplementalTableS1.xlsx")
extracted <- file.path(scratch, "extracted")

# Download (if absent), checksum and extraction. Only a failure here blocks the
# endpoint analyses; a parsing error afterwards stops the run.
fetch_cdr <- function() {
  if (!file.exists(workbook)) {
    if (dir.exists(download_dir) && length(list.files(download_dir, all.files = TRUE, no.. = TRUE))) {
      stop("The download directory is not empty and lacks the workbook: ", download_dir)
    }
    dir.create(download_dir, recursive = TRUE, showWarnings = FALSE)
    status <- system2("curl", c("-sS", "-L", "-f", "-m", "600", "-D",
                                shQuote(file.path(download_dir, "headers.txt")), "-o",
                                shQuote(workbook), cdr_url))
    if (status != 0L) stop("Download of the endpoint table failed (curl status ", status, ").")
  }
  Sys.setenv(PYTHONDONTWRITEBYTECODE = "1")
  log <- system2("python", c("-I", "analysis/r4/endpoints/extract_cdr.py", shQuote(workbook),
                             shQuote(extracted)), stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(log, "status"))) stop("Extraction failed: ", paste(utils::tail(log, 2), collapse = " "))
  headers <- readLines(file.path(download_dir, "headers.txt"), warn = FALSE)
  header <- function(key) {
    hit <- grep(paste0("^", key, ":"), headers, value = TRUE, ignore.case = TRUE)
    if (length(hit)) trimws(sub("^[^:]*:", "", utils::tail(hit, 1))) else NA_character_
  }
  server_md5 <- header("Content-MD5")
  if (!is.na(server_md5) && !identical(server_md5, md5(workbook))) {
    stop("The file differs from the server's Content-MD5.")
  }
  record <- paste(readLines(file.path(extracted, "extract_record.json"), warn = FALSE), collapse = " ")
  data.frame(
         item = "TCGA-CDR-SupplementalTableS1.xlsx",
         publication = "Liu J et al. Cell 2018;173(2):400-416 (PMC6066282)",
         landing_page = cdr_page, file_url = cdr_url, retrieved = header("Date"),
         bytes = file.size(workbook), md5 = md5(workbook),
         sha256 = sub('.*"sha256": "([0-9a-f]{64})".*', "\\1", record),
         server_content_md5 = server_md5, status = "verified", note =
           paste("GDC PanCanAtlas publication copy. The PubMed Central copy could not be fetched",
                 "(browser check page), so the two copies were not compared."),
         stringsAsFactors = FALSE)
}

read_cdr <- function(source) {
  table_ <- function(name) utils::read.csv(file.path(extracted, name), check.names = FALSE,
                                           colClasses = "character", na.strings = character())
  # The notes sheets are free text with rows of different widths.
  sheet <- function(name) {
    path <- file.path(extracted, name)
    width <- max(utils::count.fields(path, sep = ",", quote = "\"", blank.lines.skip = FALSE,
                                     comment.char = ""), na.rm = TRUE)
    utils::read.csv(path, header = FALSE, fill = TRUE, col.names = paste0("c", seq_len(width)),
                    colClasses = "character", na.strings = character())
  }
  list(cdr = table_("cdr_kirc.csv"), extra = table_("extra_endpoints_kirc.csv"),
       notes = sheet("cdr_notes.csv"), extra_notes = sheet("extra_endpoints_notes.csv"),
       source = source)
}
# ---- cached inputs --------------------------------------------------------------
# A damaged prepared.rds once loaded with only a warning and a few wrong counts.
# Every load now fails on a warning and checks the counts by value.
r4_counts_md5 <- function(cohort) {
  vapply(cohort[c("tumor_counts", "normal_counts")], function(m) {
    unname(tools::md5sum(bytes = writeBin(as.integer(m), raw())))
  }, character(1))
}

r4_load_prepared <- function(path) {
  prepared <- tryCatch(readRDS(path), warning = function(w) {
    stop("The cached inputs are damaged (", conditionMessage(w), "): ", path)
  })
  if (!identical(r4_counts_md5(prepared$cohort), prepared$counts_md5)) {
    stop("The cached counts differ from their checksum: ", path)
  }
  prepared
}

# ---- cohorts --------------------------------------------------------------------
geo_paths <- file.path(DIRS$tables, c("gse40435_limma_tumor_vs_normal.csv", "gse53757_limma_tumor_vs_normal.csv"))
predictions_path <- file.path(DIRS$tables, "nested_benchmark_predictions.csv")
prepared_path <- file.path(scratch, "prepared.rds")

prepare <- function() {
  inputs <- r2_check_inputs(c(FILES$tcga_se, FILES$tcga_clinical),
                            file.path(DIRS$tables, "input_manifest.csv"))
  table_md5 <- stats::setNames(md5(c(geo_paths, predictions_path)), c(geo_paths, predictions_path))
  source_row <- tryCatch(fetch_cdr(), error = function(e) e)
  blocked <- inherits(source_row, "error")
  if (blocked) say("Endpoint table blocked: ", conditionMessage(source_row))
  cdr <- if (blocked) source_row else read_cdr(source_row)

  say("Loading the expression cohort.")
  full_spec <- r3_spec()
  cohort <- r3_load_cohort(FILES$tcga_se, FILES$tcga_clinical, geo_paths, full_spec)
  predictions <- utils::read.csv(predictions_path, stringsAsFactors = FALSE)
  stored <- predictions[predictions$strategy == "clinical" & predictions$repeat_id == 1L, ]
  ids <- cohort$patients$patient_barcode
  if (!setequal(ids, stored$patient_barcode) || length(ids) != nrow(stored)) {
    stop("The expression cohort differs from the stored benchmark cohort.")
  }
  stored <- stored[match(ids, stored$patient_barcode), ]
  if (!all(stored$os_time == cohort$patients$os_time) || !all(stored$os_event == cohort$patients$os_event)) {
    stop("Stored outcomes differ from the clinical table.")
  }
  clinical <- as.data.frame(readr::read_csv(FILES$tcga_clinical, show_col_types = FALSE))
  frame_all <- r3_covariate_frame(clinical, r4_levels())
  frame <- frame_all[match(ids, frame_all$patient_barcode), ]
  rownames(frame) <- NULL
  frame$os_time_repo <- frame$os_time
  frame$os_event_repo <- as.integer(frame$os_event)
  if (!blocked) {
    joined <- r4_join_endpoints(cdr$cdr, cdr$extra, ids)
    frame <- cbind(frame, joined[-1])
  }

  m0 <- which(frame$pM_raw == "M0")
  normal_m <- frame_all$pM_raw[match(cohort$normals$patient_barcode, frame_all$patient_barcode)]
  m0_normals <- which(normal_m %in% "M0")

  analyses <- list(m0 = c(r4_prepare_covariates(frame[m0, ], spec$min_level),
                          list(rows = m0, normals = m0_normals)))
  if (!blocked) {
    analyses$endpoints <- c(r4_prepare_covariates(frame, spec$min_level),
                            list(rows = seq_along(ids), normals = seq_len(nrow(cohort$normals))))
  }
  if (any(analyses$m0$data$pM_raw != "M0")) stop("A patient without documented M0 entered M0.")
  prepared <- list(cohort = cohort, frame = frame, analyses = analyses, inputs = c(inputs, table_md5),
                   cdr = if (blocked) NULL else cdr[c("notes", "extra_notes", "source")],
                   blocked_reason = if (blocked) conditionMessage(cdr) else "",
                   cdr_sha = if (blocked) "" else cdr$source$sha256,
                   digest = r3_cohort_digest(cohort), counts_md5 = r4_counts_md5(cohort))
  r2_write_atomic(prepared, prepared_path)
  r4_load_prepared(prepared_path)
  prepared
}

fit_key <- function(prepared) {
  packages <- c("survival", "glmnet", "DESeq2", "SummarizedExperiment", "org.Hs.eg.db", "dplyr")
  list(spec = spec[setdiff(names(spec), "runtime_retries")], inputs = unname(prepared$inputs),
       cdr = prepared$cdr_sha, digest = unname(prepared$digest), sources = md5(r4_sources),
       R = as.character(getRversion()),
       packages = vapply(packages, function(p) as.character(utils::packageVersion(p)), character(1)))
}

# ---- one fold ---------------------------------------------------------------------
analysis_cohort <- function(prepared, analysis) {
  a <- prepared$analyses[[analysis]]
  cohort <- prepared$cohort
  cohort$patients <- cohort$patients[a$rows, , drop = FALSE]
  rownames(cohort$patients) <- NULL
  cohort$tumor_counts <- cohort$tumor_counts[, a$rows, drop = FALSE]
  cohort$normals <- cohort$normals[a$normals, , drop = FALSE]
  cohort$normal_counts <- cohort$normal_counts[, a$normals, drop = FALSE]
  cohort
}

task_path <- function(analysis, repeat_id, fold) {
  file.path(fold_dir, sprintf("%s_r%02d_f%d.rds", analysis, repeat_id, fold))
}

run_task <- function(prepared, key, analysis, repeat_id, fold) {
  path <- task_path(analysis, repeat_id, fold)
  task_key <- c(key, list(analysis = analysis, repeat_id = repeat_id, fold = fold))
  if (!is.null(r3_read_record(path, task_key))) return("reused")
  a <- prepared$analyses[[analysis]]
  cohort <- analysis_cohort(prepared, analysis)
  fold_id <- r4_outer_folds(a$data, analysis, repeat_id, spec)
  test <- which(fold_id == fold)
  train <- which(fold_id != fold)
  faults <- character()
  repeat {
    started <- proc.time()[["elapsed"]]
    result <- tryCatch({
      fd <- r3_fit_de(cohort, train, r3_normal_keep(cohort, test), r3_spec())
      r4_fold_arms(a, fd, fold_id, analysis, repeat_id, fold, spec)
    }, error = function(e) e)
    reasons <- if (inherits(result, "error")) conditionMessage(result) else result$audit$reason
    fault <- reasons[grepl(spec$runtime_fault_pattern, reasons)]
    if (!length(fault) || length(faults) >= spec$runtime_retries) break
    faults <- c(faults, fault[1])
    say("Runtime fault, re-executing ", analysis, " r", repeat_id, " f", fold, ": ", fault[1])
    invisible(gc())
    Sys.sleep(30)
  }
  if (inherits(result, "error")) {
    # A whole-fold failure is not checkpointed: a rerun tries it again.
    say("FOLD FAILED ", analysis, " r", repeat_id, " f", fold, ": ", conditionMessage(result))
    return(paste("failed:", conditionMessage(result)))
  }
  record <- list(key = task_key, fold_id = fold_id, predictions = result$predictions,
                 audit = result$audit, seconds = proc.time()[["elapsed"]] - started,
                 runtime_faults = faults)
  r2_write_atomic(record, path)
  say(sprintf("Fold %s repeat %d fold %d done in %.0f s (%d failed arms).", analysis, repeat_id, fold,
              record$seconds, sum(result$audit$status != "ok")))
  invisible(gc())
  "ok"
}

task_list <- function(prepared) {
  tasks <- do.call(rbind, lapply(names(prepared$analyses), function(a) {
    expand.grid(fold = seq_len(spec$folds), repeat_id = seq_len(spec$repeats), analysis = a,
                stringsAsFactors = FALSE)
  }))
  if (pilot) tasks <- tasks[tasks$repeat_id == 1L & tasks$fold == 1L, ]
  tasks
}

fits <- function(prepared) {
  key <- fit_key(prepared)
  tasks <- task_list(prepared)
  done <- vapply(seq_len(nrow(tasks)), function(i) {
    !is.null(r3_read_record(task_path(tasks$analysis[i], tasks$repeat_id[i], tasks$fold[i]),
                            c(key, list(analysis = tasks$analysis[i], repeat_id = tasks$repeat_id[i],
                                        fold = tasks$fold[i]))))
  }, logical(1))
  tasks <- tasks[!done, ]
  say(sprintf("%d of %d fold tasks to run on %d worker(s).", nrow(tasks), length(done), workers))
  if (!nrow(tasks)) return(invisible())
  if (workers == 1L) {
    for (i in seq_len(nrow(tasks))) run_task(prepared, key, tasks$analysis[i], tasks$repeat_id[i], tasks$fold[i])
  } else {
    cluster <- parallel::makeCluster(workers, outfile = "")
    on.exit(parallel::stopCluster(cluster))
    parallel::clusterExport(cluster, c("spec", "say", "run_task", "task_path", "analysis_cohort",
                                       "fold_dir", "prepared_path", "r4_sources", "key", "tasks",
                                       "r4_counts_md5", "r4_load_prepared"),
                            envir = environment())
    parallel::clusterEvalQ(cluster, {
      for (file in r4_sources) source(file)
      suppressPackageStartupMessages(library(survival))
      prepared <- r4_load_prepared(prepared_path)
      NULL
    })
    worker_task <- function(i) {
      run_task(get("prepared", envir = globalenv()), key, tasks$analysis[i], tasks$repeat_id[i], tasks$fold[i])
    }
    environment(worker_task) <- globalenv()
    status <- parallel::clusterApplyLB(cluster, seq_len(nrow(tasks)), worker_task)
    say(paste(utils::capture.output(print(table(substr(unlist(status), 1, 6)))), collapse = " "))
  }
}

source("analysis/r4/endpoints/aggregate.R")

# ---- main -----------------------------------------------------------------------------
prepared <- if (options_list$stage == "aggregate" && file.exists(prepared_path)) {
  r4_load_prepared(prepared_path)
} else {
  prepare()
}
invisible(gc())
if (options_list$stage %in% c("all", "fits")) fits(prepared)
if (!pilot && options_list$stage %in% c("all", "aggregate")) aggregate_results(prepared)
say(sprintf("Finished in %.0f s.", proc.time()[["elapsed"]] - started))
