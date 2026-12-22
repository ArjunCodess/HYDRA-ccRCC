# Cohort, covariate coding, folds and field availability for the Round 3 baselines.

# Covariates for every row of the raw TCGA clinical table. Nothing is imputed:
# NX and MX stay distinguishable in `pN_raw` and `pM_raw`, and the collapsed
# `pN` and `pM` contrasts are "documented positive versus anything else".
r3_covariate_frame <- function(clinical, levels) {
  grade <- normalize_grade(clinical$tumor_grade)
  t_raw <- toupper(trimws(as.character(clinical$ajcc_pathologic_t)))
  t_cat <- sub("^(T[0-4]).*$", "\\1", t_raw)
  t_cat[!t_cat %in% levels$pT] <- NA_character_
  n_raw <- toupper(trimws(as.character(clinical$ajcc_pathologic_n)))
  m_raw <- toupper(trimws(as.character(clinical$ajcc_pathologic_m)))
  out <- data.frame(
    patient_barcode = clinical$submitter_id,
    os_time = clinical$os_time,
    os_event = clinical$os_event,
    age = suppressWarnings(as.numeric(clinical$age_at_diagnosis)) / 365.25,
    sex = clinical$gender,
    stage = normalize_stage(clinical$ajcc_pathologic_stage),
    grade = ifelse(grade %in% c("G1", "G2"), "Low grade",
                   ifelse(grade %in% c("G3", "G4"), "High grade", NA_character_)),
    grade3 = ifelse(grade %in% c("G1", "G2"), "G1-2",
                    ifelse(grade == "G3", "G3", ifelse(grade == "G4", "G4", NA_character_))),
    pT = t_cat,
    pN = ifelse(is.na(n_raw), NA_character_, ifelse(n_raw == "N1", "N1", "Not N1")),
    pM = ifelse(m_raw %in% "M1", "M1", "Not M1"),
    pN_raw = n_raw,
    pM_raw = ifelse(is.na(m_raw), "missing", m_raw),
    stringsAsFactors = FALSE
  )
  for (name in names(levels)) {
    if (!all(out[[name]] %in% c(levels[[name]], NA))) stop("Unexpected level in ", name, ".")
    out[[name]] <- factor(out[[name]], levels = levels[[name]])
  }
  out
}

# Patients, folds and outcomes come from the stored stage-31 predictions, so the
# cohort, endpoint and outer splits are those of the existing comparison.
r3_load_benchmark <- function(predictions_path, clinical_path, spec) {
  predictions <- utils::read.csv(predictions_path, stringsAsFactors = FALSE)
  need <- c("patient_barcode", "os_time", "os_event", "lp", "risk3", "repeat_id", "fold", "strategy")
  if (!all(need %in% names(predictions))) stop("The stored predictions lack required columns.")
  clinical_arm <- predictions[predictions$strategy == "clinical", ]
  ids <- sort(unique(clinical_arm$patient_barcode), method = "radix")
  repeats <- sort(unique(clinical_arm$repeat_id))
  if (anyDuplicated(clinical_arm[c("repeat_id", "patient_barcode")])) {
    stop("A patient appears twice in a stored repeat.")
  }
  clinical <- as.data.frame(readr::read_csv(clinical_path, show_col_types = FALSE))
  frame <- r3_covariate_frame(clinical, spec$levels)
  patients <- frame[match(ids, frame$patient_barcode), , drop = FALSE]
  if (anyNA(patients$patient_barcode)) stop("A benchmark patient is missing from the clinical table.")
  rownames(patients) <- NULL
  required <- c("age", "sex", "stage", "grade", "grade3", "pT", "pN", "pM")
  incomplete <- required[vapply(patients[required], anyNA, logical(1))]
  if (length(incomplete)) stop("Incomplete covariates among benchmark patients: ", paste(incomplete, collapse = ", "))
  stored <- clinical_arm[!duplicated(clinical_arm$patient_barcode), ]
  stored <- stored[match(ids, stored$patient_barcode), ]
  if (!isTRUE(all.equal(stored$os_time, patients$os_time, check.attributes = FALSE)) ||
        !identical(as.integer(stored$os_event), as.integer(patients$os_event))) {
    stop("Stored outcomes differ from the clinical table.")
  }
  folds <- do.call(rbind, lapply(repeats, function(r) {
    rows <- clinical_arm[clinical_arm$repeat_id == r, ]
    data.frame(repeat_id = r, patient_index = match(rows$patient_barcode, ids), fold = rows$fold)
  }))
  if (any(vapply(split(folds$patient_index, folds$repeat_id),
                 function(x) !identical(sort(x), seq_along(ids)), logical(1)))) {
    stop("A stored repeat does not hold each patient exactly once.")
  }
  list(patients = patients, folds = folds, repeats = repeats, predictions = predictions)
}

# Do the stored folds equal the stage-31 construction? Recorded, not enforced:
# the stored assignment is what the stored arms were scored on.
r3_folds_match_regeneration <- function(benchmark, seed) {
  patients <- benchmark$patients
  all(vapply(benchmark$repeats, function(r) {
    regenerated <- with_random_seed(seed + 22L + r, event_stratified_folds(patients$os_event, 5L))
    stored <- benchmark$folds[benchmark$folds$repeat_id == r, ]
    identical(as.integer(regenerated[stored$patient_index]), as.integer(stored$fold))
  }, logical(1)))
}

r3_fold_rows <- function(benchmark, repeat_id, fold) {
  rows <- benchmark$folds[benchmark$folds$repeat_id == repeat_id, ]
  list(train = sort(rows$patient_index[rows$fold != fold]),
       test = sort(rows$patient_index[rows$fold == fold]))
}

# Every level of every factor in a model needs a death among the training rows,
# otherwise an unpenalized coefficient has no finite optimum (see R2_REFIT.md).
r3_check_levels <- function(patients, rows, terms, fit) {
  variables <- setdiff(all.vars(stats::as.formula(paste("~", terms))), "age")
  training <- patients[sort(unique(rows)), , drop = FALSE]
  problems <- unlist(lapply(variables, function(name) {
    value <- as.character(training[[name]])
    lv <- levels(patients[[name]])
    present <- vapply(lv, function(l) sum(value == l), numeric(1))
    deaths <- vapply(lv, function(l) sum(training$os_event[value == l]), numeric(1))
    if (any(deaths == 0)) sprintf("%s=%s (%d patients)", name, lv[deaths == 0], present[deaths == 0])
  }))
  if (length(problems)) {
    stop("level_without_death in the ", fit, ": ", paste(problems, collapse = "; "), call. = FALSE)
  }
  invisible(TRUE)
}

# Field availability. `matched` lists every column of the local clinical and
# biospecimen tables whose name matches the search pattern, so an absent field is
# an observed absence in these files and not an assumption.
r3_availability <- function(patients, clinical_path, coldata_path) {
  clinical <- utils::read.csv(clinical_path, stringsAsFactors = FALSE, check.names = FALSE)
  coldata <- utils::read.csv(coldata_path, stringsAsFactors = FALSE, check.names = FALSE)
  search <- function(pattern) {
    hits <- c(paste0("clinical:", grep(pattern, names(clinical), value = TRUE, ignore.case = TRUE)),
              paste0("coldata:", grep(pattern, names(coldata), value = TRUE, ignore.case = TRUE)))
    hits <- hits[!grepl(":$", hits)]
    if (length(hits)) paste(hits, collapse = ";") else "none"
  }
  n <- nrow(patients)
  counts <- function(x) paste(sprintf("%s=%d", names(table(x)), as.integer(table(x))), collapse = ", ")
  tumor_rows <- coldata[coldata$shortLetterCode %in% "TP" & substr(coldata$sample_barcode, 1, 12) %in% patients$patient_barcode, ]
  dim_max <- tapply(tumor_rows$longest_dimension, substr(tumor_rows$sample_barcode, 1, 12), function(x) {
    if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
  })
  row <- function(field, needed_by, source, status, n_available, n_missing, detail, matched = "") {
    data.frame(field = field, needed_by = needed_by, source_column = source, status = status,
               n_patients = n, n_available = n_available, n_missing = n_missing,
               detail = detail, columns_matching_search = matched, stringsAsFactors = FALSE)
  }
  rbind(
    row("overall survival time and event", "all", "os_time, os_event", "available", n, 0L,
        "stage-31 endpoint; horizon 1095 days"),
    row("age", "clinical_full", "age_at_diagnosis", "available", n, 0L, "years = days / 365.25"),
    row("sex", "clinical_full", "gender", "available", n, 0L, counts(patients$sex)),
    row("AJCC pathologic stage", "stage_only, stage_grade, clinical_full", "ajcc_pathologic_stage",
        "available", n, 0L, counts(patients$stage)),
    row("pathologic T category", "leibovich_like, ssign_like", "ajcc_pathologic_t", "available", n, 0L,
        paste0("T1-T4 after dropping a/b/c suffix: ", counts(patients$pT),
               ". Sub-stage missing for some patients (T1, T2, T3 without a/b/c)")),
    row("pathologic N status", "leibovich_like, ssign_like", "ajcc_pathologic_n",
        "partly available", sum(patients$pN_raw != "NX"), sum(patients$pN_raw == "NX"),
        paste0("Raw: ", counts(patients$pN_raw), ". NX means not assessed. It is NOT recoded to N0; ",
               "the model contrast is N1 versus not N1 (N0 or NX), so 'not N1' mixes assessed and ",
               "unassessed patients")),
    row("pathologic M status", "ssign_like", "ajcc_pathologic_m",
        "partly available", sum(patients$pM_raw %in% c("M0", "M1")), sum(!patients$pM_raw %in% c("M0", "M1")),
        paste0("Raw: ", counts(patients$pM_raw), ". MX and missing are not recoded to M0; ",
               "the model contrast is M1 versus not M1")),
    row("tumor (nuclear/histologic) grade", "grade_only, stage_grade, leibovich_like, ssign_like, clinical_full",
        "tumor_grade", "available", n, 0L,
        paste0("G1-G4 as released. Grading system (Fuhrman or ISUP) is not stated. Complete cases only, ",
               "so GX and missing grade were already excluded from the 517. Collapsed: ",
               counts(patients$grade), "; three-level: ", counts(patients$grade3))),
    row("tumor size (cm)", "SSIGN, Leibovich 2003", "none", "not computable", 0L, n,
        paste0("No tumor-size column in the clinical table. The biospecimen table has longest, intermediate and ",
               "shortest dimension, which describe the sampled portion, not the tumor (patient maximum of ",
               "longest_dimension: median ", format(stats::median(dim_max, na.rm = TRUE)), ", maximum ",
               format(max(dim_max, na.rm = TRUE)), " on ", sum(!is.na(dim_max)), " patients). They are not used. ",
               "pT is not turned into a size proxy"),
        search("size|diameter|dimension")),
    row("histologic tumor necrosis", "SSIGN, Leibovich 2003", "none", "not computable", 0L, n,
        "No necrosis field in any local TCGA table", search("necro")),
    row("ECOG or Karnofsky performance status", "UISS", "none", "not computable", 0L, n,
        "No performance-status field in any local TCGA table", search("ecog|karnof|perform")),
    row("sarcomatoid features", "(not used by a baseline here)", "none", "not computable", 0L, n,
        "No such field", search("sarcomat"))
  )
}
