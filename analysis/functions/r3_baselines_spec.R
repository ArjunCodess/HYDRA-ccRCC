# Round 3, package D: established-score and stage/grade baselines.
# The specification below was fixed before any comparative result was read.
# Needs nested_benchmark.R (score_one, cox_risk, event_stratified_folds,
# with_random_seed), tcga_metadata.R and r2_refit.R.

r3_spec <- function() {
  list(
    version = "r3-baselines-1",
    horizon = 1095,
    # Same patient resamples as stage 31: with_random_seed(RESAMPLING$seed + 31L, ...).
    bootstrap_draws = 1000L,
    bootstrap_seed_offset = 31L,
    # Inner tuning folds of the expression layer, one stream per repeat and fold.
    inner_seed = 2026122201L,
    inner_folds = 3L,
    ci = c(0.025, 0.975),
    levels = list(
      sex = c("female", "male"),
      stage = c("Stage I", "Stage II", "Stage III", "Stage IV"),
      # Reference "High grade" as in stage 31 (alphabetical factor), so the stored clinical arm is reproduced exactly.
      grade = c("High grade", "Low grade"),
      grade3 = c("G1-2", "G3", "G4"),
      pT = c("T1", "T2", "T3", "T4"),
      pN = c("Not N1", "N1"),
      pM = c("Not M1", "M1")
    )
  )
}

# Expression settings are the Round 2 reduced pipeline, unchanged.
r3_expression_spec <- function() r2_spec()

# Covariate-only models fitted in each training fold. None reproduces a published
# score. The two "-like" models use only components that exist in the data.
r3_models <- function() {
  data.frame(
    model_id = c("stage_only", "grade_only", "stage_grade", "leibovich_like", "ssign_like",
                 "clinical_full"),
    label = c("AJCC stage only", "Grade only (G1-2 vs G3-4)", "AJCC stage + grade",
              "Leibovich-like components (pT, pN, grade; no size, no necrosis)",
              "SSIGN-like components (pT, pN, pM, grade; no size, no necrosis)",
              "Clinical model (age, sex, stage, grade)"),
    terms = c("stage", "grade", "stage + grade", "pT + pN + grade3", "pT + pN + pM + grade3",
              "age + sex + stage + grade"),
    kind = c("simple baseline", "simple baseline", "simple baseline", "fitted components",
             "fitted components", "existing clinical model (refit)"),
    stringsAsFactors = FALSE
  )
}

# Published scores that were considered and are not computed. Status strings are
# written to the availability table verbatim.
r3_published_scores <- function() {
  data.frame(
    score = c("SSIGN", "Leibovich 2003 score", "UISS"),
    components_needed = c("stage, tumor size, nuclear grade, histologic necrosis",
                          "pT stage, nodal status, tumor size, nuclear grade, histologic necrosis",
                          "stage, grade, ECOG performance status"),
    citation = c("Frank I et al. J Urol 2002;168(6):2395-2400 (journal reference seen in a web search result; PMID not verified)",
                 "Leibovich BC et al. Cancer 2003;97(7):1663-1671, PMID 12655523, DOI 10.1002/cncr.11234 (as shown by a PubMed search result)",
                 "Not looked up; components listed from general knowledge and unverified"),
    point_table_verified = c("no", "no", "no"),
    status = c("not computable: tumor size and necrosis absent; point table not verified",
               "not computable: tumor size and necrosis absent; point table not verified",
               "not computable: performance status absent; point table not verified"),
    stringsAsFactors = FALSE
  )
}
