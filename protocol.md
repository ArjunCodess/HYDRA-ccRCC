# HYDRA-ccRCC Analysis Protocol

## Research question

The primary question is: which tumor–normal transcriptomic associations retain prognostic support as replication, clinical adjustment, held-out evaluation, and tissue-composition checks strengthen the evidence?

Three secondary questions ask whether survival associations agree across cohorts, whether the selection procedure improves prediction beyond clinical variables, and whether composition changes the interpretation of the associations. These questions separate prognostic association, prediction, and biological interpretation; clinical utility is not evaluated. HYDRA contributes a reproducible workflow and an evidence audit, without introducing a statistical algorithm.

## Datasets

- TCGA-KIRC RNA-seq STAR counts and clinical data provide discovery expression and survival data.
- The primary TCGA table retains the highest raw-count library-depth tumor aliquot per patient, breaking ties by barcode; the same rule is applied to normal aliquots. The paired tumor--normal DE sensitivity uses patients with both selected sample types.
- GSE40435 and GSE53757 provide paired tumor-normal expression replication.
- GSE29609 provides a small external survival-direction stress test.
- E-MTAB-1980 provides the larger external survival evaluation.
- HPA v25.1 and Aran et al. consensus purity estimates support composition analyses.

The current candidate definition is a reviewer-driven reanalysis. External outcomes do not enter the selection rule, but the cohorts had been inspected in earlier project versions, so the revised set is not described as prospectively frozen or blindly validated.

`results/tables/source_provenance.csv` lists public source locations, and `results/tables/input_manifest.csv` records the cached files and their hashes. Original cache retrieval dates are unknown. Full R reproduction uses those local inputs and the versions in `environment/package_versions.csv`. The Python audits use the repository's saved benchmark prediction CSV and export aggregate tables.

## Differential expression and reproducibility

- TCGA uses DESeq2 on raw STAR unstranded counts. Significance requires FDR below 0.05 and absolute log2 fold change of at least 1.
- A separate sensitivity analysis estimates TCGA MAP log2 fold changes with `lfcShrink(type = "apeglm")`, applies no absolute fold-change inclusion threshold, and preserves the original MLE-based rule as the primary analysis.
- Each GEO cohort uses limma with patient-pair blocking. SVA protects the tumor-normal contrast using a full `patient + condition` model and a null `patient` model; estimated surrogate variables are added to the limma design.
- GSE53757 has no metadata field with a shared patient id for every pair. Adjacent rows are opposite tissues and the same stage in all 72 pairs, and four pairs also share a title token. Primary pair ids follow that adjacent order. An unpaired `~ condition` limma fit is a sensitivity and does not replace the paired table.
- GEO tables report log2 fold-change confidence intervals and SVA design diagnostics. Zero estimated surrogate variables is retained as a valid result.
- A reproducible DEG must be TCGA-significant, have the same effect direction in both GEO cohorts, and have nominal p below 0.05 in at least one GEO cohort.

## Survival selection

- The outcome is overall survival, and expression is continuous and standardized.
- The main Cox model adjusts for age, sex, categorical AJCC stage (reference Stage I), and grade collapsed to G1+G2 versus G3+G4 because G1 has 14 patients. The stage sensitivity is expression plus age, sex, and stage. The grade sensitivity is expression plus age, sex, and grade. The absolute log hazard-ratio gates log(1.25) and log(1.5), and the GEO absolute log2 fold-change gate of 0.25, are fixed project thresholds.
- A strict candidate requires reproducible differential expression, main-model FDR below 0.05, absolute log hazard ratio of at least log(1.25), non-trivial GEO effects, and same-direction nominal support in both sensitivity models.
- A high-confidence candidate additionally requires main-model FDR below 0.01 and absolute log hazard ratio of at least log(1.5).
- `cox.zph` results are reported diagnostically. They do not exclude candidates, determine external support, or contribute to ranking; coefficients with diagnostic non-proportionality are interpreted as average hazard effects.
- The hard-threshold sensitivity fits the main age-, sex-, stage-, and grade-adjusted Cox model to every count-QC gene represented in the VST matrix. Benjamini--Hochberg correction is applied once across the complete successfully modeled universe, and the output is not used to redefine candidate membership.

## Coefficient uncertainty and prediction

- One thousand event-stratified patient bootstraps refit the age-, sex-, stage-, and grade-adjusted Cox coefficient for every high-confidence candidate.
- Bootstrap outputs include empirical standard error, percentile 95% interval, bias, direction agreement, and complete candidate-by-repeat results.
- Bootstrap p-values, per-repeat FDR thresholds, and selection frequencies are not used.
- Twenty repeats of five-fold event-stratified cross-validation compare clinical-only and clinical-plus-one-gene models on held-out patients. Cross-validation is used only to estimate prediction discrimination.
- The 20-by-five-fold per-gene analysis above is conditional on the full-data candidate set and is descriptive. A separate 10-by-five-fold patient-level outer CV reruns TCGA DE, both-GEO replication, and all candidate gates on the 517 patients with complete clinical covariates, with training-only normalization and expression scaling. The full-data stage-only and grade-only sensitivities can use additional patients with one missing covariate, so the nested fits use a narrower common analytic population. The nested fit chooses the highest evidence-score gene, uses clinical-only predictions if none qualifies, and reports the mean of per-repeat concordance, three-year IPCW Brier score, risk-score calibration slope, and a patient-resampled interval for the concordance increment. DESeq2 Cook outlier replacement follows the primary setting; any runtime failure triggers a logged no-replacement retry for that fold.
- Two hundred clinical-only null simulations repeat the fold-level selection on event times from an exponential baseline calibrated to the fitted clinical Cox cumulative hazard, with resampled censoring. One of the five fixed outer folds is assessed per simulation, cycling folds, so this null distribution estimates selection behavior under that specific clinical-only data-generating process rather than another 10-by-five-fold CV interval.
- The patient bootstrap resamples the saved out-of-fold predictions with patient identity linked across repeats. It does not refit selection or redraw folds, so its interval is conditional on those saved predictions.
- Folds are redrawn at each repeat with `set.seed(RESAMPLING$seed + 22 + repeat)`. Event-stratified assignment shuffles deaths and censored patients separately. Every saved outer test fold contains 34 deaths.
- A permutation null shuffles training survival pairs, reuses the five repeat-1 differential-expression fits, and does not replace the exponential null. Seed `RESAMPLING$seed + 33`.
- Aliquot-rule fits that drop the four multi-aliquot patients, keep the first barcode, or sum tumor counts are sensitivities. They do not replace the deepest-library primary rule.
- ClearCode34, with published ccA/ccB signs from Brooks et al. 2014 Table 1, is scored on the same nested folds. E-MTAB-1980 ccA/ccB labels are an in-sample comparison on a previously inspected cohort. Neither replaces the one-gene acceptance test.

## Nested selection benchmark

`analysis/31_nested_selection_benchmark.R` asks a different question from the primary nested CV: on the same held-out patients, does the full funnel outperform simpler ways of choosing what to add to the clinical model? It uses the same 517 complete-case patients, the same repeat seeds (`RESAMPLING$seed + 22 + repeat`), and the same event-stratified five-fold assignments. Each fold refits training-only DESeq2 once. The HYDRA arm is checked against the saved primary nested-CV gene; a mismatch stops the run. Six predictors are scored on the held-out fold:

- Clinical only: age, sex, stage, and collapsed grade.
- HYDRA: the primary nested rule. GEO evidence stays fixed. Survival FDR is Benjamini--Hochberg within the training-fold reproducible DEGs. The top gene uses the existing evidence score, with gene-id ties already broken in that score.
- Survival only: the same high-confidence survival thresholds and stage-only/grade-only sensitivity checks, with no tumor--normal or GEO requirement. Training count-QC genes are ranked by absolute correlation with martingale residuals from the training clinical model. Full Cox models are fit for the top 2,000. Benjamini--Hochberg pads every unscreened gene as p = 1, so the screen cannot make this FDR gate easier than a count-QC-wide correction. Ranking uses `-log10(FDR) + |log HR|`, then FDR, then gene id.
- DE only: smallest training DESeq2 FDR among genes with absolute log2 fold change at least 1, after one row per gene symbol. No GEO or survival filter. Ties break by absolute fold change, then gene id.
- Ridge: ridge-penalized Cox (`glmnet` alpha = 0, Efron ties) on the training-fold reproducible DEG set, which is the pool the HYDRA rule is allowed to choose from. Clinical covariates are unpenalized. The penalty minimizes training-only event-stratified five-fold partial-likelihood deviance (`lambda.min`). Held-out concordance uses the glmnet linear predictor. The three-year risk is read from that model's survival curve at three years.
- Matched control: one training gene at or below the median absolute residual correlation, with mean training expression closest to the HYDRA gene. If HYDRA selected none, the target is the median expression of the reproducible DEGs. Genes chosen by the other rules in that fold are excluded. Ties break by gene id.

If a rule selects no gene, its prediction equals the clinical prediction. Concordance, three-year IPCW Brier score, and calibration slope use the primary definitions. Patient-bootstrap intervals resample the saved predictions and do not refit selection or redraw folds. This comparison does not replace the project 0.01 concordance criterion.

## Exploratory paired prediction audits

The audits use fixed stage-31 out-of-fold predictions. HYDRA, DE only, survival only, matched control, and ridge are each paired with clinical on the same patients, outcomes, and splits. The historical pooled concordance remains the benchmark estimand. Both audits were specified after the stage-31 results were known, so they are post hoc. These contrasts add no selection gates or significance tests, and ClearCode34, scored separately by stage 32, is not audited. The existing Benjamini–Hochberg screens address the screening tests and leave post-selection inference unresolved.

The audits answer questions that one net change leaves open. Pooled concordance mixes same-model and cross-model pairs and reports only the balance of improved and worsened orderings. A single Brier change can hide calibration errors of opposite sign across risk groups. Pooling bias in cross-validation, reclassification relative to a baseline model, and censoring-weighted Brier scores are all established ideas. The contribution is their joint use on identical held-out patients, folds, and pairs, not a new estimator.

The within-fold audit compares only patients scored by the same fitted model, so a constant shift in that model's Cox scores has no effect. It counts corrections, harms, and tie transitions, so credit gained minus credit lost equals the within-fold concordance change. It weights folds by comparable pair count and gives repeats equal weight. Its 1,000 patient bootstrap draws use seed 20260778 (`RESAMPLING$seed + 53`) and share patient weights across repeats, folds, and strategies. The pointwise intervals are conditional on the fitted models, selected genes, and splits.

The absolute-risk audit uses day 1,095 and compares mean predicted risk with one minus Kaplan–Meier survival. It computes paired inverse-probability-of-censoring weighted Brier differences overall and in groups defined within each repeat by clinical predicted risk. It reports horizon support and sensitivity to weight caps. The estimates are descriptive, depend on the independent censoring assumption within the evaluated cohort or group, and reuse patients across repeats. No patient-level interval is computed for calibration gaps or group-specific Brier changes. This audit uses no random draws.

After stage 31 the pipeline runs `python analysis/within_fold.py`, `python analysis/risk_audit.py --reference results/tables/nested_benchmark_repeat_metrics.csv`, and `python analysis/paired_figure.py` in that order. The last command writes the quoted numbers to `paper/paired_macros.tex` and the figure and tables to `paper/paired_audit.tex`. `python verify.py` separately checks the cached prediction hash, runs the Python unit tests, and checks deterministic table regeneration offline. The repository includes the [ranking methods](docs/WITHIN_FOLD.md), [absolute-risk methods](docs/RISK_AUDIT.md), and [verification instructions](docs/VERIFY.md).

Generalization would require predefined preprocessing, endpoint, risk horizon, and clinical covariates, checks for patient overlap, and entire sites or plates held out before screening. Validation would repeat selection within training data, account for refitting uncertainty and platform mapping failures, and evaluate original and independently recalibrated risks separately in an untouched cohort with sufficient follow-up. Clinical benefit would require an agreed intervention and risk threshold and prospective evaluation.

## External survival evaluation

- GSE29609 uses univariable continuous-expression Cox models because it contains 39 samples and 17 events.
- E-MTAB-1980 uses an unadjusted primary model and a limited secondary model adjusting for age, high T stage, and metastatic status.
- Revised strict external support requires TCGA-concordant direction and FDR below 0.05 in both E-MTAB-1980 models.
- External PH tests remain visible diagnostics but are not pass/fail gates.
- Changes in support status caused by removing a PH gate are identified explicitly and are not described as new data or stronger replication.
- Every revised candidate is reported, including missing, unsupported, and contradictory results.

## Multiregion transportability sensitivity

- Public TRACERx Renal primary-tumor TPM data are linked to patient, region, and overall-survival annotations from a pinned repository commit.
- For each high-confidence candidate, the high/low readout threshold is the median of patient-level regional medians. A multiregion tumor is discordant when at least one sampled region lies below the threshold and another lies at or above it.
- One thousand repeats select one primary-tumor region per patient and fit an unadjusted continuous-expression Cox model. A second scenario repeats the analysis in event-stratified 39-patient subsets to estimate the extra dispersion associated with a cohort the size of GSE29609.
- A third scenario fixes one event-stratified 39-patient subset before all 1,000 region draws, separating region-choice variation from changing which patients enter the model.
- This analysis measures regional readout and coefficient instability. It does not turn TRACERx into a blinded validation cohort or determine that spatial sampling caused the GSE29609 disagreement.

## Randomized treatment-interaction analysis

- Public supplementary data from Braun et al. link normalized pretreatment RNA expression to treatment and outcomes for the CheckMate 025 randomized comparison of nivolumab with everolimus.
- The analysis retains the 250 RNA-linked CheckMate 025 patients, standardizes each candidate across the combined trial subset, and fits a common Cox model containing treatment, continuous expression, and their interaction. Overall survival is the primary endpoint; progression-free survival is secondary.
- An unadjusted model preserves the randomized comparison. A limited sensitivity model adjusts for age, sex, and MSKCC risk group. Benjamini--Hochberg correction is applied across all high-confidence candidate interaction tests within each endpoint and model.
- Interaction estimates test differential treatment association, while treatment-arm-specific expression coefficients remain descriptive. This retrospective, post hoc analysis does not convert a prognostic candidate into a validated treatment-selection biomarker.

## Composition and interpretation

- Candidate models are tested with proximal-tubule, endothelial, immune, and stromal marker scores.
- Clinical, gene, marker-score, and direct-purity comparisons use each candidate's matched complete-case patients and the same expression scale. Nonlinear expression and expression-by-log-time alternatives are tested against the linear proportional-hazards model with false-discovery-rate control.
- Published consensus tumor purity is added directly to the clinical Cox model.
- HPA normal-tissue single-cell expression is mapped to renal epithelial, vascular, immune, stromal, and other compartments.
- Composition attenuation is evidence about interpretation, not a reason to discard a result.
- Integrated interpretation weighs external agreement, cohort contradiction, coefficient uncertainty, held-out concordance, and composition together rather than treating the external-support flag as a biological ranking.
- RNA-only associations are not described as mechanisms, therapeutic targets, or validated biomarkers.

## Post hoc limitation audit (2026-10-04)

Stage 50 executes the same 200-iteration clinical-only null, with the same seed and stage-22 functions, but writes a checkpoint after each iteration. Stage 33 also saves iteration checkpoints. Restoring the RNG state preserves the simulation stream; source-equivalence and resumed-stream tests guard the change. Completed null selections and clinical metrics are checked against the archived originals because their training data and selection rule did not change. The pipeline runs stage 22 with `HYDRA_NULL_SIMS=0` to aggregate corrected primary predictions, then stage 50 for the null. This bookkeeping changes neither the simulated mechanism nor the scientific estimand.

After checking barcode metadata, stage 49 adds a DE sensitivity with `plate + condition` on all 605 selected samples, plus a sensitivity restricted to plates that contain both tumor and normal tissues. The all-sample design has 21 plate levels and full rank; only three plates contain both tissue classes. Barcode plate is a documented technical-processing proxy, not the complete sequencing batch. Both models apply the existing count-QC rule and transcript-wide DESeq2 multiplicity adjustment and annotate the fixed 23-gene shortlist; they never redefine it. The mixed-plate restriction asks whether tissue contrasts persist where plate and tissue can be distinguished within the observed data. It changes the sampled population, so attrition is descriptive, not evidence that one fit estimates a universally correct tissue effect.

This extension keeps the 23-gene shortlist and primary testing families fixed. Stage 46 fits unadjusted, age-plus-collapsed-grade, and age-plus-grade-plus-T-category Cox models separately in TCGA-KIRC, GSE29609, and E-MTAB-1980. Each cohort/model uses a 23-hypothesis BH family, including unavailable genes. Q and I2 summarize heterogeneity of cohort-standardized coefficients; they are exploratory after selection and do not estimate a common biological effect. Eight explicit TCGA completion scenarios replace missing grades with low/high grade, missing stages with I/IV, and missing ages with the observed 10th/90th percentile. These assess sensitivity to exclusions; they are neither multiple imputation nor mathematical worst-case bounds. Literal accession overlap is screened without treating disjoint identifiers as proof of patient independence.

The audit also identified held-out batch re-centering in DESeq2's supplied-reference size-factor API. The correction calculates median ratios against the unchanged training reference without re-centering on test samples. Stage 47 must reproduce every old primary prediction before correcting test transforms, verify unchanged training code and inputs, and preserve original outputs and checkpoints. This is an audited prediction correction using unchanged selections, not a fresh differential-expression fit. Benchmark models require fresh fits because their fitted objects were not retained. Conditional patient-bootstrap intervals remain conditional; no unconditional confidence claim follows from this correction.

## Reproducibility and acceptance

- Cached public inputs have committed checksums and package versions. Original retrieval dates were not recorded, so provenance does not substitute the pipeline run date for an access date.
- At matched list size, the full funnel is compared with survival-only, DE-only, each leave-one-GEO-out rule, and expression-matched control genes in the already inspected external cohorts. These are exploratory comparisons, not untouched validation.
- Engineering acceptance requires endpoint and patient-identity assertions, reproducible committed tables, and a built PDF. Scientific acceptance additionally requires a selection-aware CV concordance increment of at least 0.01 with a patient-level 95% interval above zero and no worse three-year Brier score; the external funnel comparison requires a paired 95% interval above zero against survival-only. Failed criteria are reported, not hidden.
- Automated validation checks cohort sizes, SVA diagnostics, candidate coverage, complete bootstrap grids, interval validity, output schemas, and funnel monotonicity.
- The strongest permitted gene-level label is **candidate prognostic association**.
