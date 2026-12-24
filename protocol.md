# HYDRA-ccRCC Analysis Protocol

## Research question

The primary question is: which tumor–normal transcriptomic associations retain prognostic support as replication, clinical adjustment, held-out evaluation, and tissue-composition checks strengthen the evidence?

Three secondary questions ask whether survival associations agree across cohorts, whether the selection procedure improves prediction beyond clinical variables, and whether composition changes the interpretation of the associations. These questions separate prognostic association, prediction, and biological interpretation; clinical utility is not evaluated. HYDRA contributes a reproducible workflow and an evidence audit, without introducing a statistical algorithm.

## Datasets

- TCGA-KIRC RNA-seq STAR counts and clinical data provide discovery expression and survival data.
- The primary TCGA table retains the highest raw-count library-depth tumor aliquot per patient, breaking ties by barcode; the same rule is applied to normal aliquots. The paired tumor--normal DE sensitivity uses patients with both selected sample types.
- GSE40435 and GSE53757 provide paired tumor-normal expression replication.
- GSE29609 provides a small external survival-direction stress test. Round 3 found its deposited expression sign very probably inverted, which supersedes the as-deposited survival-direction results (see Round 3).
- E-MTAB-1980 provides the larger external survival evaluation.
- Round 2 reuses TCGA-KIRC, E-MTAB-1980 and GSE29609 only as exploratory, previously inspected data (see below). They are not untouched validation cohorts.
- Round 3 adds CPTAC-3 clear cell RCC (GDC open access; the only cohort not inspected before its specification was locked) and the Dartmouth Renal Tumor Bank (GEO GSE337928; a transport probe under documented departures from the locked contract). Both are public, and neither enters selection or training.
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

## Round 2 exploratory analyses (2026-12-21)

Three analyses were designed after the Round 1 results were known, so all are post hoc. They add no selection gate, leave the HYDRA selection rule, the nested benchmark and the acceptance criterion unchanged, and report no clinical recommendation. Every interval conditions on what is stated below and is unadjusted for multiplicity. Full specifications and checks are in [R2_REFIT.md](docs/R2_REFIT.md), [R2_TRANSFER.md](docs/R2_TRANSFER.md) and [R2_DECISION_CURVE.md](docs/R2_DECISION_CURVE.md), and the plan with its status is [IMPROVEMENT_PLAN_R2.md](docs/IMPROVEMENT_PLAN_R2.md).

**A. Reduced TCGA refit (stage 53, seed 2026122101).**

- Cohort: the 517 complete-case primary tumors of stage 31, with age, sex, normalized stage and collapsed grade. Raw STAR counts become `log2(1 + CPM)` using each sample's full library.
- Within every inner and final fit, keep genes with at least 10 counts in at least 10% of training rows, rank by training variance, keep up to 500, and scale with training means and SDs. No differential-expression, survival-screen, normal-tissue or external information enters.
- Draw 250 patient bootstraps with preassigned per-draw random streams and refit a clinical Cox model and the same model plus ridge-penalized expression (Efron ties, 12 log-spaced penalties from 10 to 0.001, three event-balanced grouped inner folds, pooled concordance, larger penalty on ties). Both arms score the same out-of-bag patients.
- The primary metric is the paired out-of-bag Harrell C difference, ridge minus clinical. The secondary metric is the paired three-year IPCW Brier difference. A percentile range is reported only if at least 95% of planned draws are valid, and failed draws are kept without redrawing.
- Specification `r2-refit-1.1`, written after the version 1 results were reviewed and not pre-specified, adds one check: before every inner and final fit, a draw fails by name if any level of sex, stage or grade has no death among the distinct training patients. Version 1 relied on the solver failing. The full version 1.1 rerun matched both version 1 runs in the summary table and all 249 valid rows, and only the reason recorded for failed draw 109 changed.
- The ranges are sensitivity to refitting and out-of-bag composition. They are not confidence intervals, and this is not a refit of HYDRA or of the benchmark ridge arm.

**B. Cross-platform score transfer (stage 54, seed 2026122102).**

- A separate TCGA-trained clinical-plus-rank-expression ridge is built on the sorted intersection of uniquely annotated symbols across TCGA, GSE29609 and E-MTAB-1980 (minimum 500, pinned `org.Hs.eg.db` 3.23.1). Percentile ranks are computed within each sample, so no target-cohort centering, recalibration or imputation is used. Up to 200 features are chosen from TCGA variance only. The clinical terms are age, grade 3/4 versus 1/2 and T3/T4 versus T1/T2.
- The model and scoring contract are frozen, and target scores are written and hashed before any outcome is joined. Paired Harrell C and its difference use 1,000 patient bootstrap draws within each cohort, conditional on the locked TCGA fits.
- Both cohorts were inspected in stages 13, 14, 24 and 46. E-MTAB-1980 supplies the deposited observation period in months with alive/dead status, and its time origin is unverified. GSE29609 is a two-channel array measured relative to a pooled tumor reference, with unverified time unit and origin. It was treated in Round 2 as an assay-mismatch stress test, a reading that Round 3 supersedes. No absolute-risk transfer is attempted.
- Exact accession overlap across cohorts is checked and is zero. This does not establish patient independence.

**C. Decision curves on the saved risks (`analysis/r2_decision_curve.py`, seed 2026122103).**

- The analysis reads the stage-31 out-of-fold `risk3` values and refits nothing. Thresholds 0.05, 0.10, 0.15, 0.20, 0.25 and 0.30 were fixed before the run. A patient is flagged when `risk3 >= p`, and net benefit is the IPCW true-positive count minus the odds-weighted false-positive count, divided by all patients.
- Censoring weights follow the absolute-risk audit and are shared by all strategies, treat-all and treat-none. Contrasts against clinical use a paired patient bootstrap of 1,000 draws that refits the censoring curve in each draw, with a cap-10 sensitivity.
- Thresholds are illustrative scenarios and are not mapped to any decision. Calibration extensions must fit each calibrator inside its outer training set.

Workflow flags `-R2Refit` and `-R2Transfer` opt in to stages 53 and 54, which read raw local cohort inputs, while `-R2Cached` reruns only the decision-curve, figure and paper-table steps. These analyses use research-use-only language and give no evidence of clinical utility. Full HYDRA refitting with calibrated uncertainty, held-out institutions or plates, an untouched cohort with verified identity and endpoint, independent recalibration and prospective evaluation remain future work.

## Round 3 exploratory analyses (2026-12-22)

Round 3 followed a red-team review of the revised paper ([R3_REDTEAM.md](docs/R3_REDTEAM.md)). All three analyses are post hoc relative to Rounds 1 and 2, add no selection gate, leave the HYDRA selection rule, the nested benchmark and the acceptance criterion unchanged, and report no clinical recommendation. They are not confirmatory: TCGA-KIRC, E-MTAB-1980 and GSE29609 were inspected earlier. Full specifications and checks are in [R3_FULL_REFIT.md](docs/R3_FULL_REFIT.md), [R3_EXTERNAL.md](docs/R3_EXTERNAL.md) and [R3_BASELINES.md](docs/R3_BASELINES.md). Every interval conditions on what its document states and is unadjusted for multiplicity.

**Specification timing and its caveats.** Each specification was written before the corresponding full run. The documents record what had been seen first, and these records, not this summary, govern.

- *Refit (A).* Specification `r3-full-refit-1` and its `r3_spec()` were fixed before any comparative result was computed or read, and only the status, timing and memory use of a pilot were inspected. Version 1.1 changed one runtime-fault rule before any comparative metric of either version was read, after two version 1 runs showed that a transient DESeq2 fault changed some draws; both version 1 runs were archived unread, and both full runs used version 1.1. The number of bootstrap draws was set on runtime grounds alone.
- *External (B).* Sections 1.1 to 1.5 of the external document were written before any CPTAC-3 or Dartmouth expression value or outcome field was read by analysis code. Disclosed beforehand: aggregate GDC and PDC metadata for CPTAC-3 (event counts, marginal grade and T-category counts), and the GEO header marginals of GSE337928. Sections 1.6 (Dartmouth) and 1.7 (the GSE29609 orientation rule) were added later the same day, before scoring and before any GSE29609 survival evaluation in this package. The author of the rule had been told the red-team's survival-direction counts before writing it, and the rule uses none of them.
- *Baselines (C).* Specification `r3-baselines-1` was frozen after a level scan (no fit, no metric) and after a bootstrap pilot whose comparative metrics were seen, so it was frozen before the full runs but not before every number was seen. Two implementation points were settled from consistency checks against stored predictions, not from comparative metrics.

**A. Selection-aware bootstrap refit (seed 2026122201).**

- Every data-dependent TCGA step of the benchmark's HYDRA and ridge arms (count filter, tumor-versus-normal DESeq2 fit and frozen size factors, reproducible-DEG filter, survival screen, gates and evidence score, ridge tuning, clinical Cox model, three-year risk) is repeated on the full 517-patient cohort and on each of 60 patient bootstraps. The two fixed GEO limma tables, the symbol map, the thresholds, the aliquot rule and the complete-case rule are not refitted. The 72 selected normals are a reference panel and are not resampled with their patients.
- The primary metric is the Harrell optimism-corrected concordance difference, HYDRA minus clinical. Secondary metrics are the ridge arm's difference and the three-year IPCW Brier differences. Estimators are apparent, Harrell, .632, .632+ and out-of-bag. Intervals are location-shifted bootstrap percentile intervals (Noma et al., 2021), which can undercover; the out-of-bag range is a sensitivity range and not a confidence interval. A metric is reported only if at least 95% of the draws are valid, and failed draws are kept without redrawing.
- Faithfulness is checked: with stage 31's training patients and folds the code reproduces the stored repeat 1, fold 1 predictions exactly. Two independent full runs in separate directories must produce byte-identical tables.

**B. Untouched-cohort evaluation, orientation and harmonization (seeds 2026122102 and 2026122201).**

- The Round 2 locked TCGA model (a run gate checks its MD5) is not refitted. Scores are computed and hashed before any outcome field is joined. The primary CPTAC-3 evaluation (variant H0, the Round 2 contract unchanged) is one comparison, and no success threshold is set.
- For the two array cohorts at most two harmonization variants are allowed in addition to the baseline: H1 within-gene quantile alignment to the TCGA training scale (the primary harmonization) and H2 within-gene z-scoring (a sensitivity). Both use other patients in the same cohort, so they cannot score a single patient. Variant choice is justified only by expression-only diagnostics, and no tuning follows an outcome. Dartmouth has no T category and a reduced gene universe, so it is scored with T omitted (primary for that cohort) and with AJCC stage III/IV as a proxy for T (sensitivity), under a rank adaptation fixed beforehand. It is a transport probe and not a replication.
- The GSE29609 orientation rule reads no survival field. It combines the GEO sample record, a raw Agilent channel test, and across-gene associations of expression with grade and T category against E-MTAB-1980 and TCGA-KIRC, with a positive-control condition and fixed thresholds, plus a fixed list of proliferation markers as supporting evidence. If the two main lines agree the orientation is that sign, if they conflict or are both silent it is unresolved, and a single non-silent line is used and labelled as such. The decided sign is applied in one loader before ranking. The association bootstrap retries a draw that raises a transient error on the same resampled indices and stops the run if a draw keeps failing, so none is dropped.
- Outcomes are evaluated in 14 cells: six for GSE29609 (two orientations by three variants), three for E-MTAB-1980, three for CPTAC-3 and two for Dartmouth. All are reported.
- The orientation is inferred from data; it conflicts with the deposited sample record and is not confirmed by the data submitters. The as-deposited GSE29609 survival analyses of stages 13, 24 and 46, the Round 2 GSE29609 transfer, the candidate ledger rows and the paper statements built on them are superseded by this finding and were not recomputed in Round 3.

**C. Stage and grade baselines (seeds 20260756 and 2026122201).**

- Same 517 patients, event-stratified folds, endpoint, horizon and metrics as stage 31, with the folds taken from the stored stage-31 assignment and checked against regeneration. Baselines are AJCC stage, grade, stage plus grade, two "-like" models fitted in-fold on the components that exist (pT, pN, pM and grade), and the age, sex, stage and grade model refitted.
- No published score is reproduced: tumor size, necrosis and performance status are not in the TCGA-KIRC files, and no point table was verified. The "-like" models must not be described as SSIGN or Leibovich scores. NX and MX are not recoded to N0 and M0.
- Layer 2 adds the Round 2 reduced ridge-expression pipeline to the same covariates in the same folds, so each difference is attributable to expression. Intervals are 1,000 patient bootstraps shared by all arms, conditional on the predictions.

Workflow flags `-R3FullRefit`, `-R3Baselines` and `-R3External` opt in to these stages, `-R2Cached` rejects them, and a default run reuses the saved `results/tables/r3_*.csv` aggregates. Patient-level and downloaded files stay under ignored `tmp/r3-*` directories. `python verify.py` checks the saved Round 3 tables offline. These analyses use research-use-only language and give no evidence of clinical utility.

## Round 4 exploratory analyses (2026-12-23 to 2026-12-24)

Round 4 adds seven scientific packages, an environment package and an artifact package. The specification, [R4_SPEC.md](docs/R4_SPEC.md), was frozen at git HEAD `f7905208ddc3b0b86045375c951423a8351ee8a0` before any Round 4 comparative result was computed. Parameters it left open are recorded as dated amendments appended to it. Existing results had already been inspected, so every Round 4 analysis is exploratory. The HYDRA selection rule, the nested benchmark, the acceptance criterion and its failure are unchanged, no selection gate is added, no clinical recommendation is made, and the work supports research use only.

| Package | Seed | Question | Record |
|---|---|---|---|
| `nulls` | 2026122301 | 22-gene list against uniform and matched gene lists; eligible ridge panel against random panels and all-QC ridge | [R4_NULLS.md](docs/R4_NULLS.md) |
| `metrics` | 2026122302 | Uno's C, IPCW AUC, calibration | [R4_METRICS.md](docs/R4_METRICS.md) |
| `endpoints` | 2026122303 | Pathologic M0; DSS and PFI; cumulative incidence | [R4_ENDPOINTS.md](docs/R4_ENDPOINTS.md) |
| `refit` | 2026122304 (new randomness only; fits keep the Round 3 streams) | Round 3 refit extended to 500 draws; selection stability | [R4_REFIT.md](docs/R4_REFIT.md) |
| `reordering` | 2026122305 | Recurrence of patient-pair ranking changes | [R4_REORDERING.md](docs/R4_REORDERING.md) |
| `external` | 2026122306 | 14 transfer cells rebuilt, both GSE29609 orientations, CPTAC-3 precision and simulation, accession search, RECA-EU | [R4_EXTERNAL.md](docs/R4_EXTERNAL.md) |
| `inference` | 2026122307 | Inventory of contrasts and Holm families | [R4_INFERENCE.md](docs/R4_INFERENCE.md) |

**Timing and what had been seen.** The package records govern. The points that limit how the results can be read are these.

- *WP3 `endpoints`.* The pre-specification was written before any WP3 model was fitted and has three dated amendments. After the first aggregation, with the other arms' results (including all M0 results) already seen, a repair that skipped an unused risk step was written for failed DSS and PFI ridge folds. A separate damaged input cache was found and the 41 affected folds recomputed. The repair was then withdrawn, because a repaired cell showed that the overflow was a diverged fit. The original rule applies: the DSS and PFI ridge refits are suppressed, and no result from the repaired cells was aggregated or reported.
- *WP4 `refit`.* The details were fixed before any Round 4 fit on the TCGA data. A machine-fault check was added after the run finished and its results were on disk; it changes no result.
- *WP5 `reordering`.* Its amendment was written after the WP4 results were known and after the synthetic tests and a synthetic timing run, but before any WP5 quantity was computed from the TCGA predictions.
- *WP6 `external`.* Parameters were set after the Round 3 results had been read and before the new bootstrap and simulation steps computed anything. The RECA-EU contract was frozen before any vital status, survival time or follow-up value was read.
- *WP7 `inference`.* Retrospective: every Round 3 and Round 4 estimate and interval had been read before the amendment. Holm adjustment within a family does not restore confirmatory status, and error across families and rounds is not controlled.

Only CPTAC-3 and RECA-EU were not inspected before their analyses were locked, and both have been inspected since. No Docker or other container is provided; the environment is pinned by `renv.lock`, `requirements-lock.txt` and `environment/r4/restore.R`. Workflow switches `-R4Refit`, `-R4Reordering`, `-R4Nulls`, `-R4Metrics`, `-R4Endpoints`, `-R4External` and `-R4Inference` opt in to the packages, `-R2Cached` rejects them, and a default run reuses the saved `results/tables/r4_*.csv` aggregates. Patient-level files and checkpoints stay under ignored `tmp/r4/`.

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

- Maintained text files use LF line endings (`.gitattributes`), and the run manifest uses contract `artifact-bytes-v1`: only CRLF is converted to LF for text paths, and other paths keep exact bytes. `python verify.py` runs in CI on Ubuntu 24.04 and Windows Server 2025. The `verify` and `r-tests` workflows passed on Ubuntu 24.04 and Windows Server 2025 at commit `0397b06`; later edits are covered by the CI run of their own commit (see Actions).
- Cached public inputs have committed checksums and package versions. Original retrieval dates were not recorded, so provenance does not substitute the pipeline run date for an access date.
- At matched list size, the full funnel is compared with survival-only, DE-only, each leave-one-GEO-out rule, and expression-matched control genes in the already inspected external cohorts. These are exploratory comparisons, not untouched validation.
- Engineering acceptance requires endpoint and patient-identity assertions, reproducible committed tables, and a built PDF. Scientific acceptance additionally requires a selection-aware CV concordance increment of at least 0.01 with a patient-level 95% interval above zero and no worse three-year Brier score; the external funnel comparison requires a paired 95% interval above zero against survival-only. Failed criteria are reported, not hidden.
- Automated validation checks cohort sizes, SVA diagnostics, candidate coverage, complete bootstrap grids, interval validity, output schemas, and funnel monotonicity.
- The strongest permitted gene-level label is **candidate prognostic association**.
