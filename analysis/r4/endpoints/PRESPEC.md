# WP3 pre-specification (amendment to docs/R4_SPEC.md)

**Dated 2026-12-23. Written before any WP3 model was fitted or any comparative metric was computed.** It fixes the items `docs/R4_SPEC.md` leaves open for WP3 (number of cross-validation repeats, criteria for an unsupported fit, uncertainty method) and the choices needed to run it. `run.R` records this file's MD5 in its provenance table.

**Seen before writing:** the endpoint table's notes sheets, event and missingness counts, the DSS/PFI/competing-risk codes, the OS agreement between the table and the repository, and marginal counts of stage, grade, T, N and event status among M0 patients. No model output of any kind.

## Cohorts

- **Base:** the 517 patients of the stage-31 benchmark.
- **M0:** base patients with `ajcc_pathologic_m` exactly `M0`. M1, MX and missing are excluded and counted separately.
- **DSS:** base patients with a non-missing `DSS_cr` (0, 1 or 2) and positive `DSS.time.cr`. `DSS_cr` is used as released. No cause of death is derived here.
- **PFI:** base patients with non-missing `PFI` and positive `PFI.time`.
- **Tumor-adjacent normals** (DE reference only): stage-31 rule (normals of test patients are excluded). In the M0 analysis, normals of patients without a documented M0 are excluded as well.

## Cross-validation

- 10 repeats of 5 outer folds, the benchmark's number of repeats.
- M0: strata are OS event x stage. Patients are sorted by stratum in random order and dealt to folds in turn.
- DSS and PFI share one set of folds over the 517, with strata (DSS state, PFI event) x stage, so that both endpoints are stratified by their event and stage and one DESeq2 fit serves both. A patient without an endpoint is left out of that endpoint's survival fits and scoring, not out of the unsupervised DE fit.
- Ridge inner folds: 5, stratified by event x stage inside the training rows.

## Models, fitted on training rows only

| Arm | Content |
|---|---|
| clinical | Cox: age, sex, stage, grade (high/low) |
| richer | Cox: age, sex, pT, pN (N1 vs N0/NX), pM (M1 vs M0/MX), grade (G1-2, G3, G4). pM is constant in M0 and is removed. Stage is not added to T/N/M. |
| hydra | clinical plus one gene chosen by the stage-31 `select_hydra_gene()` rule under the endpoint being fitted; clinical if no gene qualifies |
| ridge | stage-31 ridge: clinical unpenalized plus ridge-penalized training reproducible DEGs |

DE, normalization and the fixed GEO evidence are those of stage 31 (`r3_fit_de()`). In M0 the stage term no longer encodes metastasis; there is no separate M term.

**Level merging (counts only, no fit).** A factor level with fewer than 5 patients in an analysis cohort is merged with the adjacent level. In M0 this gives stage III-IV (stage IV has 3 patients) and T3-4 (T4 has 3).

## Endpoints

- **OS:** repository time and event. The table's OS is used only for reconciliation and a sensitivity of the OS-trained scores.
- **DSS:** cause-specific Cox; competing deaths (`DSS_cr == 2`) are censored at their time.
- **PFI:** Cox on the PFI event; deaths without progression (`PFI.cr == 2`) are censored.
- **Cumulative incidence:** Aalen-Johansen with competing death as a separate state, overall and by stage, at 1, 3 and 5 years.

## Evaluation

- Harrell C per repeat on pooled out-of-fold linear predictors (competing deaths censored for DSS and PFI), averaged over repeats. Sensitivity: mean within-fold C.
- OS only: 3-year IPCW Brier score and calibration slope as in `score_one()`. For DSS and PFI the Brier score is not reported: a cause-specific Cox model alone does not give cumulative incidence.
- OS-trained scores against DSS and PFI: the stored stage-31 out-of-fold predictions (clinical, hydra, ridge), and the richer model fitted to OS on the stored folds. These are scored before the endpoint refits.
- The same OS-trained predictions are also scored within M0 patients (evaluation only), so that restricting the evaluation set can be told apart from refitting in M0.
- Comparisons: richer, hydra and ridge each minus clinical; hydra and ridge minus richer; ridge minus hydra; and, per endpoint and arm, endpoint refit minus OS-trained.

## Uncertainty

Paired patient bootstrap, 2,000 draws, the same resampled patients for every arm and repeat, percentile 95% interval. It is **conditional on the saved out-of-fold predictions**: it omits refitting, gene selection, tuning and fold-assignment variability. No p-values and no multiplicity adjustment here (WP7).

## Unsupported fits

- A categorical level with no event among a training set (outer or ridge inner), a non-finite or non-converged coefficient, or a fitting error: that arm's fold is failed, with the reason recorded.
- An arm is reported for an analysis only if every fold of every repeat fitted. Nothing is imputed or replaced by the clinical prediction. The documented HYDRA fallback (no qualifying gene) is part of the rule, not a failure, and is counted.
- An endpoint with fewer than 40 events is not modelled.
- A cumulative-incidence horizon with fewer than 10 patients still at risk is suppressed.
- Machine faults (memory, known intermittent R faults) are re-executed with the same seeds and logged.

## Seeds (package seed 2026122303)

| Use | Seed |
|---|---|
| M0 outer folds, repeat r | 2026122303 + 1000 + r |
| DSS/PFI outer folds, repeat r | 2026122303 + 2000 + r |
| Ridge inner folds | 2026122303 + 100000*a + 1000*e + 10*r + f (a: 1 M0, 2 endpoints; e: 0 OS, 1 DSS, 2 PFI) |
| Patient bootstrap | 2026122303 + 9 |

## Amendment, 2026-12-23, after the first aggregation

**What happened.** The first full run failed the ridge arm in 8 of 50 DSS folds and 1 of 50 PFI folds with "initial values lead to overflow or underflow of the exp function", so the DSS and PFI ridge refits were suppressed. The other arms' results, including every M0 result, had been seen. No DSS or PFI ridge refit value had been computed.

**Cause.** `fit_ridge_cox()` (stage 31) computes a 3-year risk with glmnet's `survfit()`, which refits `coxph()` at the fitted coefficients on the uncentered design and overflows. DSS and PFI do not report a 3-year risk. The linear predictor, the only quantity they use, was already computed.

**Change.** `repair.R` refits only those cells with the identical `cv.glmnet` call, genes, design, inner folds and seeds, without the `survfit` step. It must reproduce a successful ridge fold of each repaired endpoint exactly. Overall-survival cells are never repaired. No rule, model, seed or metric changes. The fold audit marks repaired cells (`repaired = TRUE`).

## Amendment 2, 2026-12-23: a damaged input cache

**What happened.** The first run was stopped at its time limit after 59 of 100 folds and resumed. The resumed session rewrote `prepared.rds`, the cache its workers read. That file was damaged: it loaded with only a warning ("invalid or incomplete compressed data"), and 7 gene counts of one patient differed from two independently written copies. The 41 folds of the resumed session (DSS/PFI only) were computed from it. The determinism rerun and the ridge repair check exposed this: the 59 earlier folds matched the rerun exactly, and every later fold compared did not.

**Seen.** All first-aggregation results, including the DSS and PFI HYDRA refits that were affected. M0, OS-trained, clinical and richer results do not use the damaged counts.

**Change.** The 41 folds are discarded and recomputed with the same code and seeds. `run.R` now fails on any warning while loading the cache and checks the counts against a checksum. No rule, model, seed or metric changes.

## Amendment 3, 2026-12-23: amendment 1 is withdrawn

**What happened.** The cells that amendment 1 refitted were checked before any result from them was computed. The first recomputed DSS cell (repeat 3, fold 1) returned a linear predictor with a standard deviation of about 3e5, against about 1.6 for the reproduced successful DSS fold and 0.8 to 1.1 for every overall-survival ridge fold. The overflow was a symptom of a diverged fit, not a fault confined to the unused risk step. Amendment 1's premise was wrong.

**Change.** `repair.R` and its test are removed. The original rule applies: a fold with a fitting error or a non-converged fit fails, so the DSS and PFI ridge refits are suppressed. The fold audit gains `lp_sd`, the spread of each cell's linear predictor, as a diagnostic. It triggers no rule. No result from the refitted cells was aggregated or reported.
