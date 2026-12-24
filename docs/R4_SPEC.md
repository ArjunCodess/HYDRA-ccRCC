# Round 4 frozen specification

**Frozen 2026-12-23 at git HEAD `f7905208ddc3b0b86045375c951423a8351ee8a0`, before any Round 4 comparative result was computed.** Source: [IMPROVEMENT_PLAN_R4.md](IMPROVEMENT_PLAN_R4.md). Amendments are appended below as new dated sections stating what changed and why. The frozen text is never edited silently.

## General rules

- Every new scientific analysis is exploratory, because existing results have already been inspected. The original prediction criterion and its failure are unchanged.
- Round 1–3 outputs are preserved. Existing analysis functions are read-only dependencies. Round 4 uses separate entry points and scratch directories.
- Standard owned paths for a package `<id>` (`<ID>` is its upper-case form): `analysis/r4/<id>/`, `analysis/tests/r4_<id>.*`, `results/tables/r4_<id>_*.csv`, `results/figures/r4_<id>_*`, `docs/R4_<ID>.md`, `tmp/r4/<id>/`.
- Each scientific package (WP1–WP7) supplies `run.R` and `test.R`, records input hashes, software versions, seeds, elapsed time, exclusions and failures, and writes only aggregate results to tracked paths. Commands run from the repository root.
- Seeds are fixed, one per package. Any sub-stream is derived deterministically from the package seed and recorded.
- The first few iterations are benchmarked before a long run is scheduled.

| WP | id | Seed | Owned paths beyond the standard set |
|---|---|---|---|
| WP1 | `nulls` | 2026122301 | none |
| WP2 | `metrics` | 2026122302 | none |
| WP3 | `endpoints` | 2026122303 | none |
| WP4 | `refit` | 2026122304 | none |
| WP5 | `reordering` | 2026122305 | none |
| WP6 | `external` | 2026122306 | none |
| WP7 | `inference` | 2026122307 | none |
| WP8 | `environment` | 2026122308 | `renv.lock`, `renv/activate.R`, `.Rprofile`, `requirements-lock.txt`, `Dockerfile`, `.dockerignore`, `.github/workflows/r-tests.yml`, `environment/r4/` |
| WP9 | `artifacts` | 2026122309 | `.gitignore`, `verify.py`, `.github/workflows/verify.yml`, `analysis/tests/test_verify.py`, `analysis/42_review_artifact_manifest.py`, tracked tables selected by its frozen migration inventory |
| WP10 | `integration` | 2026122310 | `README.md`, `protocol.md`, `run_pipeline.ps1`, `paper/`, `analysis/paper_round4.py`, `analysis/41_review_claim_audit.py`, `analysis/43_review_pdf_audit.py`, `docs/VERIFY.md`, regenerated global provenance manifests |

## WP1 `nulls`: random-gene and matched-null comparisons

**Estimands.** (a) Where the observed 22-gene shortlist falls in reference distributions of equal-sized gene lists for external direction concordance, nominal same-direction support and within-list BH support, in E-MTAB-1980 and both GSE29609 orientations. (b) Prediction by random panels and all-QC ridge compared with the eligible ridge panel on the same outer folds.

**Fixed.**
- 10,000 equal-sized null lists, without replacement within each draw, from the reproducible-DEG pool and the globally survival-FDR-significant pool.
- Additional matched draws control for TCGA expression abundance, variability, absolute survival statistic and external mapping availability, using quantile strata.
- External gene associations are computed once with the existing cohort-specific models.
- 100 random panels per outer fold, sized to the eligible ridge panel, from training-only count-QC genes, with the ridge tuning grid and inner folds. All-QC ridge once per outer fold.
- Pilot of 5 panels, then a cap of 24 CPU-hours.
- Report empirical distributions, Monte Carlo uncertainty and plus-one tail probabilities.

**Exclusions and rules.** No external outcome influences matching. Each observed list keeps its mapped denominator. Sparse-stratum relaxation is documented and balance reported. If the cap binds, report the completed balanced draw count. Comparisons are conditional, with residual gene correlation and selection bias stated.

**Accept.** Observed statistics reproduce existing results where applicable; a training-only leakage fixture passes.

## WP2 `metrics`: censoring, discrimination and calibration

**Estimands.** Uno's truncated C and cumulative/dynamic IPCW AUC at 1, 3 and 5 years; Cox calibration slope; 3-year smooth IPCW calibration curve; relative-risk slopes for locked external linear predictors.

**Fixed.**
- Saved 517-patient benchmark; external scores through the Round 3 loaders.
- Censoring estimated separately within each evaluation cohort; risk sets and effective weights reported.
- TCGA metrics per repeat, patient resampling paired across strategies and repeats, with a within-fold concordance sensitivity.
- 2,000 bootstrap draws, labelled conditional on saved fits.
- Calibration spline with 3 degrees of freedom on the complementary log-log risk scale.

**Suppression.** A horizon is suppressed, and shown as unavailable, if censoring survival is below 0.10, or there are fewer than 10 events or fewer than 10 controls. Calibration curves are restricted to supported predictions, with observed risk distributions shown. External absolute calibration is unavailable without a transferable training baseline hazard and a compatible time origin.

**Accept.** Synthetic censoring and tie fixtures agree with an established R implementation; existing slopes reproduce.

## WP3 `endpoints`: M0 disease and alternative endpoints

**Estimands.** Prediction by clinical, richer clinical, HYDRA and eligible ridge models in pathologic M0 patients; performance of OS-trained out-of-fold scores, then of endpoint-specific refits, for DSS and PFI; cumulative incidence with competing mortality.

**Fixed.**
- Repeated 5-fold cross-validation stratified by event and stage; selection and tuning inside training folds; constant M term removed.
- Endpoints from the TCGA Clinical Data Resource supplementary table, retrieved and checksummed; unique KIRC patient barcodes; OS discrepancies reconciled; DSS and PFI definitions, missingness and eligibility documented.
- OS-trained scores are evaluated before endpoint-specific refits, which use the same nested design.
- DSS uses cause-specific Cox with competing deaths censored.

**Exclusions and suppression.** Only explicitly documented pathologic M0; MX and missing are excluded, with the full exclusion and event flow reported. Cause of death is never inferred from vital status alone. Failed or unsupported fits are suppressed with reasons. If the download cannot be verified, complete M0 OS and publish a blocked endpoint audit.

**Accept.** No MX patient enters M0; joins are one-to-one; competing deaths are distinguishable; each comparison uses identical eligible patients.

## WP4 `refit`: extended full refit and stability

**Estimands.** Harrell optimism-corrected, OOB, .632 and .632+ performance; bootstrap stability of selection (selection frequencies, fallback frequency, inclusion probabilities, selection entropy, pairwise shortlist Jaccard overlap).

**Fixed.**
- Round 3 version 1.1 extended to 500 refit draws on 2 workers.
- The original RNG streams are preserved; seed 2026122304 applies only to new randomness, such as choosing the draws to rerun, and never replaces them.
- DESeq2 safeguards, normalization, fixed external evidence, retry policy, statistical failures and the 95% validity rule are unchanged.
- Keyed resume checkpoints and a separate output namespace.
- The original 60-draw prefix is reproduced before the extension is accepted.
- 20 deterministically sampled draws are rerun independently, comparing genes, predictions and metrics.
- Monte Carlo standard errors and convergence at 60, 100, 250 and 500 draws.
- Ignored, keyed OOB predictions saved for WP5: draw ID, patient ID, selected gene, clinical, HYDRA and ridge linear predictors.

**Exclusions and rules.** All failures stay accounted for. OOB percentile ranges are not called confidence intervals. No formal stability-selection error guarantee is claimed.

**Accept.** Prefix comparisons pass; interrupted runs resume identically.

## WP5 `reordering`: reproducibility of patient-pair ranking changes

**Estimands.** Over survival-comparable pairs, separately for HYDRA and ridge against the clinical model: distribution of net correction probability, and fraction of consistently beneficial or harmful pairs, stratified by same versus different selected gene across draws. Participation in corrections and harms per patient, aggregated by stage and grade.

**Fixed.**
- Only draws where both patients are OOB; record orderings, corrections, harms and ties.
- At least 30 jointly OOB draws per pair.
- 80% agreement threshold.
- Descriptive reference from permuting draw-specific correction labels within clinical-margin strata.

**Exclusions and suppression.** Pairs with fewer than 30 jointly OOB draws are excluded. No patient identifiers are published. The permutation reference is descriptive because pairs and bootstrap fits are dependent.

**Accept.** Pair counts reconcile with independently recomputed OOB concordance; swapping model labels reverses net changes; identical predictors give zero change.

## WP6 `external`: external evidence, precision and orientation

**Estimands.** The 14 Round 3 transfer cells; GSE29609 gene associations, funnel comparisons and direction counts under both orientations; CPTAC-3 paired bootstrap precision, and simulated coverage and probability of excluding zero.

**Fixed.**
- CPTAC-3: 171 patients, 30 deaths.
- Correlated clinical and augmented scores simulated from the observed score distribution and censoring pattern, at true ΔC of 0, 0.01, 0.025 and 0.05.
- 2,000 simulated cohorts per scenario, repeated at larger sample sizes.
- Accession search extended over GEO, BioStudies, GDC and published cohort metadata.

**Exclusions and rules.** Deposited and inverted results are reported side by side; orientation is never chosen by survival performance. A qualifying cohort needs public expression, linked survival times and events, compatible covariates, primary ccRCC and a defensible independence check; its mapping and analysis contract is frozen before outcomes are inspected, and a validation run needs a separately locked specification. Restricted access, uncertain overlap and missing endpoints are documented exclusions. No retrospective observed-power claim.

**Accept.** Round 3 point estimates reproduce; simulation null behaviour is documented; every accession decision has a source and reason.

## WP7 `inference`: multiplicity and inference audit

**Estimands.** A machine-readable inventory of reported contrasts (cohort, endpoint, model, variant, horizon, inspection history, uncertainty type), with raw and Holm-adjusted values.

**Holm families.**
1. The 14 external transfer contrasts, tested with paired, null-centred bootstrap tests.
2. Separately, each new endpoint-by-model family.
3. Separately, each new null-comparison family.

Existing gene-level FDR families are preserved. Descriptive diagnostics stay outside formal hypothesis families.

**Accept.** Every reported inferential cell is accounted for; missing tests have reasons; no adjustment is presented as restoring confirmatory status.

## WP8 `environment`: reproducible environment and CI

**Estimand.** None (engineering).

**Fixed.** R 4.6.1, compatible Bioconductor and exact package versions from the working installation; Python dependencies with hashes; CPU-only container and native Windows restoration instructions; synthetic R CI including the `R3_SKIP_LOCAL=1` route and all new synthetic tests.

**Exclusions.** Raw-data runs are opt-in. Container validation is recorded as unavailable if Docker is not installed.

**Accept.** Clean restore, synthetic R suite and Python verification pass.

## WP9 `artifacts`: artifact hygiene and verification

**Estimand.** None (engineering).

**Fixed.** Inventory all eight tracked blobs over 5,000,000 bytes and all patient-level outputs of any size; package redistributable aggregates with SHA-256 manifests and retrieval instructions; verification distinguishes lightweight checkout, restored artifacts and full local reproduction; typed Python interfaces and tests for missing, corrupted and line-ending-normalized files.

**Exclusions.** Patient-level data stay local unless redistribution is explicitly authorized. A file leaves the Git index only after restoration or regeneration is validated; working copies, history and original hashes are preserved.

**Accept.** A clean lightweight checkout verifies offline; restored outputs reproduce aggregate checks; no newly tracked patient-level table.

## WP10 `integration`: manuscript and integration

**Estimand.** None (editorial).

**Fixed.** Aggregate results enter through generated macros; main paper near eight pages; lead with the failed HYDRA criterion, the ridge comparison and external precision; ranking-stability figure in the main text only if interpretable; detailed diagnostics in the supplement; stale GSE29609 wording reconciled; the internally evaluated eligible ridge model is distinguished from the locked external transfer model.

**Accept.** `python verify.py`, `powershell -File build_paper.ps1`, the PDF audit and stages 41, 42, 18 and 12 in order; generated numbers consistent, figures readable, hosted CI evidence at the integration SHA.

## Scheduling constraints

- Order: WP8 and this freeze first; WP1–WP4 and WP6 are independent; WP5 follows WP4; WP7 follows completed aggregate tables; WP9 follows scientific regression checks; WP10 is last.
- Heavy R jobs run sequentially by default. The hard ceiling is 2 heavy R jobs at once with 2 workers each.
- Check free RAM before starting any heavy job. Each R process can peak at about 4.4 GiB, so start a second job only if free memory covers every process.
- If compute is limiting, keep the 500-draw refit and reduce the balanced random-panel count.

## Parameters the plan does not fix

Each item must be fixed by a dated amendment before its package computes a comparative result.

- WP1: whether 10,000 applies to each pool and matching scheme; number of quantile strata and relaxation order; the prediction metric for the random-panel comparison.
- WP2: the rule defining supported predictions for calibration curves.
- WP3: number of cross-validation repeats; criteria for an unsupported fit; uncertainty method.
- WP5: number of permutations; clinical-margin strata.
- WP6: number of bootstrap draws; simulation model details; the larger sample sizes.
- WP7: number of bootstrap draws for the tests; family-wise level; exact family membership.

## What cannot be done

- Restore confirmatory status, by multiplicity adjustment or any other retrospective step, or change the failed original criterion.
- Claim an additional untouched validation cohort: none is established.
- Score exact SSIGN or Leibovich, show prospective clinical utility, independently verify patient identity, or reliably calibrate external absolute risk without additional fields or data.
- Give formal stability-selection error guarantees from bootstrap diagnostics.
- Treat sign-reversed GSE29609 pooled-reference ratios as abundance ranks.
- Remove historical blobs: existing Git history keeps them.

A negative result, unstable selection or the absence of another eligible cohort is an acceptable outcome when fully reported.

## Status of results

Research use only. Not for clinical use. All Round 4 analyses are exploratory, and nothing here is a validated clinical tool or should inform patient care.

## Amendment 2026-12-23: WP8 container removed

The owner decided that this repository does not use Docker. WP8 no longer owns or delivers `Dockerfile` or `.dockerignore`, the CPU-only container under "Fixed" is dropped, and the exclusion about recording container validation no longer applies. The environment is reproduced with `renv.lock`, `requirements-lock.txt` and `environment/r4/restore.R`, checked by `.github/workflows/r-tests.yml`. No result or analysis rule changes.

## Amendment 2026-12-23: WP1 `nulls` open parameters

The text below was recorded in [analysis/r4/nulls/amendment.md](../analysis/r4/nulls/amendment.md) by its package and appended here on 2026-12-23 by WP9, because the package did not own this file. It is copied from that record; headings are moved down a level. The timing statements inside it are the package's own.

Fixed before any external association statistic of a null list and before any random-panel metric was computed or read. Before writing this file only the following was looked at: pool sizes, the range of the TCGA Wald statistic in the pools and of the observed genes, ridge panel sizes, and the run time of three random-panel fits and one all-QC fit on one fold (their predictions were discarded and not scored). The spec's section "Parameters the plan does not fix" requires these items.

1. **Number of lists.** 10,000 applies to every combination of observed list, pool and matching scheme.
2. **Observed lists.** The spec says "22-gene shortlist". The repository has a 23-gene priority shortlist (`high_confidence_candidate_genes.csv`) and a 22-gene matched list (`funnel_matched_lists.csv`, rule `complete_rule`, which drops TNFAIP2). The 22-gene list is primary. The 23-gene list is secondary and is reported in full.
3. **Pools.** Symbol level. Reproducible-DEG pool: rows of `reproducible_deg_tcga_gse40435_gse53757.csv` with `reproducible_deg`. Survival-FDR pool: rows of `tcga_kirc_apeglm_all_gene_survival.csv` with `global_fdr < 0.05`, a gene symbol, and one row per symbol (smallest FDR, then gene ID). Observed genes stay in their pools.
4. **Matching covariates.** TCGA only: mean and SD of VST expression over the 517 complete-case tumours, absolute Wald statistic of the adjusted all-gene Cox model. Plus two flags for whether the symbol exists in the E-MTAB-1980 and GSE29609 expression matrices. No external survival field is read.
5. **Strata and relaxation.** Quantile bins within each pool: 4 (abundance), 4 (variability), 20 (absolute statistic). The mapping pattern is exact and never relaxed. A cell needs at least 25 genes. Otherwise, in order: drop variability; drop abundance; widen the statistic bin by 1, 2, ... neighbouring bins.
6. **Tests.** The plus-one upper-tail probability (null at least as high as observed) is the test quantity. The lower tail is reported beside it and is descriptive. Draws that exclude the observed genes from the candidate sets are a descriptive sensitivity.
7. **Random-panel metric.** For draw `b`, the `b`-th panel of each of the five folds of a repeat gives pooled out-of-fold predictions. Primary metric: Harrell C minus the clinical model's C, per repeat, averaged over 10 repeats (the stage-31 estimand). Secondary: IPCW Brier at 3 years (same averaging) and within-fold concordance. The eligible and all-QC ridge arms are summarised identically.
8. **Folds and grid.** The 50 outer folds and the inner-fold assignment of stage 31. "Same tuning grid" means the same rule: `fit_ridge_cox` unchanged, glmnet's default lambda path, `lambda.min` on deviance.
9. **Run order and cap.** All-QC ridge first, then panels in blocks of 10 draws over all 50 folds. The balanced count is the largest `b` with draws 1..b complete in all folds. The 24 CPU-hour cap counts the CPU time of every worker process of part (b), including loading.

### Addendum, same day, after the balance check and before any external association

The draws above were generated and their covariate balance inspected. No external survival time or event had been read by any WP1 code. The 22-gene list sits at the upper end of the TCGA statistic in both pools, so matched draws keep a standardized difference on the absolute statistic of 0.46 (reproducible-DEG pool) and 0.24 (survival-FDR pool). On balance alone, abundance/variability/statistic bin settings of 4/4/40, 4/4/50, 3/3/50, 2/2/50, 4/4/100 and 2/2/100 were compared; none removed the difference and finer bins worsened abundance balance. The setting of item 5 (4/4/20) is kept.

One descriptive sensitivity is added: `matched_nearest_statistic`, where each observed gene's candidates are the 50 pool genes of the same mapping pattern closest in absolute statistic (observed genes included, no abundance or variability matching). It is not part of any test family.

## Amendment 2026-12-23: WP2 `metrics` open parameters

The text below was recorded in [docs/R4_METRICS.md, section 1](R4_METRICS.md) by its package and appended here on 2026-12-23 by WP9, because the package did not own this file. It is copied from that record; headings are moved down a level. The timing statements inside it are the package's own.

[R4_SPEC.md](R4_SPEC.md) leaves some parameters open and requires a dated amendment before comparative results are computed. This package does not own that file, so the rules are recorded here, written before `analysis/r4/metrics/run.R` was first run, and should be appended to the specification by its owner.

**Supported predictions for calibration curves (the item the specification names).**
A curve is drawn only if the 3-year horizon passes the suppression rule. Its range of predicted 3-year risk runs from the 5th to the 95th percentile (R `quantile`, type 7) of the arm's out-of-fold predictions, intersected over the ten repeats (largest 5th percentile to smallest 95th percentile). The grid has 101 equally spaced points in that range. Nothing outside it is extrapolated or plotted.

**Other choices.**

- Horizons: 365, 1,095 and 1,825 days; 12, 36 and 60 months where a cohort's time is deposited in months. A cohort whose time unit is unverified (GSE29609) gets no horizon metric: those cells are unavailable.
- Censoring distribution G: reverse Kaplan-Meier within the evaluation cohort, re-estimated in every bootstrap draw. At tied times deaths precede censorings, the convention of `survival::concordance(timewt = "n/G2")`.
- Uno's C truncated at t: deaths at or before t, weight G(T-)^-2, comparable pairs as in `survival::concordance`, half credit for tied scores.
- Cumulative/dynamic AUC at t: cases died at or before t with weight 1/G(T-); controls are followed beyond t and share one weight.
- Suppression at t: G(t) below 0.10, fewer than 10 deaths by t, or fewer than 10 patients followed beyond t. It applies to Uno's C, AUC and the calibration curve.
- TCGA: each metric is computed per repeat and averaged over the ten repeats. Intervals are 95% percentiles of 2,000 patient draws (seed 2026122302), one draw matrix shared by all strategies and repeats. They are conditional on the saved fits.
- Within-fold sensitivity: only pairs scored in the same fold; numerators and denominators are summed over folds, as in [WITHIN_FOLD.md](WITHIN_FOLD.md).
- External cohorts: seed 2026122302 + 1 (GSE29609), + 2 (E-MTAB-1980), + 3 (CPTAC-3), + 4 (Dartmouth D1), + 5 (Dartmouth D2), 2,000 draws. Variants and orientations of one cohort share draws.
- Calibration curve: weighted binomial regression of the 3-year status on a natural spline (3 degrees of freedom) of log(-log(1 - predicted risk)), complementary log-log link, IPCW weights. Knots are set from the full sample of each repeat and held fixed in bootstrap draws. Curves are averaged over repeats; the band is pointwise.
- Calibration slope: the Cox coefficient of the saved linear predictor (Efron ties), per repeat, averaged. For external linear predictors it is a relative-risk slope only. External absolute calibration is unavailable.

## Amendment 2026-12-23: WP3 `endpoints` pre-specification and its changes

The text below was recorded in [analysis/r4/endpoints/PRESPEC.md](../analysis/r4/endpoints/PRESPEC.md) by its package and appended here on 2026-12-23 by WP9, because the package did not own this file. It is copied from that record; headings are moved down a level. The timing statements inside it are the package's own.

**Dated 2026-12-23. Written before any WP3 model was fitted or any comparative metric was computed.** It fixes the items `docs/R4_SPEC.md` leaves open for WP3 (number of cross-validation repeats, criteria for an unsupported fit, uncertainty method) and the choices needed to run it. `run.R` records this file's MD5 in its provenance table.

**Seen before writing:** the endpoint table's notes sheets, event and missingness counts, the DSS/PFI/competing-risk codes, the OS agreement between the table and the repository, and marginal counts of stage, grade, T, N and event status among M0 patients. No model output of any kind.

### Cohorts

- **Base:** the 517 patients of the stage-31 benchmark.
- **M0:** base patients with `ajcc_pathologic_m` exactly `M0`. M1, MX and missing are excluded and counted separately.
- **DSS:** base patients with a non-missing `DSS_cr` (0, 1 or 2) and positive `DSS.time.cr`. `DSS_cr` is used as released. No cause of death is derived here.
- **PFI:** base patients with non-missing `PFI` and positive `PFI.time`.
- **Tumor-adjacent normals** (DE reference only): stage-31 rule (normals of test patients are excluded). In the M0 analysis, normals of patients without a documented M0 are excluded as well.

### Cross-validation

- 10 repeats of 5 outer folds, the benchmark's number of repeats.
- M0: strata are OS event x stage. Patients are sorted by stratum in random order and dealt to folds in turn.
- DSS and PFI share one set of folds over the 517, with strata (DSS state, PFI event) x stage, so that both endpoints are stratified by their event and stage and one DESeq2 fit serves both. A patient without an endpoint is left out of that endpoint's survival fits and scoring, not out of the unsupervised DE fit.
- Ridge inner folds: 5, stratified by event x stage inside the training rows.

### Models, fitted on training rows only

| Arm | Content |
|---|---|
| clinical | Cox: age, sex, stage, grade (high/low) |
| richer | Cox: age, sex, pT, pN (N1 vs N0/NX), pM (M1 vs M0/MX), grade (G1-2, G3, G4). pM is constant in M0 and is removed. Stage is not added to T/N/M. |
| hydra | clinical plus one gene chosen by the stage-31 `select_hydra_gene()` rule under the endpoint being fitted; clinical if no gene qualifies |
| ridge | stage-31 ridge: clinical unpenalized plus ridge-penalized training reproducible DEGs |

DE, normalization and the fixed GEO evidence are those of stage 31 (`r3_fit_de()`). In M0 the stage term no longer encodes metastasis; there is no separate M term.

**Level merging (counts only, no fit).** A factor level with fewer than 5 patients in an analysis cohort is merged with the adjacent level. In M0 this gives stage III-IV (stage IV has 3 patients) and T3-4 (T4 has 3).

### Endpoints

- **OS:** repository time and event. The table's OS is used only for reconciliation and a sensitivity of the OS-trained scores.
- **DSS:** cause-specific Cox; competing deaths (`DSS_cr == 2`) are censored at their time.
- **PFI:** Cox on the PFI event; deaths without progression (`PFI.cr == 2`) are censored.
- **Cumulative incidence:** Aalen-Johansen with competing death as a separate state, overall and by stage, at 1, 3 and 5 years.

### Evaluation

- Harrell C per repeat on pooled out-of-fold linear predictors (competing deaths censored for DSS and PFI), averaged over repeats. Sensitivity: mean within-fold C.
- OS only: 3-year IPCW Brier score and calibration slope as in `score_one()`. For DSS and PFI the Brier score is not reported: a cause-specific Cox model alone does not give cumulative incidence.
- OS-trained scores against DSS and PFI: the stored stage-31 out-of-fold predictions (clinical, hydra, ridge), and the richer model fitted to OS on the stored folds. These are scored before the endpoint refits.
- The same OS-trained predictions are also scored within M0 patients (evaluation only), so that restricting the evaluation set can be told apart from refitting in M0.
- Comparisons: richer, hydra and ridge each minus clinical; hydra and ridge minus richer; ridge minus hydra; and, per endpoint and arm, endpoint refit minus OS-trained.

### Uncertainty

Paired patient bootstrap, 2,000 draws, the same resampled patients for every arm and repeat, percentile 95% interval. It is **conditional on the saved out-of-fold predictions**: it omits refitting, gene selection, tuning and fold-assignment variability. No p-values and no multiplicity adjustment here (WP7).

### Unsupported fits

- A categorical level with no event among a training set (outer or ridge inner), a non-finite or non-converged coefficient, or a fitting error: that arm's fold is failed, with the reason recorded.
- An arm is reported for an analysis only if every fold of every repeat fitted. Nothing is imputed or replaced by the clinical prediction. The documented HYDRA fallback (no qualifying gene) is part of the rule, not a failure, and is counted.
- An endpoint with fewer than 40 events is not modelled.
- A cumulative-incidence horizon with fewer than 10 patients still at risk is suppressed.
- Machine faults (memory, known intermittent R faults) are re-executed with the same seeds and logged.

### Seeds (package seed 2026122303)

| Use | Seed |
|---|---|
| M0 outer folds, repeat r | 2026122303 + 1000 + r |
| DSS/PFI outer folds, repeat r | 2026122303 + 2000 + r |
| Ridge inner folds | 2026122303 + 100000*a + 1000*e + 10*r + f (a: 1 M0, 2 endpoints; e: 0 OS, 1 DSS, 2 PFI) |
| Patient bootstrap | 2026122303 + 9 |

### Amendment, 2026-12-23, after the first aggregation

**What happened.** The first full run failed the ridge arm in 8 of 50 DSS folds and 1 of 50 PFI folds with "initial values lead to overflow or underflow of the exp function", so the DSS and PFI ridge refits were suppressed. The other arms' results, including every M0 result, had been seen. No DSS or PFI ridge refit value had been computed.

**Cause.** `fit_ridge_cox()` (stage 31) computes a 3-year risk with glmnet's `survfit()`, which refits `coxph()` at the fitted coefficients on the uncentered design and overflows. DSS and PFI do not report a 3-year risk. The linear predictor, the only quantity they use, was already computed.

**Change.** `repair.R` refits only those cells with the identical `cv.glmnet` call, genes, design, inner folds and seeds, without the `survfit` step. It must reproduce a successful ridge fold of each repaired endpoint exactly. Overall-survival cells are never repaired. No rule, model, seed or metric changes. The fold audit marks repaired cells (`repaired = TRUE`).

### Amendment 2, 2026-12-23: a damaged input cache

**What happened.** The first run was stopped at its time limit after 59 of 100 folds and resumed. The resumed session rewrote `prepared.rds`, the cache its workers read. That file was damaged: it loaded with only a warning ("invalid or incomplete compressed data"), and 7 gene counts of one patient differed from two independently written copies. The 41 folds of the resumed session (DSS/PFI only) were computed from it. The determinism rerun and the ridge repair check exposed this: the 59 earlier folds matched the rerun exactly, and every later fold compared did not.

**Seen.** All first-aggregation results, including the DSS and PFI HYDRA refits that were affected. M0, OS-trained, clinical and richer results do not use the damaged counts.

**Change.** The 41 folds are discarded and recomputed with the same code and seeds. `run.R` now fails on any warning while loading the cache and checks the counts against a checksum. No rule, model, seed or metric changes.

### Amendment 3, 2026-12-23: amendment 1 is withdrawn

**What happened.** The cells that amendment 1 refitted were checked before any result from them was computed. The first recomputed DSS cell (repeat 3, fold 1) returned a linear predictor with a standard deviation of about 3e5, against about 1.6 for the reproduced successful DSS fold and 0.8 to 1.1 for every overall-survival ridge fold. The overflow was a symptom of a diverged fit, not a fault confined to the unused risk step. Amendment 1's premise was wrong.

**Change.** `repair.R` and its test are removed. The original rule applies: a fold with a fitting error or a non-converged fit fails, so the DSS and PFI ridge refits are suppressed. The fold audit gains `lp_sd`, the spread of each cell's linear predictor, as a diagnostic. It triggers no rule. No result from the refitted cells was aggregated or reported.

## Amendment 2026-12-23: WP6 `external` open parameters

The text below was recorded in [docs/R4_EXTERNAL.md, section 1](R4_EXTERNAL.md) by its package and appended here on 2026-12-23 by WP9, because the package did not own this file. It is copied from that record; headings are moved down a level. The timing statements inside it are the package's own.

The plan does not fix the following. They were set in `analysis/r4/external/functions.R` on 2026-12-23, before the bootstrap and simulation steps computed anything, and after the Round 3 results were known. `docs/R4_SPEC.md` is outside this package's owned paths, so this section records the amendment for the integrator to append there.

| Parameter | Value |
| --- | --- |
| Seeds | package seed 2026122306; bootstrap +1; RECA-EU +2; calibration population +10; independent check +11; cohort seed = 2026122306 + 1000 + ((scenario - 1) * 10 + (size - 1)) * 10000 + cohort; Round 3 reproductions keep their Round 3 seeds |
| CPTAC-3 bootstrap | 10,000 paired patient draws |
| Simulation sizes | 171, 342, 684, 1,368 patients (1, 2, 4, 8 times) |
| Interval inside the simulation | percentile 95%, 1,000 paired draws, as in Round 3 |
| Scores | smoothed bootstrap of the 171 observed (clinical, augmented) pairs, kernel 0.1, mean and covariance preserved |
| Hazard | proportional, Weibull baseline, shape from a marginal fit to the 171 patients |
| Truth | population Harrell C (size 1,000,000) under the simulated censoring; clinical C held at the observed value; augmented-score effect solved for delta C |
| Censoring | reverse Kaplan-Meier of CPTAC-3 follow-up, independent of scores |
| Events | expected fraction held at 30/171 |

## Amendment 2026-12-23: WP4 `refit` open parameters

The text below was recorded in [docs/R4_REFIT.md, section 1](R4_REFIT.md) by its package and appended here on 2026-12-24 by WP10, because the package did not own this file. It is copied from that record. The timing statements inside it are the package's own. The post hoc machine-fault check added on 2026-12-24 is in section 2 of that document and is not part of this amendment.

[R4_SPEC.md](R4_SPEC.md) fixes the package. The points below fill in definitions it leaves open. They were written after the synthetic tests and before any Round 4 fit on the TCGA data.

**Fits.** `r3_fit_pipeline()` and everything it calls are used unchanged (specification `r3-full-refit-1.1`, stream seed 2026122201, 5 ridge inner folds, runtime-fault pattern and 5 retries). [fit.R](../analysis/r4/refit/fit.R) only adds a record of the genes `select_hydra_gene()` holds on entry (reproducible DEGs) and on return (the **shortlist**: genes passing every HYDRA gate). Stream 1 is the full-cohort fit and stream d + 1 is draw d, for d up to 500, so draws 0–60 keep Round 3's streams.

**Prefix acceptance.** Draws 0–60 are refitted from scratch, not copied. Against the stored Round 3 records, the extension is accepted only if the streams, input hashes and cohort digest match, all non-numeric fields and bootstrap rows are identical, and every metric, linear predictor and three-year risk differs by at most 1e-8. Exact identity is also reported. The four Round 3 tables are rebuilt from draws 0–60 and compared with the committed files.

**Independent rerun.** 20 draw IDs are sampled without replacement from 1–500 with `set.seed(2026122304, "Mersenne-Twister", "Inversion", "Rejection")`. They are refitted by new processes in a separate directory and compared with the main run (rows, predictions, gene sets).

**Failures.** Statistical failures (a clinical level without a death, no event, no shared comparable pairs) are kept and never redrawn. A draw failing with any other message, including a runtime fault that survives its 5 retries, is re-executed on the same stream up to 3 more times. The replaced record is kept.

**Validity.** As in Round 3, a contrast is reported only if at least 95% of the planned draws are valid, applied to each prefix (60, 100, 250, 500 draws).

**Monte Carlo standard errors.** Harrell, .632 and OOB mean: analytic (SD / √B, times 0.632 for .632). .632+: delete-one-draw jackknife. Interval limits: SD over 2,000 resamples of the draws (seed 2026122304). These describe only the error from a finite number of draws, not sampling uncertainty about patients.

**Stability diagnostics** (bootstrap diagnostics, with no false-selection error guarantee; draws with a fitted pipeline):
- Selection frequency: share of draws whose HYDRA gene is the gene. Inclusion probability: share of draws whose shortlist contains it.
- Fallback frequency: share of draws where HYDRA reduces to the clinical model.
- Selection entropy: plug-in Shannon entropy (bits) of the chosen gene, with "none" as a category. The Miller–Madow correction is also given.
- Pairwise Jaccard: intersection over union of two draws' shortlists, over all pairs. A pair of two empty shortlists is undefined and counted. The same overlap for reproducible-DEG sets is reported as context.

## Amendment 2026-12-24: WP5 `reordering` open parameters

The text below was recorded in [analysis/r4/reordering/amendment.md](../analysis/r4/reordering/amendment.md) by its package and appended here on 2026-12-24 by WP10, because the package did not own this file. It is copied from that record. The timing statements inside it are the package's own.

Written after the synthetic tests and a timing run on synthetic data, and before any WP5 quantity was computed from the TCGA predictions. Seen before writing: the WP4 results in `docs/R4_REFIT.md`, the column names and row counts of the two WP4 input files, the number of HYDRA fallback and unfitted-ridge rows, the marginal counts of stage, grade, sex and death, and the range and median of the number of draws in which a patient is out of bag. No linear predictor of two patients had been compared.

1. **Pairs.** 517 patients. A pair is comparable when the patient with the shorter time died, or at equal times one died and the other was censored (the rule of `survival::concordance` and of the within-fold audit). The pair enters a draw only when both patients are out of bag in it. Credit is 1 when the patient who died earlier has the higher linear predictor, 0.5 when the two are exactly equal, 0 otherwise. A pair needs at least 30 such draws.
2. **Net correction probability.** Mean over a pair's joint draws of augmented credit minus clinical credit, in [-1, 1].
3. **Consistent pairs (primary).** Beneficial: a correction (clinical credit 0, augmented 1) in at least 80% of the pair's joint draws. Harmful: a harm (1 to 0) in at least 80%. The denominator is all eligible pairs; draws without a change count against agreement.
4. **Secondary, descriptive.** Directional agreement: among pairs whose ordering changed (correction or harm) in at least 10 draws, the fraction in which at least 80% of the changes were corrections, or harms.
5. **Fallback draws.** A HYDRA draw with no qualifying gene uses the clinical prediction: it counts among a pair's joint draws and contributes no change. It has no gene, so it is left out of the gene stratification. The primary counts are also reported without it, as a sensitivity.
6. **Same or different gene.** Over ordered pairs of distinct draws of one eligible patient pair: the probability that the pair is corrected (harmed) in the second draw given that it was in the first, separately for second draws with the same and with a different selected gene, pooled over patient pairs, beside the unconditional probability.
7. **Permutation reference.** 1,000 permutations per arm. Augmented orderings are permuted among the pair observations of one draw that share the clinical credit (wrong, tied, right) and the decile of the absolute clinical linear-predictor difference within that draw and credit. Clinical credit is held fixed because a correction is only possible where the clinical order is wrong. The reference keeps the number of corrections and harms of every draw and stratum, and the selected gene of every draw, and breaks the link between a change and the particular patient pair. Reported: mean, 2.5th and 97.5th percentiles, minimum, maximum and the number of permutations at least as large as observed. No test or p-value is claimed: pairs share patients and draws share data.
8. **Participation.** For each patient, corrections and harms summed over the patient's eligible pairs and their joint draws, divided by the number of those pair-draws; summarised by stage and by grade. A pair-draw counts for both members.
9. **Seeds.** `Mersenne-Twister`, `Inversion`, `Rejection`; HYDRA permutations 2026122305 + 1, ridge + 2.

## Amendment 2026-12-24: WP7 `inference` open parameters

The text below was recorded in [analysis/r4/inference/amendment.md](../analysis/r4/inference/amendment.md), also in [docs/R4_INFERENCE.md, section 1](R4_INFERENCE.md), by its package and appended here on 2026-12-24 by WP10, because the package did not own this file. It is copied from that record. The timing statements inside it are the package's own.

Written before any WP7 p-value or adjusted value was computed. Seen before writing: every Round 3 and Round 4 estimate and interval, the WP1 plus-one tail probabilities, the two RECA-EU null-centred p-values of WP6, and the structure of the saved prediction files. All of this is retrospective and exploratory. Adjustment does not restore confirmatory status, and every cohort except CPTAC-3 and RECA-EU had been inspected before Round 3.

1. **Level and method.** Holm step-down, two-sided, family-wise level 0.05 within each family. No adjustment across families.
2. **Test for patient-bootstrap contrasts.** p = (1 + #{b: |d*_b - d| >= |d|}) / (B + 1), where d is the point estimate and d*_b a paired patient-bootstrap replicate (the WP6 definition). B = 10,000. Predictions and locked scores stay fixed, so tests are conditional on the saved fits. Censoring weights (Brier, Uno's C, AUC) are re-estimated in every draw. A non-finite replicate is dropped and counted; more than 1% stops the run.
3. **Test for refit contrasts (WP4).** No new refits. The 500 saved draws are used: p = (1 + #{b: |boot_b - apparent| >= |estimate|}) / 501, the null-centred form of the location-shifted interval. The out-of-bag range and apparent values are not tested.
4. **Test for null comparisons (WP1 lists and panels).** The stored plus-one tail probability in the direction the source package defined (upper tail for gene lists, better tail for panels), one-sided, unchanged.
5. **Seeds.** Stream seed = 2026122307 + 7,000,000 + s, so that no WP7 seed equals a package seed, a WP5 permutation seed (2026122306, 2026122307) or a WP6 simulation cohort seed. s: 1 GSE29609, 2 E-MTAB-1980, 3 CPTAC-3, 4 Dartmouth D1, 5 Dartmouth D2, 8 TCGA full cohort, 9 TCGA M0, 10 TCGA DSS, 11 TCGA PFI. Contrasts on the same patients share draws. RNG: R default (Mersenne-Twister, inversion, rejection).
6. **Families.** One family per package, cohort and endpoint, holding every tested contrast, metric and horizon in it, except where the specification defines the family.
   - `external14`: delta C of the 14 Round 3 transfer cells (as specified, across cohorts).
   - `endpoints_full_cohort_os`, `endpoints_m0_os`, `endpoints_dss`, `endpoints_pfi`: every non-suppressed delta C and delta Brier row of the WP3 paired table for that analysis. The curated-OS-time rows are a sensitivity and are outside.
   - `metrics_tcga`: Uno's C and AUC at 1, 3 and 5 years, each arm minus clinical (WP2).
   - `metrics_external_emtab1980`, `metrics_external_cptac3`, `metrics_external_dartmouth`: augmented minus clinical Uno's C and AUC at supported horizons. WP2's external Harrell C rows repeat `external14` and are not tested again.
   - `refit`: the Harrell-corrected, .632 and .632+ estimates, both arms, C and Brier (WP4).
   - `nulls_lists_22`, `nulls_lists_23`: uniform and matched rows of the 22-gene and 23-gene lists (WP1). Excluding-observed and nearest-statistic schemes are outside.
   - `nulls_random_panels`: the six panel summary rows. `nulls_panel_paired`: the three paired panel contrasts, retested here with s = 8.
7. **Outside families.** RECA-EU (its own contrast, p as stored by WP6, not recomputed; it may share patients with GSE40435); Round 3 baseline contrasts (not a family named by the specification, and their baseline predictions were not saved); Round 3 60-draw refit rows (superseded by the 500-draw extension); levels, within-fold and other sensitivities, calibration, cumulative incidence, reordering permutation reference, orientation diagnostics and simulations (descriptive). Gene-level FDR families are counted and left unchanged.
