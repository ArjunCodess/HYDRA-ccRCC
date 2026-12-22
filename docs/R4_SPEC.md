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
