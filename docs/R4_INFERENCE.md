# Round 4 WP7: multiplicity and inference audit

Research use only. Exploratory and retrospective: every estimate and interval audited here had been read before any p-value was computed. A Holm adjustment does not restore confirmatory status and does not change the failed original criterion. All cohorts except CPTAC-3 and RECA-EU had been inspected before Round 3; those two have been inspected since.

## Answer

- 242 contrasts sit in 15 Holm families. 68 have raw p < 0.05; 23 stay below 0.05 after adjustment within their family.
- Of the 14 external transfer contrasts, 6 are nominally significant and 1 survives: GSE29609 **as deposited**, H0, where the locked score is worse than the clinical model (delta C -0.167, raw p 0.0014, Holm 0.020). That cohort's sign orientation is unresolved.
- The pre-registered CPTAC-3 primary contrast (delta C +0.048) has raw p 0.022 and Holm p 0.22.
- RECA-EU, its own contrast: delta C +0.014, p 0.65.
- What survives is mostly the eligible ridge model on saved TCGA folds. Its refit counterpart does not (Harrell-corrected raw p 0.046, Holm 0.55).
- 84 Round 3 baseline contrasts have intervals but no test; 36 of those intervals exclude zero.

## 1. Parameters fixed before any result

Also in [amendment.md](../analysis/r4/inference/amendment.md), to be appended to [R4_SPEC.md](R4_SPEC.md) by its owner.

### Amendment 2026-12-24: WP7 `inference` open parameters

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

## 2. Inventory

`r4_inference_inventory.csv` has 1,133 entries. Each has a p-value or a stated reason for none.

| Kind | Entries | Meaning |
| --- | --- | --- |
| contrast | 326 | 242 in a family, 84 Round 3 baseline contrasts without a test |
| level | 294 | one model's C, Brier, Uno's C or AUC; no null value |
| descriptive | 416 | sensitivities, calibration, incidence, reordering, simulation, stability, orientation |
| unavailable | 58 | suppressed by the source package, with its reason |
| superseded | 20 | Round 3 60-draw refit rows |
| duplicate | 19 | a contrast already tested under another source |

`r4_inference_coverage.csv` gives a decision for each of the 105 `r3_*` and `r4_*` result tables; `run.R` stops if a table has none. Calibration curves are one entry per curve. Refit prefix tables, per-repeat, per-fold and per-draw tables, flows and audits contribute no entry, for the reason recorded in that file.

Gene-level FDR families are unchanged and are only counted, in `r4_inference_fdr_families.csv`, by the adjusted column stored in each table. For example: TCGA all-gene survival, 12,630 of 32,192 below 0.05; E-MTAB-1980 shortlist, 13 of 22; GSE29609 shortlist, 2 of 21.

## 3. Raw and adjusted results by family

Source: `r4_inference_summary.csv`; per contrast: `r4_inference_tests.csv` (recomputed tests) and the inventory (all).

| Family | Contrasts | Raw p < 0.05 | Holm < 0.05 | Source interval excludes 0 |
| --- | --- | --- | --- | --- |
| external14 | 14 | 6 | 1 | 6 |
| endpoints_full_cohort_os | 12 | 5 | 3 | 5 |
| endpoints_m0_os | 32 | 7 | 3 | 7 |
| endpoints_dss | 12 | 8 | 4 | 9 |
| endpoints_pfi | 12 | 5 | 3 | 5 |
| metrics_tcga | 30 | 9 | 2 | 9 |
| metrics_external_cptac3 | 12 | 2 | 0 | 1 |
| metrics_external_dartmouth | 12 | 3 | 0 | 5 |
| metrics_external_emtab1980 | 12 | 0 | 0 | 5 |
| refit | 12 | 1 | 0 | 4 |
| nulls_lists_22 | 36 | 9 | 3 | not applicable |
| nulls_lists_23 | 36 | 9 | 2 | not applicable |
| nulls_random_panels | 6 | 2 | 0 | not applicable |
| nulls_panel_paired | 3 | 2 | 2 | 2 |
| recaeu_single | 1 | 0 | 0 | 0 |
| **All** | **242** | **68** | **23** | **58** |

**External transfer cells (delta C, augmented minus clinical).**

| Cell | Delta C | Raw p | Holm p |
| --- | --- | --- | --- |
| GSE29609, deposited, H0 | -0.167 | 0.0014 | 0.020 |
| GSE29609, sign-reversed, H0 | +0.055 | 0.226 | 0.902 |
| E-MTAB-1980, deposited, H0 | +0.035 | 0.087 | 0.694 |
| GSE29609, deposited, H1 | -0.096 | 0.014 | 0.158 |
| GSE29609, sign-reversed, H1 | +0.036 | 0.356 | 0.902 |
| E-MTAB-1980, deposited, H1 | +0.036 | 0.112 | 0.694 |
| GSE29609, deposited, H2 | -0.111 | 0.007 | 0.091 |
| GSE29609, sign-reversed, H2 | +0.044 | 0.229 | 0.902 |
| E-MTAB-1980, deposited, H2 | +0.038 | 0.099 | 0.694 |
| CPTAC-3, deposited, H0 | +0.048 | 0.022 | 0.220 |
| CPTAC-3, deposited, H1 | +0.048 | 0.031 | 0.281 |
| CPTAC-3, deposited, H2 | +0.048 | 0.013 | 0.151 |
| Dartmouth, deposited, H0, D1 | +0.055 | 0.136 | 0.694 |
| Dartmouth, deposited, H0, D2 | +0.032 | 0.236 | 0.902 |

**The other survivors.**

- *Ridge against the other models, OS, saved folds.* Full cohort: ridge above clinical, richer and HYDRA. M0: ridge above clinical (OS-trained) and above HYDRA (OS-trained and refitted). The M0 refitted ridge against refitted clinical does not survive (raw 0.0020, Holm 0.058).
- *DSS.* OS-trained ridge above clinical, richer and HYDRA; refitted HYDRA above refitted richer. There is no DSS ridge refit.
- *PFI.* Refit above OS-trained for clinical, richer and HYDRA.
- *TCGA horizon metrics.* Ridge at 5 years, Uno's C and AUC. Its 1- and 3-year differences do not survive.
- *Gene lists.* E-MTAB-1980 support against uniform lists (3 rows of the 22-gene list, 2 of the 23-gene list). No matched-list comparison is even nominally significant.
- *Panel bootstrap.* Eligible and all-QC ridge above clinical. The first repeats the full-cohort contrast above.

## 4. Headline claims that depend on unadjusted evidence

Source: `r4_inference_claims.csv`, which lists the inventory IDs behind each row.

| Claim | Verdict |
| --- | --- |
| Locked score adds discrimination in CPTAC-3 | unadjusted only (0.022, Holm 0.22) |
| Refit: ridge gains Harrell C over clinical (paper abstract) | unadjusted only for Harrell-corrected (0.046); .632 and .632+ are not below 0.05 (0.062, 0.072) |
| Expression adds to stage alone and to stage plus grade | unadjusted intervals only; not tested |
| Stored ridge exceeds Leibovich-like and SSIGN-like components | unadjusted intervals only; not tested |
| M0: refitted ridge beats clinical | unadjusted only (0.0020, Holm 0.058) |
| Matched-control gene adds small TCGA Uno C and AUC gains | unadjusted only |
| Dartmouth 3-year Uno C and AUC gains | unadjusted only |
| Eligible ridge panel beats random panels on Brier and within-fold C | unadjusted only (0.0099, Holm 0.059) |
| GSE29609 as deposited: locked score worse than clinical | H0 survives; H1 and H2 do not |
| Ridge beats clinical on the stored folds | survives (retrospective, previously inspected cohort, fits held fixed) |
| TCGA ridge above clinical at 1, 3 and 5 years | only the 5-year contrasts survive |
| 22-gene list beats uniform lists in E-MTAB-1980 | 3 of 6 survive |

Null readings do not depend on adjustment: HYDRA's refit gain, E-MTAB-1980 and Dartmouth transfer, GSE29609 sign-reversed, RECA-EU, matched gene lists and the primary random-panel comparison are not nominally significant.

The paper's GSE29609 reading (reversing the sign turns disagreement into agreement) rests on direction counts, which carry no test here.

## 5. Where interval and p-value disagree

12 bootstrap contrasts have a percentile interval that excludes zero and a null-centred p at or above 0.05, or the reverse: 3 refit, 8 external horizon metrics and 1 DSS. The two are different procedures: the test reflects the replicate distribution around zero, so a skewed distribution separates them. The refit ridge estimate, for instance, is +0.038 with an interval of +0.010 to +0.081, much longer above than below. The amendment fixed the null-centred test; no percentile-inversion p-value was computed. Treat these contrasts as borderline, whichever procedure is read.

## 6. Checks

- All 163 recomputed point estimates agree with their source tables. The 14 Round 3 values are exact at the stored 10 significant digits; the largest difference anywhere is 3e-11. Score files match the Round 3 MD5 values.
- No replicate was non-finite.
- Two full runs gave byte-identical tables (the runtime table is excluded from that comparison).
- `Rscript analysis/r4/inference/test.R` passes, also in the data-free workspace of `environment/r4/run_r_tests.R`. It covers Holm against `p.adjust` and a hand-written step-down, the null centring and its rejection rate, weighted C and Brier against direct computation, seeds, and the committed tables.
- `python verify.py` passes.

## 7. Limitations

- Retrospective. Families were defined after the estimates and intervals were known.
- Adjustment is within family only. Across 15 families, several reporting rounds and earlier choices, the error rate is not controlled.
- Tests hold fitted models, selected genes and folds fixed (refit contrasts excepted). They say nothing about refitting variability and are optimistic for cross-validated contrasts.
- Families differ in size (1 to 36), so the same raw p can survive in one and not in another. The arms and variants inside a family are highly correlated, which makes Holm conservative.
- Refit p-values use 500 draws (smallest possible 0.002) and share the calibration limits of the location-shifted interval.
- Gene-list and panel p-values are one-sided plus-one tail shares over random lists or panels. They treat correlated genes and shared patients as the source packages did.
- Round 3 baseline contrasts are untested because the specification names no family for them and their baseline predictions were not saved.

## 8. Reproduce and integrate

```powershell
$env:LC_ALL = 'C'
Rscript analysis/r4/inference/test.R
Rscript analysis/r4/inference/run.R      # about 100 s, one process
```

`run.R` needs the Round 3 inputs and score files (`tmp/r3-external/`), the WP1 all-QC checkpoints (`tmp/r4/nulls/panels/`) and the WP3 fold checkpoints (`tmp/r4/endpoints/main/`). Run it after every other package and after any change to their tables.

Snippet for `run_pipeline.ps1` (owned by WP10, not applied here):

```powershell
# param block
  [switch]$R4Inference,

# after every other R3 and R4 step block, so that their tables and checkpoints exist first
if ($R4Inference) {
  $steps += @("analysis/r4/inference/test.R", "analysis/r4/inference/run.R")
}

# with the other preconditions
if ($R4Inference) {
  foreach ($need in "tmp/r3-external/scores/CPTAC_3_as_deposited_H0_scores.csv",
                    "tmp/r4/endpoints/main/prepared.rds", "tmp/r4/nulls/panels/allqc_r01_f1.rds") {
    if (-not (Test-Path -LiteralPath $need)) { throw "-R4Inference needs $need. Run the package that creates it first." }
  }
}

# in Invoke-RStep
  if ($Step -like "analysis/r4/inference/*") {
    $r3Env["LC_ALL"] = "C"; $r3Env["OMP_NUM_THREADS"] = "1"; $r3Env["OPENBLAS_NUM_THREADS"] = "1"
  }

# add -or $R4Inference to the -R2Cached rejection and its message, and R4Inference=$R4Inference to the command log
```

The test reads the committed tables, so run it after `run.R` when the source tables have changed.

## Files

Code: `analysis/r4/inference/` (`run.R`, `inventory.R`, `functions.R`, `test.R`, `amendment.md`) and `analysis/tests/r4_inference.R`. Tables: `results/tables/r4_inference_{inventory,tests,summary,claims,coverage,fdr_families,provenance,runtime}.csv`. Input and code hashes, software and seeds are in `provenance`.
