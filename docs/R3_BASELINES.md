# Established-score and stage/grade baselines

Reviewers may ask whether a model that adds expression to age, sex, stage and grade has been compared with the prognostic scores used for clear cell renal cell carcinoma. This package puts simple stage and grade baselines, and two models built from the components of established scores, on the same patients, folds, endpoint and metrics as the stage-31 benchmark, and asks whether expression adds discrimination over each of them. **No published score is reproduced.** SSIGN, the Leibovich 2003 score and UISS all need tumor size, necrosis or performance status, none of which exists in the repository's TCGA-KIRC files (see the availability table). The two "-like" models are fitted in-fold on the components that do exist, they are not the published point tables, and they must not be described as SSIGN or Leibovich scores.

This is exploratory work added in Round 3, after the benchmark results were known. It adds no selection rule and changes no earlier result. All outputs are for research use only and make no claim about clinical use.

## Summary

- Computable: AJCC stage, grade, pT, pN (with 52% NX), pM (with 28 MX or missing), age, sex. Not computable: tumor size, necrosis and performance status. SSIGN, Leibovich 2003 and UISS were therefore not computed.
- Stage alone gave a pooled Harrell C of 0.7196. Adding grade gave 0.7239, the SSIGN-like components 0.7242, the Leibovich-like components 0.7076, grade alone 0.6178, and the age, sex, stage and grade model 0.7436.
- On those folds, adding ridge-penalized expression (Round 2 reduced pipeline) to the same covariates changed C by +0.0355 [+0.0157, +0.0542] over stage alone, +0.0272 [+0.0089, +0.0468] over stage and grade, +0.0169 [−0.0026, +0.0374] over the SSIGN-like components, +0.0135 [−0.0029, +0.0311] over the Leibovich-like components, and +0.0123 [−0.0030, +0.0294] over the age, sex, stage and grade model (95% patient-bootstrap intervals, conditional on the out-of-fold predictions).
- The 3-year Brier point estimates favor expression for every covariate set, and the intervals for 6 of 6 covariate sets include zero.
- The stage-31 HYDRA arm minus the age, sex, stage and grade model was +0.0047 [−0.0069, +0.0191]. Its apparent advantage over the weaker baselines comes mostly from the clinical covariates it carries, not from its gene.

## Field availability

Searched in `data/metadata/tcga_kirc_clinical.csv` and `data/metadata/tcga_kirc_coldata.csv`. "Columns matching search" in [r3_baselines_availability.csv](../results/tables/r3_baselines_availability.csv) lists every column whose name matched, so an absence is an observation in these files.

| Field | Needed by | Status | Patients with value | Detail (from the local files) |
| --- | --- | --- | --- | --- |
| overall survival time and event | all | available | 517 of 517 | stage-31 endpoint; horizon 1095 days |
| age | clinical_full | available | 517 of 517 | years = days / 365.25 |
| sex | clinical_full | available | 517 of 517 | female=181, male=336 |
| AJCC pathologic stage | stage_only, stage_grade, clinical_full | available | 517 of 517 | Stage I=259, Stage II=54, Stage III=121, Stage IV=83 |
| pathologic T category | leibovich_like, ssign_like | available | 517 of 517 | T1-T4 after dropping a/b/c suffix: T1=265, T2=66, T3=175, T4=11. Sub-stage missing for some patients (T1, T2, T3 without a/b/c) |
| pathologic N status | leibovich_like, ssign_like | partly available | 248 of 517 | Raw: N0=234, N1=14, NX=269. NX means not assessed. It is NOT recoded to N0; the model contrast is N1 versus not N1 (N0 or NX), so 'not N1' mixes assessed and unassessed patients |
| pathologic M status | ssign_like | partly available | 489 of 517 | Raw: M0=411, M1=78, MX=26, missing=2. MX and missing are not recoded to M0; the model contrast is M1 versus not M1 |
| tumor (nuclear/histologic) grade | grade_only, stage_grade, leibovich_like, ssign_like, clinical_full | available | 517 of 517 | G1-G4 as released. Grading system (Fuhrman or ISUP) is not stated. Complete cases only, so GX and missing grade were already excluded from the 517. Collapsed: High grade=278, Low grade=239; three-level: G1-2=239, G3=204, G4=74 |
| tumor size (cm) | SSIGN, Leibovich 2003 | not computable | 0 of 517 | No tumor-size column in the clinical table. The biospecimen table has longest, intermediate and shortest dimension, which describe the sampled portion, not the tumor (patient maximum of longest_dimension: median 1.5, maximum 4 on 487 patients). They are not used. pT is not turned into a size proxy |
| histologic tumor necrosis | SSIGN, Leibovich 2003 | not computable | 0 of 517 | No necrosis field in any local TCGA table |
| ECOG or Karnofsky performance status | UISS | not computable | 0 of 517 | No performance-status field in any local TCGA table |
| sarcomatoid features | (not used by a baseline here) | not computable | 0 of 517 | No such field |

Missing components are reported as such. NX and MX are not recoded to N0 and M0. The N and M model terms are the contrasts N1 versus not N1 and M1 versus not M1, so "not N1" mixes assessed N0 patients with unassessed NX patients. That is a coarsening that the data force, and it is a limitation of the components models, not an imputation of values.

## Published scores that were considered

| Score | Components it needs | Reference as far as verified | Point table verified | Status here |
| --- | --- | --- | --- | --- |
| SSIGN | stage, tumor size, nuclear grade, histologic necrosis | Frank I et al. J Urol 2002;168(6):2395-2400 (journal reference seen in a web search result; PMID not verified) | no | not computable: tumor size and necrosis absent; point table not verified |
| Leibovich 2003 score | pT stage, nodal status, tumor size, nuclear grade, histologic necrosis | Leibovich BC et al. Cancer 2003;97(7):1663-1671, PMID 12655523, DOI 10.1002/cncr.11234 (as shown by a PubMed search result) | no | not computable: tumor size and necrosis absent; point table not verified |
| UISS | stage, grade, ECOG performance status | Not looked up; components listed from general knowledge and unverified | no | not computable: performance status absent; point table not verified |

The Leibovich reference was shown by a PubMed search result. The SSIGN journal reference was shown by a web search result, which also listed its predictors as tumor stage, size, grade and necrosis. No point table was opened, so none is implemented. Even a verified table could not be applied here without size and necrosis, and filling those fields from pT or from the biospecimen dimensions would be a guess.

## Specification

Version `r3-baselines-1`, `r3_spec()` in [r3_baselines_spec.R](../analysis/functions/r3_baselines_spec.R).

- **Cohort, endpoint and folds.** The 517 patients, overall-survival time and event (170 deaths), and the ten repeats of event-stratified five-fold assignment come from the stored stage-31 predictions ([nested_benchmark_predictions.csv](../results/tables/nested_benchmark_predictions.csv)). The run checks that those folds equal `event_stratified_folds` under `set.seed(RESAMPLING$seed + 22 + repeat)` (recorded as `stored_folds_equal_regeneration = TRUE`) and that the stored times and events equal the clinical table. The horizon is 1,095 days.
- **Models, fitted in each training fold only** (`survival::coxph`, Efron ties):

| Model | Terms | Kind |
| --- | --- | --- |
| stage_only | stage | simple baseline |
| grade_only | grade | simple baseline |
| stage_grade | stage + grade | simple baseline |
| leibovich_like | pT + pN + grade3 | fitted components |
| ssign_like | pT + pN + pM + grade3 | fitted components |
| clinical_full | age + sex + stage + grade | existing clinical model (refit) |

  Factor levels are fixed. Grade uses the stage-31 reference ("High grade") so that `clinical_full` reproduces the stored clinical arm. `grade3` is G1–2, G3, G4, since G1 has 13 patients and no death. pT is T1 to T4 with the a/b/c suffix dropped.
- **Layer 1, stored folds.** Each model is fitted on the training patients of each stored fold and scored on its test patients with the stage-31 code (`cox_risk`, Breslow baseline hazard at 1,095 days). The stage-31 strategies are taken from the stored predictions and are not refitted.
- **Layer 2, matched covariates plus expression.** For each model and the same folds, two arms: the covariates alone (`ref_*`, Efron cumulative hazard) and the covariates unpenalized plus ridge-penalized expression (`expr_*`). Expression is the Round 2 reduced pipeline, unchanged: `log2(1 + CPM)` of each sample's own library, genes with at least 10 counts in at least 10% of training rows, the 500 most variable training genes, training mean and sd scaling, 12 penalties from 10 to 0.001, three event-stratified inner folds with seed `2026122201 + 1000 * repeat + fold`, pooled concordance with the larger penalty on ties, and the Round 2 damped-Newton Efron solver with gradient tolerance 1e-8. Gene filtering and scaling are redone inside every inner and final training set. Age enters divided by its training sd and not centered, so the linear predictor matches a model on age in years.
- **Metrics.** As in stage 31: predictions of the five test folds are pooled within a repeat, Harrell C is `survival::concordance(reverse = TRUE)` on the linear predictor, and the 3-year Brier score uses Kaplan–Meier censoring weights with the day-minus-one rule and a 0.01 floor (`score_one`). Repeat scores are averaged with equal weight. Because the pooled linear predictor carries a per-fold constant, a within-fold C averaged over folds is also reported as a sensitivity result (point estimates only).
- **Paired differences and intervals.** Differences are comparator minus reference on the same patients and folds. Intervals are the 2.5th and 97.5th percentiles of 1000 patient bootstrap draws, using the stage-31 construction (patient IDs resampled once, the same sample applied to every arm and repeat, repeat scores averaged) and its seed, `RESAMPLING$seed + 31 = 20260756`. They are conditional on the stored or in-fold predictions and ignore refitting and split variability.
- **Failures.** A training set in which a factor level has no death stops the fold with a named reason (`level_without_death`) and the run, with nothing redrawn or imputed. A level scan of all 1200 training sets (1 final and 3 inner per fold, 6 models) found none. Environmental faults (memory, the intermittent base-R faults described in [R2_REFIT.md](R2_REFIT.md)) are retried on the same fold with the same seeds.
- **Seeds.** Bootstrap `20260756`, inner folds `2026122201` (+ 1000 * repeat + fold), outer folds from the stored stage-31 assignment. No other random number is drawn.

**History.** The level scan (no fit, no metric) preceded any fit. A 20-draw pilot of the full pipeline was then run, and its comparative metrics were seen before the full runs, so the specification is frozen before the full runs and not before every number was seen. Two implementation points were settled from consistency checks against stored predictions and not from the comparative metrics: the grade reference level (the first version did not reproduce the stored linear predictors, because a different reference shifts each fold's linear predictor by a constant and C is pooled) and age handling in layer 2 (centering age moved the pooled C of the clinical model by 0.015, so age is scaled and not centered). The models, folds, penalty grid, metrics, seeds and bootstrap were not changed after the pilot. The retry list of environmental faults was extended once after a run stopped on `'arg' must be NULL or a character vector` in a fold that had succeeded in another run, and both runs were repeated afterwards.

## Results

All values come from `results/tables/r3_baselines_*.csv`. The cohort has 517 patients and 170 deaths. 600 fold fits ran with status `ok` (all of them). The largest ridge gradient was 9.99e-09, inside the 1e-8 limit. The clinical refit reproduces the stored clinical arm exactly (maximum absolute difference in C and in Brier over the ten repeats: 0 and 0), and the layer 2 covariate-only arms reproduce the layer 1 C (0).

### Discrimination and 3-year Brier, mean over ten repeats

Intervals are patient-bootstrap percentile intervals of the repeat mean, conditional on the predictions.

| Arm | Harrell C | C within folds | 3-year Brier |
| --- | --- | --- | --- |
| AJCC stage only | 0.7196 [0.6782, 0.7571] | 0.7274 | 0.1494 [0.1309, 0.1696] |
| Grade only (G1–2 vs G3–4) | 0.6178 [0.5836, 0.6538] | 0.6258 | 0.1713 [0.1534, 0.1891] |
| Stage + grade | 0.7239 [0.6806, 0.7649] | 0.7322 | 0.1467 [0.1282, 0.1670] |
| Leibovich-like components (pT, pN, grade) | 0.7076 [0.6659, 0.7479] | 0.7144 | 0.1582 [0.1391, 0.1775] |
| SSIGN-like components (pT, pN, pM, grade) | 0.7242 [0.6835, 0.7643] | 0.7290 | 0.1521 [0.1330, 0.1721] |
| Clinical model (age, sex, stage, grade) | 0.7436 [0.7056, 0.7791] | 0.7547 | 0.1493 [0.1300, 0.1704] |
| Stage-31 clinical (stored) | 0.7436 [0.7056, 0.7791] | 0.7547 | 0.1493 [0.1300, 0.1704] |
| Stage-31 HYDRA (stored) | 0.7482 [0.7143, 0.7817] | 0.7622 | 0.1483 [0.1289, 0.1684] |
| Stage-31 ridge, eligible genes + clinical (stored) | 0.7692 [0.7334, 0.8025] | 0.7806 | 0.1430 [0.1237, 0.1629] |

### Stage-31 arms minus each baseline (layer 1)

These rows use the stored stage-31 predictions, so the stage-31 arms include age, sex, stage and grade whatever baseline they are compared with. A positive ΔC over a baseline that omits age or sex therefore partly reflects those covariates.

**Stored clinical model minus each baseline**

| Baseline | ΔC | ΔC within folds | Δ Brier |
| --- | --- | --- | --- |
| AJCC stage only | +0.0239 [+0.0058, +0.0415] | +0.0273 | −0.0001 [−0.0070, +0.0068] |
| Grade only (G1–2 vs G3–4) | +0.1258 [+0.0921, +0.1553] | +0.1289 | −0.0220 [−0.0361, −0.0079] |
| Stage + grade | +0.0197 [+0.0025, +0.0390] | +0.0225 | +0.0026 [−0.0035, +0.0088] |
| Leibovich-like components (pT, pN, grade) | +0.0360 [+0.0092, +0.0631] | +0.0402 | −0.0089 [−0.0223, +0.0046] |
| SSIGN-like components (pT, pN, pM, grade) | +0.0194 [−0.0000, +0.0388] | +0.0257 | −0.0029 [−0.0121, +0.0065] |
| Clinical model (age, sex, stage, grade) | +0.0000 [+0.0000, +0.0000] | +0.0000 | +0.0000 [+0.0000, +0.0000] |

**Stored HYDRA arm minus each baseline**

| Baseline | ΔC | ΔC within folds | Δ Brier |
| --- | --- | --- | --- |
| AJCC stage only | +0.0286 [+0.0071, +0.0507] | +0.0348 | −0.0012 [−0.0113, +0.0091] |
| Grade only (G1–2 vs G3–4) | +0.1305 [+0.0968, +0.1625] | +0.1365 | −0.0230 [−0.0378, −0.0073] |
| Stage + grade | +0.0243 [+0.0015, +0.0471] | +0.0301 | +0.0016 [−0.0072, +0.0117] |
| Leibovich-like components (pT, pN, grade) | +0.0407 [+0.0109, +0.0701] | +0.0478 | −0.0100 [−0.0240, +0.0034] |
| SSIGN-like components (pT, pN, pM, grade) | +0.0240 [−0.0004, +0.0483] | +0.0333 | −0.0039 [−0.0149, +0.0067] |
| Clinical model (age, sex, stage, grade) | +0.0047 [−0.0069, +0.0191] | +0.0076 | −0.0010 [−0.0081, +0.0058] |

**Stored ridge arm (eligible genes plus clinical) minus each baseline**

| Baseline | ΔC | ΔC within folds | Δ Brier |
| --- | --- | --- | --- |
| AJCC stage only | +0.0496 [+0.0272, +0.0715] | +0.0532 | −0.0064 [−0.0168, +0.0040] |
| Grade only (G1–2 vs G3–4) | +0.1514 [+0.1183, +0.1829] | +0.1549 | −0.0282 [−0.0440, −0.0122] |
| Stage + grade | +0.0453 [+0.0215, +0.0699] | +0.0484 | −0.0036 [−0.0139, +0.0062] |
| Leibovich-like components (pT, pN, grade) | +0.0616 [+0.0338, +0.0906] | +0.0662 | −0.0152 [−0.0298, −0.0009] |
| SSIGN-like components (pT, pN, pM, grade) | +0.0450 [+0.0211, +0.0698] | +0.0517 | −0.0091 [−0.0205, +0.0020] |
| Clinical model (age, sex, stage, grade) | +0.0257 [+0.0115, +0.0412] | +0.0260 | −0.0062 [−0.0141, +0.0017] |

### Does expression add to each baseline? (layer 2)

Each row compares the same covariates with and without ridge expression, fitted in the same folds, so the difference is attributable to expression and not to other covariates.

| Covariates | C without expression | C with ridge expression | ΔC | Repeats ΔC > 0 | ΔC within folds | Δ Brier |
| --- | --- | --- | --- | --- | --- | --- |
| AJCC stage only | 0.7196 | 0.7551 | +0.0355 [+0.0157, +0.0542] | 10 of 10 | +0.0360 | −0.0072 [−0.0163, +0.0014] |
| Grade only (G1–2 vs G3–4) | 0.6178 | 0.7044 | +0.0866 [+0.0575, +0.1138] | 10 of 10 | +0.0869 | −0.0103 [−0.0224, +0.0011] |
| Stage + grade | 0.7239 | 0.7511 | +0.0272 [+0.0089, +0.0468] | 10 of 10 | +0.0273 | −0.0058 [−0.0147, +0.0026] |
| Leibovich-like components (pT, pN, grade) | 0.7076 | 0.7211 | +0.0135 [−0.0029, +0.0311] | 9 of 10 | +0.0132 | −0.0052 [−0.0134, +0.0022] |
| SSIGN-like components (pT, pN, pM, grade) | 0.7242 | 0.7411 | +0.0169 [−0.0026, +0.0374] | 9 of 10 | +0.0175 | −0.0058 [−0.0149, +0.0025] |
| Clinical model (age, sex, stage, grade) | 0.7436 | 0.7559 | +0.0123 [−0.0030, +0.0294] | 9 of 10 | +0.0212 | −0.0049 [−0.0150, +0.0039] |

The ΔC intervals exclude zero for AJCC stage only, Grade only (G1–2 vs G3–4), Stage + grade and include zero for Leibovich-like components (pT, pN, grade), SSIGN-like components (pT, pN, pM, grade), Clinical model (age, sex, stage, grade). In ridge fits, the largest penalty on the grid (10) was chosen in 64 of 300 fold fits (clinical_full 7, grade_only 6, leibovich_like 15, ssign_like 10, stage_grade 11, stage_only 15 of 50 each), so the grid may have bound at the strong-shrinkage end.

### Reading

- Stage is the strongest single simple baseline (C 0.7196) and grade alone is much weaker (0.6178). The SSIGN-like components gave 0.7242 and the Leibovich-like components 0.7076, against 0.7239 for stage plus grade, so the component models did not beat stage plus grade here. Baseline-to-baseline differences have no interval in these tables; the stage-31 clinical rows show how far age and sex move the comparison.
- The added C from expression is largest over the weakest baselines (grade only, then stage only) and smaller over stage plus grade and the component models. For the models that carry stage and grade, the interval includes zero for Leibovich-like components (pT, pN, grade), SSIGN-like components (pT, pN, pM, grade), Clinical model (age, sex, stage, grade). Brier point estimates favor expression for every covariate set, with intervals that include zero for 6 of 6 covariate sets.
- The stage-31 ridge arm differs from the layer 2 arm (DESeq2-normalized reproducible-gene set versus a 500-gene variance filter), so their increments over the clinical model, +0.0257 [+0.0115, +0.0412] and +0.0123 [−0.0030, +0.0294], estimate different things and are not replications of each other.
- Within-fold C changes the clinical-model increment from +0.0123 to +0.0212, which shows how much the pooled convention can matter for small differences. Pooled C remains the primary metric because it is the stage-31 convention.

## Limitations

- **Not the published scores.** Tumor size, necrosis and performance status are absent, so SSIGN, Leibovich 2003 and UISS were not computed. The "-like" models use fewer components and fitted coefficients, so their performance says nothing about the published scores. Leibovich 2003 was derived for localized disease and the cohort includes 78 patients with M1 disease and 269 unassessed nodes.
- **Coarse N and M terms.** N1 has 14 patients and M1 78. NX (269) and MX or missing (28) are grouped with the negative category, which is a coarsening and not a finding of negative status.
- **One cohort, one assay, one pipeline.** TCGA-KIRC only, with historical staging editions mixed and a grade system that is not stated. Layer 2 uses the Round 2 reduced expression pipeline, not HYDRA and not the stage-31 ridge arm.
- **Intervals are conditional.** They resample patients and hold the stored or in-fold predictions fixed. They omit fold-assignment, refitting and tuning variability, and the ten repeats reuse the same patients. They are not calibrated confidence intervals and the work is not a hypothesis test.
- **Pooled C convention.** Pooling linear predictors across folds is the stage-31 convention and depends on per-fold constants. The within-fold sensitivity column is descriptive.
- **Brier score** assumes independent censoring and rests on 10 repeats of about 34 deaths per test fold; absolute 3-year risk is not calibrated or assessed for utility here.
- **Different baseline hazard estimators.** Layer 1 uses the stage-31 Breslow estimate and layer 2 the Round 2 Efron cumulative hazard. Layer 2 compares arms from the same estimator.
- No clinical utility is evaluated or implied.

## Reproduce

Run from the repository root with R 4.6.1 and the project library. The commands below were run with `LC_ALL=C`, `R_NSIZE=5000000` and `R_VSIZE=500M`.

```
LC_ALL=C Rscript analysis/tests/test_r3_baselines.R
LC_ALL=C Rscript analysis/r3_baselines.R --check-levels-only --output-dir tmp/r3-baselines/scan
LC_ALL=C R_NSIZE=5000000 R_VSIZE=500M Rscript analysis/r3_baselines.R --workers 2
```

The full run writes `results/tables/r3_baselines_availability.csv`, `_models.csv`, `_published_scores.csv`, `_repeat_metrics.csv`, `_summary.csv`, `_paired.csv`, `_fold_audit.csv`, `_consistency.csv` and `_provenance.csv`. Options: `--workers N` (any value gives identical tables), `--output-dir DIR` (required for pilots), `--bootstrap-draws N`, `--skip-expression` (layer 1 only) and `--check-levels-only`. Tables hold no patient identifiers or patient-level values.

**Determinism.** The same command was run twice, the second time with `--output-dir tmp/r3-baselines/rerun`, and every table was compared byte for byte.

| Table | MD5 (run 1 and run 2, identical) |
| --- | --- |
| `r3_baselines_availability.csv` | `e7cc1bf79accb89fa84a957bb2c29555` |
| `r3_baselines_consistency.csv` | `57a9de561193ed9efe24374e07662ff5` |
| `r3_baselines_fold_audit.csv` | `47231c5ea1ed2577379297ac2c7c2bec` |
| `r3_baselines_models.csv` | `7a53422633c398fe45954f772ad7f48e` |
| `r3_baselines_paired.csv` | `2a7bde547d1990de9ce1f1da92746088` |
| `r3_baselines_provenance.csv` | `9b533363a27d80da24d0adb678ab9886` |
| `r3_baselines_published_scores.csv` | `78e5890f9ab9ec0a2ecc54c20af5655b` |
| `r3_baselines_repeat_metrics.csv` | `7cc1b40464ad3488e255719b83e899b1` |
| `r3_baselines_summary.csv` | `2f0af748ac8d0862180a055674a3bd0a` |

Run 1 took 796 s and run 2 took 671 s with two workers (expression-layer fold time summed over workers: 1,133 s and 851 s) on a shared machine, and neither logged a retry or a failed fold. An earlier four-worker pilot with 20 bootstrap draws produced byte-identical `r3_baselines_repeat_metrics.csv` and `r3_baselines_fold_audit.csv`, so the worker count does not change the point estimates.

## Integration snippet for `run_pipeline.ps1` (applied as `-R3Baselines`)

```powershell
# param block
[switch]$R3Baselines,

# after the R2Transfer block
if ($R3Baselines) {
  $steps += @("analysis/tests/test_r3_baselines.R", "analysis/r3_baselines.R")
}

# cached/resume guard: add -R3Baselines to the combinations that -R2Cached rejects
```

Add `R3Baselines=$R3Baselines` to the command-log line. The entry script defaults to one worker, which runs the same computation serially. The applied route runs `analysis/tests/test_r3_baselines.R` and then `analysis/r3_baselines.R --workers 2` (any worker count gives identical tables) with `LC_ALL=C`, single-threaded BLAS and the larger initial R heap, adds the switch to the command-log line, and `-R2Cached` rejects it.

## Manuscript wording (proposed)

> We compared the models with simple baselines on the same 517 patients, folds and endpoint. Stage alone gave a pooled Harrell C of 0.720, stage plus grade 0.724, and age, sex, stage and grade 0.744. Established prognostic scores that require tumor size, necrosis or performance status (SSIGN, the Leibovich score, UISS) could not be computed because these fields are absent from the TCGA-KIRC data used here. As a substitute we fitted models on the components that exist (pT, pN, pM and grade) within each training fold. They are not the published scores. Adding ridge-penalized expression to the same covariates changed Harrell C by +0.035 over stage alone ([+0.016, +0.054]), +0.027 over stage and grade ([+0.009, +0.047]) and +0.012 over age, sex, stage and grade ([−0.003, +0.029]); the intervals are patient-bootstrap percentile intervals conditional on the out-of-fold predictions and do not include refitting variability. Three-year Brier differences were small and their intervals included zero for 6 of 6 covariate sets. This analysis is exploratory, was added after the primary results, and is for research use only.

