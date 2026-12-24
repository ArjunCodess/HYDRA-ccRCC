# Round 4 WP6 (`external`): external evidence, precision and orientation

Research use only. Nothing here is a clinical claim. Every analysis in this document is exploratory: Round 3 results, including all 14 transfer cells, had been read before any of it was run. The original prediction criterion and its failure are unchanged.

Code is in `analysis/r4/external/`, tests in `analysis/tests/r4_external.R`, aggregate tables in `results/tables/r4_external_*.csv`, figures in `results/figures/r4_external_*`. Patient-level files stay in `tmp/r4/external/`.

```
python -I analysis/r4/external/download_recaeu.py    # network; once
Rscript analysis/r4/external/test.R
Rscript analysis/r4/external/run.R                   # all offline steps, then provenance
python -I analysis/r4/external/search.py             # network; dated accession log
```

`run.R` needs `tmp/r2-transfer/locked_model.rds`, the Round 3 inputs under `tmp/r3-external/` and the processed repository inputs.

## 1. Parameters fixed for this package (dated 2026-12-23)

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

## 2. Reconciliation of the 14 Round 3 cells

All 14 cells were rebuilt from the raw inputs with a cold input cache.

| Check | Result |
| --- | --- |
| Point estimates equal to Round 3 (3 metrics x 14 cells) | 42 of 42; largest absolute difference 0 |
| Percentile intervals equal | 42 of 42 |
| Second implementation (event-row weight matrices) | 42 of 42 estimates and intervals |
| Score files byte-identical (MD5) | 14 of 14 |

Delta C (augmented minus clinical):

| Cell | n / deaths | Delta C (95% interval) |
| --- | --- | --- |
| GSE29609 as deposited, H0 | 39 / 17 | -0.167 (-0.271, -0.079) |
| GSE29609 sign-reversed, H0 | 39 / 17 | +0.055 (-0.032, +0.141) |
| GSE29609 as deposited, H1 | 39 / 17 | -0.096 (-0.170, -0.024) |
| GSE29609 sign-reversed, H1 | 39 / 17 | +0.036 (-0.044, +0.112) |
| GSE29609 as deposited, H2 | 39 / 17 | -0.111 (-0.186, -0.036) |
| GSE29609 sign-reversed, H2 | 39 / 17 | +0.044 (-0.031, +0.117) |
| E-MTAB-1980, H0 | 99 / 23 | +0.035 (-0.006, +0.077) |
| E-MTAB-1980, H1 | 99 / 23 | +0.036 (-0.010, +0.083) |
| E-MTAB-1980, H2 | 99 / 23 | +0.038 (-0.008, +0.087) |
| CPTAC-3, H0 | 171 / 30 | +0.048 (+0.006, +0.089) |
| CPTAC-3, H1 | 171 / 30 | +0.048 (+0.004, +0.092) |
| CPTAC-3, H2 | 171 / 30 | +0.048 (+0.012, +0.087) |
| Dartmouth, D1 | 111 / 43 | +0.055 (-0.015, +0.132) |
| Dartmouth, D2 | 102 / 39 | +0.032 (-0.018, +0.083) |

These intervals are unadjusted. Holm adjustment over the 14 contrasts belongs to WP7.

Tables: `r4_external_reconciliation.csv`, `r4_external_reconciliation_summary.csv`. Figure: `r4_external_forest.png`.

## 3. GSE29609 under both orientations

The deposited values are log ratios against a pooled tumour reference, and Round 3 left their sign unresolved. Both readings are reported side by side. **No orientation is chosen here, and survival performance plays no part in any orientation decision.** A sign reversal also does not repair the second problem: ratios against a pooled reference are not abundance ranks.

The deposited-orientation results of stages 13, 24 and 46 reproduced before anything new was computed (`r4_external_gse29609_reproduction_checks.csv`).

Direction agreement with the TCGA log hazard ratio (genes with the same direction / genes present):

| Gene set, model | As deposited | Sign-reversed |
| --- | --- | --- |
| 23 candidates, unadjusted | 5/21 | 16/21 |
| 23 candidates, age and grade | 9/21 | 12/21 |
| 23 candidates, age, grade and T | 9/21 | 12/21 |
| Funnel: complete rule | 4/20 | 16/20 |
| Funnel: survival only | 3/19 | 16/19 |
| Funnel: differential expression only | 5/16 | 11/16 |
| Funnel: leave out GSE53757 | 3/21 | 18/21 |
| Funnel: leave out GSE40435 | 5/20 | 15/20 |
| Funnel: expression-matched control | 9/21 | 12/21 |

Among the 23 candidates, unadjusted: nominally significant in the same direction 0 (deposited) and 4 (reversed), opposite 4 and 0; after BH correction, same 0 and 2, opposite 2 and 0. For comparison, E-MTAB-1980, which the sign question does not affect, gives 21/22.

The complete rule minus survival-only difference in agreement rate is +0.042 (-0.194, +0.270) as deposited and -0.042 (-0.270, +0.194) reversed. The interval covers zero either way. The other funnel differences are descriptive and have no interval.

P values and standard errors do not change under reversal; signs, and therefore cross-cohort heterogeneity, do (`r4_external_gse29609_heterogeneity.csv`).

Tables: `r4_external_gse29609_{genes,direction_counts,funnel_comparisons,heterogeneity,reproduction_checks}.csv`.

## 4. CPTAC-3 precision

171 patients, 30 deaths, 3,044 comparable pairs. Intervals are conditional on the locked TCGA fit.

| Quantity | Estimate | SE | 95% percentile interval |
| --- | --- | --- | --- |
| Clinical C | 0.690 | 0.058 | 0.573 to 0.803 |
| Augmented C | 0.738 | 0.057 | 0.622 to 0.848 |
| Delta C | 0.048 | 0.021 | 0.0065 to 0.0894 |

For delta C the basic (0.0071, 0.0901), normal (0.0066, 0.0900) and BCa (0.0082, 0.0918) intervals agree closely. The Monte Carlo standard error of each percentile endpoint is below 0.0005, and 1.2% of draws are at or below zero. The Round 3 interval from 1,000 draws (0.0064, 0.0886) reproduces.

The interval is wide relative to the estimate: its width, 0.083, is 1.7 times the point estimate.

Tables: `r4_external_cptac3_precision.csv`, `r4_external_cptac3_inputs.csv`.

## 5. Scenario-based simulation

This is a design analysis under stated assumptions: how precise would the CPTAC-3 comparison be if the true gain took a given value. It is **not** a power statement about the observed estimate, and the observed 0.048 was not used to choose or weight a scenario.

For each scenario and size, 2,000 cohorts were simulated, each with a percentile interval from 1,000 paired draws. The assumptions are in `r4_external_simulation_assumptions.csv` and section 1.

**Probability that the 95% interval excludes zero** (Monte Carlo SE at most 0.012):

| True delta C | 171 (30 deaths expected) | 342 | 684 | 1,368 |
| --- | --- | --- | --- | --- |
| 0 | 0.051 | 0.053 | 0.051 | 0.051 |
| 0.01 | 0.061 | 0.088 | 0.121 | 0.232 |
| 0.025 | 0.158 | 0.319 | 0.561 | 0.854 |
| 0.05 | 0.514 | 0.826 | 0.981 | 1.000 |

**Coverage of the true delta C** (nominal 0.95; Monte Carlo SE about 0.005):

| True delta C | 171 | 342 | 684 | 1,368 |
| --- | --- | --- | --- | --- |
| 0 | 0.950 | 0.947 | 0.950 | 0.949 |
| 0.01 | 0.952 | 0.950 | 0.951 | 0.948 |
| 0.025 | 0.939 | 0.950 | 0.952 | 0.955 |
| 0.05 | 0.950 | 0.943 | 0.939 | 0.949 |

**Null behaviour.** At a true difference of 0 the interval excludes zero in 5.1% to 5.3% of cohorts across the four sizes, close to the nominal 5%. These rejections split into both directions: 1.9% to 2.8% of cohorts give an interval wholly above zero. "Null" here means equal population discrimination of two correlated scores (the added component has a small non-zero hazard effect, beta 0.156, that offsets the loss from adding it), not a zero coefficient for expression.

**Reading.** In a cohort of CPTAC-3's size and event rate, a true gain of 0.01 or 0.025 would usually give an interval covering zero, and a gain of 0.05 would be detected about half the time. An interval covering zero in a cohort this small is therefore weak evidence against a modest gain.

**Calibration check.** On a second population of 1,000,000, independent of the calibration draws, the achieved delta C was 0.0007, 0.0105, 0.0253 and 0.0503 for the four targets, and clinical C 0.687 to 0.688 against the target 0.690. Ten further populations (a scratch check, not a tracked table) indicated that this is Monte Carlo variation between populations (SD about 0.001). Coverage evaluated at the independent truth instead of the nominal one is in `r4_external_simulation_power.csv` and differs by at most 0.004.

Tables: `r4_external_simulation_{power,calibration,assumptions}.csv`. Figure: `r4_external_simulation.png`.

## 6. Extended accession search and the one qualifying cohort

`r4_external_search_log.csv` holds 442 rows, each with a source, a decision and a reason. It carries the 69 Round 3 rows forward unedited and adds:

| Source | Screened | Outcome |
| --- | --- | --- |
| GEO | 1,221 search hits; 142 renal expression series with 40 or more samples; 108 not in the Round 3 log | none qualifies. Only GSE10927 (adrenocortical) and GSE167573 (TFE3-translocation RCC) have survival fields |
| ArrayExpress (BioStudies) | 863 hits; 240 non-GEO-mirror records not in the Round 3 log | none qualifies. E-MTAB-10592 (metastatic, treated, no grade or T, ambiguous event coding) and E-MTAB-3218 (nivolumab trial biopsies, no age, grade or T) come closest |
| GDC | 16 projects with primary site Kidney | only TCGA and CPTAC-3 are adult ccRCC cohorts of usable size, both already used |
| ICGC 25K open object store | RECA-EU, RECA-CN | **RECA-EU qualifies**; RECA-CN has no expression data |
| Published cohorts and EGA | JAVELIN Renal 101, CheckMate 009/010, a Chinese proteogenomic cohort, three EGA studies | progression-free survival only, no grade or T, no mRNA deposit, or controlled access |
| cBioPortal | portal API unavailable on 2026-12-23 | fallback to the public datahub repository: 507 study folders, 17 kidney, none new. Portal-only studies are not covered, and 21 Round 3 cBioPortal rows could not be re-verified |

Rows that could not be re-verified carry `verified_round4 = no` (the cBioPortal rows, the composite GDC+PDC row and the retired ICGC DCC row).

### 6.1 RECA-EU: one evaluation under a frozen contract

The plan expected no further untouched qualifying cohort. One was found: ICGC RECA-EU (CAGEKID). Round 3 had rejected it only because the retired DCC API did not respond; the data are in the open ICGC 25K object store.

The mapping, endpoint, analysis, one sensitivity and suppression rule were frozen in [`analysis/r4/external/recaeu_contract.md`](../analysis/r4/external/recaeu_contract.md) at 2026-12-23T03:06:14Z, before any vital status, survival time or follow-up value was read (SHA-256 `95a9c0cdb7abfba34fc237d41740b7cc56882930a013c4e7feac1ac51c6bd4bf`, LF line endings; `recaeu.R` stops if it changes). The contract lists what had been seen before the freeze. No model was refitted, recalibrated or re-centred.

Flow: 91 donors with tumour RNA-seq; 15,962 of 16,180 universe genes and 197 of 200 panel genes; 90 scored (one without grade); 29 deaths; median follow-up 1,932 days; no patient identifier shared with TCGA.

| Analysis | Clinical C | Augmented C | Delta C (95% interval) | p |
| --- | --- | --- | --- | --- |
| Primary (specimen pathologic T) | 0.685 (0.586, 0.780) | 0.700 (0.608, 0.787) | +0.014 (-0.044, +0.079) | 0.65 |
| Sensitivity (donor-level stage T) | 0.700 (0.595, 0.798) | 0.707 (0.612, 0.796) | +0.008 (-0.054, +0.077) | 0.83 |

The direction agrees with CPTAC-3, E-MTAB-1980 and Dartmouth, the estimate is smaller, and the interval includes zero and also the CPTAC-3 estimate. This is neither confirmation nor refutation of a gain. It is **one separate contrast**: it is not added to the 14 Round 3 cells or to their Holm family, and WP7 should list it on its own if it inventories it.

Tables: `r4_external_recaeu_{flow,metrics}.csv`.

## 7. Verification

- `Rscript analysis/r4/external/test.R` passes. The fixtures are synthetic: pair counting against `survival::concordance`, bootstrap weights against `sample.int`, exact reproduction of the Round 2/3 interval function, the four interval methods, the score, censoring and calibration model, seed uniqueness, orientation reversal, direction counts and the RECA-EU mapping rules.
- **Cold-cache determinism.** A second pass with the input cache, score files, calibration and all 560 simulation checkpoints removed or set aside gave byte-identical copies of the 14 result tables and 2 figures, and identical cohort results in all 560 blocks. All 57 input hashes in `r4_external_provenance.csv` matched the files on disk.
- The tests were run twice in fresh R processes with identical output, and pass in the isolated, data-free workspace of `Rscript environment/r4/run_r_tests.R`.
- The accession search is a network step, repeated during development on 2026-12-23. Between repeats the log differed only where the script had been changed.
- Failures and interruptions:
  - the first RECA-EU download ended without output; the rerun succeeded;
  - a T3 server restart stopped the simulation and the GEO screen; the simulation resumed from 76 finished blocks, and no runtime retry was needed inside a simulated cohort;
  - the first cold-cache rerun failed in the simulation calibration with `INTEGER() can only be applied to a 'integer', not a 'expression'` after the same seeded calibration had passed once. This is the transient R fault seen on this machine in Round 3. `run.R` now retries a failed step up to three times, records the count in `r4_external_runtime.csv` and sets the larger initial R heap used in Round 3;
  - in the completed cold rerun the figures step failed once (`ggplot2.rdb is corrupt`) and passed on the automatic retry;
  - early versions of the search silently dropped the two ICGC rows (RECA-EU and RECA-CN): the store answered in JSON and the XML parser matched nothing. The script now requests XML and stops if the listing is empty. The RECA-EU download was not affected.
- Input hashes, software versions and seeds: `r4_external_provenance.csv`. Elapsed time and execution notes: `r4_external_runtime.csv`.

### Integration (for WP10; `run_pipeline.ps1` is not edited by this package)

```powershell
# param(...): add
  [switch]$R4External,

# after the if ($R3External) block
if ($R4External) {
  # download_recaeu.py is a network step. search.py is a dated snapshot and is not part of this route.
  $steps += @(
    "analysis/r4/external/download_recaeu.py",
    "analysis/r4/external/test.R",
    "analysis/r4/external/run.R"
  )
}

# in the -R2Cached rejection: add -or $R4External and name -R4External in the message

# beside the other preconditions
if ($R4External -and -not $R2Transfer -and -not (Test-Path -LiteralPath "tmp/r2-transfer/locked_model.rds")) {
  throw "-R4External needs tmp/r2-transfer/locked_model.rds. Run with -R2Transfer first or in the same command."
}
if ($R4External -and -not $R3External -and -not (Test-Path -LiteralPath "tmp/r3-external/cptac3/counts_unstranded.tsv.gz")) {
  throw "-R4External needs the Round 3 inputs in tmp/r3-external/. Run with -R3External first or in the same command."
}

# in Invoke-RStep: give these steps the C locale and single-threaded BLAS
  if ($Step -like "analysis/*r3_*" -or $Step -like "analysis/r4/external/*") {

# in the step loop, before the final else
  } elseif ($step -like "analysis/r4/external/*.py") {
    Invoke-PythonStep -Step $step -Isolated

# in the command-log string: add R4External=$R4External
```

A full run takes about an hour with two workers, almost all of it in the simulation.

## 8. Limits

- Every result here is exploratory and conditional on the locked TCGA fit. Model-fitting uncertainty is in none of the intervals and none of the simulations.
- The simulation is only as good as its assumptions: proportional hazards, a Weibull baseline, a log hazard linear in the two score components, censoring independent of the scores, and a score distribution resampled from 171 patients. It does not describe cohorts with a different case mix, event fraction or follow-up.
- RECA-EU has 29 deaths in 90 patients, so its interval for delta C is wide. It cannot separate no gain from a gain of the size seen in CPTAC-3.
- RECA-EU may share patients with GSE40435 (both IARC), which entered the repository only as a tumour-versus-normal direction filter. Genotype-level identity cannot be checked with open data.
- RECA-EU expression is GRCh37 TopHat2 and htseq exon counts; TCGA is GRCh38 STAR. The difference is not harmonized.
- The accession search is a dated snapshot. It screens metadata and field names, so a cohort whose survival data exist only in an unlinked supplement can be missed. cBioPortal was unavailable on the search date.
