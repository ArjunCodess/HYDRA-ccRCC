# Round 4 WP3: pathologic-M0 disease and alternative endpoints

Research use only. Exploratory: TCGA-KIRC had already been inspected, and nothing here changes the original prediction criterion or its failure. Nothing is a clinical claim.

Frozen rules: [R4_SPEC.md](R4_SPEC.md) (seed 2026122303) and [analysis/r4/endpoints/PRESPEC.md](../analysis/r4/endpoints/PRESPEC.md), which fixes what the spec leaves open and was written before any WP3 model was fitted. Its three dated amendments are summarized under [What went wrong along the way](#what-went-wrong-along-the-way). Its owner should append it to `R4_SPEC.md`.

## Main findings

- **M0 only (411 patients, 104 deaths).** Refitted ridge had the highest discrimination (C 0.731) and was above the refitted clinical model (C 0.691) by 0.040 (95% interval 0.015 to 0.064). The HYDRA and richer clinical differences from clinical both have intervals that include zero. So do the differences in 3-year Brier score.
- **M0 discrimination is lower than full-cohort discrimination** for every arm, because metastatic patients are no longer there to be separated.
- **DSS and PFI.** The stored OS-trained scores already discriminate both endpoints. For the clinical, richer and HYDRA arms, refitting on the endpoint raised C by about 0.016 (DSS) and 0.03 (PFI). HYDRA's one gene added no clear gain over clinical for either endpoint. For DSS the richer clinical model was below the clinical model.
- **No DSS or PFI ridge refit is reported.** Some folds failed to fit, and the fits show signs of divergence.

## Endpoint table

| Item | Value |
| --- | --- |
| File | `TCGA-CDR-SupplementalTableS1.xlsx` (Liu et al., Cell 2018;173:400-416, PMC6066282) |
| Linked from | <https://gdc.cancer.gov/about-data/publications/pancanatlas> |
| File URL | <https://api.gdc.cancer.gov/data/1b5f413e-a8d1-4d10-92eb-7c4ae739ed81> |
| Retrieved | Tue, 22 Dec 2026 19:54:35 GMT (server date) |
| Size | 2,945,129 bytes |
| MD5 | `a4591b2dcee39591f59e5e25a6ce75fa` (equals the server's Content-MD5) |
| SHA-256 | `ea594c0fbb6731477c7ac511fab449ca9c38b0d42d269591ed9f5c4090e75a5a` |

This is the GDC publication copy. The PubMed Central copy could not be fetched (it returned a browser check page, which was not bypassed), so the two were not compared. The workbook stays in the ignored `tmp/r4/endpoints/dl_cdr/` and is not committed. It is read by a standard-library reader run with `python -I`. All 517 benchmark patients joined one-to-one by patient barcode.

### Definitions

The table's own notes are copied to `r4_endpoints_definitions.csv`.

- **DSS** (`DSS_cr`): 0 censored, 1 death with tumor (or from the disease in the cause-of-death field), 2 competing death. The notes say DSS is **approximated** for every tumor type except CESC, PAAD and UVM, so it is approximated here. The cause-of-death field is `[Not Available]` for all 517 patients. In this cohort, DSS events are exactly the 108 deaths recorded WITH TUMOR, and competing deaths are the 51 recorded TUMOR FREE. A patient who died of another cause while having tumor is counted as a DSS event. No cause of death was derived in this work.
- **PFI**: progression, recurrence, new primary tumor at any site, or death with the cancer. Deaths without progression are censored (`PFI.cr` = 2 marks them as competing).

### Missingness

| Endpoint | Missing | Patients | Of which dead |
| --- | --- | --- | --- |
| DSS | status | 11 | 11 (6 tumor status unavailable, 5 discrepancy) |
| PFI | time missing or not positive | 2 | 1 |

The DSS exclusions are all deaths, so they are informative missingness. Nothing was imputed.

### OS against the repository

Event status agrees for 517 of 517. Times are identical for 511; the table's time is longer for 5 and shorter for 1 (range of differences -228 to +1,515 days). The repository OS was kept as the frozen benchmark endpoint. Scoring the stored predictions on the table's OS times changes each C by less than 0.002.

## Flow

| M0 analysis | Patients | OS deaths |
| --- | --- | --- |
| Stage-31 benchmark cohort | 517 | 170 |
| Excluded: M1 | 78 | 63 |
| Excluded: MX | 26 | 3 |
| Excluded: M missing | 2 | 0 |
| **Documented M0** | **411** | **104** |

53 of the 72 tumor-adjacent normals belong to documented M0 patients; only those serve as DE reference in the M0 analysis.

| Endpoint analysis | DSS | PFI |
| --- | --- | --- |
| Benchmark cohort | 517 | 517 |
| Excluded | 11 | 2 |
| **Eligible** | **506** | **515** |
| Events of interest | 108 | 157 |
| Competing deaths | 51 | 59 |
| Censored | 347 | 299 |
| Eligible M0 (events) | 404 (49) | 411 (88) |

## Methods

10 repeats of 5 outer folds. Gene selection, DE, normalization and ridge tuning are inside training folds (the stage-31 code). M0 folds are stratified by OS event and stage. DSS and PFI share folds over the 517, stratified by (DSS state, PFI event) and stage.

Arms: **clinical** (age, sex, stage, grade), **richer** (age, sex, pT, pN, pM, grade in three levels; pM is constant in M0 and removed), **HYDRA** (clinical plus one gene), **ridge** (clinical plus penalized training reproducible DEGs). In M0, stage III-IV and T3-4 are merged because stage IV and T4 have 3 patients each.

"OS-trained" means out-of-fold predictions from models fitted to OS on all benchmark patients, then scored on the set in question. "Refit" means models fitted to that analysis's cohort and endpoint.

**What the intervals are conditional on.** Percentile 95% intervals from 2,000 paired patient resamples of the saved out-of-fold predictions. They omit refitting, gene selection, tuning and fold-assignment variability, so they are narrower than full uncertainty. There are no p-values and no multiplicity adjustment here (WP7).

## Results

C is Harrell C on pooled out-of-fold predictions, averaged over 10 repeats. Every row within a table uses the same patients.

### Reference: full cohort, OS (517 patients, 170 deaths)

| Arm | C (95% interval) | Within-fold C | 3-year Brier | Calibration slope |
| --- | --- | --- | --- | --- |
| Clinical | 0.744 (0.706, 0.779) | 0.755 | 0.149 | 0.86 |
| Richer | 0.738 (0.702, 0.773) | 0.751 | 0.154 | 0.68 |
| HYDRA | 0.748 (0.712, 0.781) | 0.762 | 0.148 | 0.76 |
| Ridge | 0.769 (0.734, 0.802) | 0.781 | 0.143 | 0.87 |

The clinical, HYDRA and ridge rows reproduce the stored stage-31 summary exactly (`r4_endpoints_consistency.csv`).

### M0, OS (411 patients, 104 deaths)

| Source | Arm | C (95% interval) | Within-fold C | 3-year Brier | Calibration slope |
| --- | --- | --- | --- | --- | --- |
| OS-trained | Clinical | 0.680 (0.629, 0.731) | 0.697 | 0.122 | 0.81 |
| OS-trained | Richer | 0.682 (0.633, 0.732) | 0.700 | 0.121 | 0.88 |
| OS-trained | HYDRA | 0.692 (0.646, 0.738) | 0.711 | 0.121 | 0.75 |
| OS-trained | Ridge | 0.722 (0.673, 0.768) | 0.739 | 0.115 | 0.97 |
| Refit | Clinical | 0.691 (0.643, 0.738) | 0.702 | 0.122 | 0.75 |
| Refit | Richer | 0.703 (0.657, 0.750) | 0.714 | 0.119 | 0.71 |
| Refit | HYDRA | 0.702 (0.656, 0.747) | 0.718 | 0.122 | 0.67 |
| Refit | Ridge | 0.731 (0.684, 0.775) | 0.743 | 0.119 | 0.83 |

| Refit comparison | Difference in C (95% interval) |
| --- | --- |
| Richer - clinical | +0.013 (-0.004, 0.030) |
| HYDRA - clinical | +0.011 (-0.012, 0.034) |
| Ridge - clinical | +0.040 (0.015, 0.064) |
| HYDRA - richer | -0.002 (-0.029, 0.025) |
| Ridge - richer | +0.027 (-0.003, 0.054) |
| Ridge - HYDRA | +0.029 (0.011, 0.046) |

Refit minus full-cohort-trained, both scored on M0: clinical +0.011 (-0.007, 0.029), richer +0.021 (0.004, 0.040), HYDRA +0.010 (-0.008, 0.028), ridge +0.009 (-0.008, 0.027). All calibration slopes of the refits are below 1.

![Paired differences](../results/figures/r4_endpoints_paired_differences.png)

### DSS (506 patients, 108 events, 51 competing deaths)

Cause-specific Cox; competing deaths are censored at their time. No Brier score is reported, because a cause-specific model alone does not give cumulative incidence.

| Arm | OS-trained C (95% interval) | Refit C (95% interval) | Refit - OS-trained (95% interval) |
| --- | --- | --- | --- |
| Clinical | 0.813 (0.777, 0.851) | 0.830 (0.796, 0.863) | +0.016 (0.001, 0.032) |
| Richer | 0.799 (0.764, 0.838) | 0.816 (0.783, 0.848) | +0.016 (-0.001, 0.035) |
| HYDRA | 0.822 (0.788, 0.856) | 0.837 (0.805, 0.870) | +0.015 (0.002, 0.029) |
| Ridge | 0.838 (0.804, 0.872) | suppressed (8 of 50 folds failed) | suppressed |

### PFI (515 patients, 157 events, 59 competing deaths)

| Arm | OS-trained C (95% interval) | Refit C (95% interval) | Refit - OS-trained (95% interval) |
| --- | --- | --- | --- |
| Clinical | 0.785 (0.751, 0.819) | 0.813 (0.781, 0.844) | +0.028 (0.012, 0.045) |
| Richer | 0.776 (0.740, 0.810) | 0.808 (0.776, 0.841) | +0.032 (0.013, 0.051) |
| HYDRA | 0.784 (0.754, 0.815) | 0.817 (0.786, 0.847) | +0.033 (0.015, 0.049) |
| Ridge | 0.796 (0.763, 0.827) | suppressed (1 of 50 folds failed) | suppressed |

### Comparisons for DSS and PFI

| Comparison | DSS, OS-trained | DSS, refit | PFI, OS-trained | PFI, refit |
| --- | --- | --- | --- | --- |
| Richer - clinical | -0.014 (-0.031, -0.001) | -0.014 (-0.026, -0.004) | -0.009 (-0.021, 0.002) | -0.005 (-0.017, 0.005) |
| HYDRA - clinical | +0.008 (-0.005, 0.023) | +0.007 (-0.003, 0.018) | -0.001 (-0.014, 0.013) | +0.003 (-0.006, 0.013) |
| Ridge - clinical | +0.024 (0.009, 0.041) | suppressed | +0.011 (-0.005, 0.026) | suppressed |
| HYDRA - richer | +0.023 (0.004, 0.043) | +0.022 (0.008, 0.036) | +0.008 (-0.008, 0.025) | +0.009 (-0.005, 0.024) |
| Ridge - richer | +0.039 (0.019, 0.059) | suppressed | +0.020 (0.002, 0.038) | suppressed |
| Ridge - HYDRA | +0.016 (0.006, 0.026) | suppressed | +0.011 (0.003, 0.020) | suppressed |

### Cumulative incidence with competing death

Aalen-Johansen estimates for all eligible patients. Stage-specific and M0 values are in `r4_endpoints_cumulative_incidence.csv`.

| Endpoint | Cause | 1 year | 3 years | 5 years |
| --- | --- | --- | --- | --- |
| DSS | disease death | 0.069 | 0.170 | 0.245 |
| DSS | competing death | 0.027 | 0.058 | 0.108 |
| PFI | progression or recurrence | 0.152 | 0.258 | 0.337 |
| PFI | competing death | 0.028 | 0.069 | 0.123 |

In stage I, competing death is more frequent than disease death (5-year 0.155 against 0.042).

![Cumulative incidence](../results/figures/r4_endpoints_cumulative_incidence.png)

### Gene chosen by HYDRA (of 50 folds)

| Analysis | Most frequent choices |
| --- | --- |
| M0 OS | CYFIP2 29, KL 7, DMGDH 4, RALYL 3 |
| DSS | HHLA2 21, SPATA18 7, CYFIP2 6, DDC 6 |
| PFI | LRRC19 14, DOCK8 5, B4GALNT1 5; no qualifying gene in 3 |

No single gene is stable across endpoints or cohorts.

## Suppressed results

- **DSS and PFI ridge refits.** 8 of 50 DSS folds and 1 of 50 PFI folds failed with "initial values lead to overflow or underflow of the exp function". The pre-specified rule reports an arm only if every fold fitted. The failures are not isolated: among the folds that returned a result, 7 of 42 DSS folds have linear-predictor standard deviations above 3 (up to 83), one PFI fold has 22, and one PFI fold returned an empty model. Every M0 OS ridge fold lies between 0.80 and 1.12. The spread of each fold is in the `lp_sd` column of `r4_endpoints_fold_audit.csv`.
- **Cumulative incidence** where fewer than 10 patients remain at risk: PFI stage IV at 5 years, and M0 stage IV (3 patients).

## What went wrong along the way

Each item is a dated amendment in PRESPEC.md.

1. **A repair that should not have been made.** After the first aggregation, the failing step looked like the unused 3-year risk calculation, and a path that skipped it was written.
2. **A damaged input cache.** The first run was resumed once. The resumed session wrote a `prepared.rds` that loaded with only a warning and had 7 wrong gene counts in one patient, and 41 DSS/PFI folds were computed from it. A refit that should have reproduced an earlier fold did not, and the determinism rerun confirmed the split. Those folds were recomputed, and the run now fails on a load warning or a checksum mismatch. Against the damaged run, no paired difference or gene count changed, and no metric moved by more than 0.0000004.
3. **The repair was withdrawn.** The first salvaged DSS cell had a linear-predictor standard deviation of about 300,000: the overflow was a symptom of divergence. The repair code was removed. None of its results was aggregated or reported.

## Limitations

- One cohort, internal cross-validation only. No external M0, DSS or PFI validation.
- DSS is approximated (see Definitions). The 11 patients without DSS status all died.
- Intervals are conditional on the out-of-fold predictions.
- MX and missing M are excluded, not imputed. "M0" means documented pathologic M0; it does not verify the absence of metastasis.
- DSS and PFI have discrimination results only: no Brier score or absolute-risk calibration. The CSV holds a calibration slope for them, which was not pre-specified.
- The ridge arm does not record glmnet's convergence warnings for each fit, so the non-convergence rule acted only through errors. For the M0 ridge folds the evidence of sound fits is indirect: finite penalties and prediction spreads in the usual range.
- The cause of the damaged cache file is unknown. The rerun comparison covers the fitted folds and tables, not the hardware.
- The PubMed Central copy of the endpoint table was not compared with the GDC copy.

## Files

| Path | Content |
| --- | --- |
| `analysis/r4/endpoints/` | `run.R`, `core.R`, `score.R`, `aggregate.R`, `extract_cdr.py`, `test.R`, `PRESPEC.md` |
| `analysis/tests/r4_endpoints.R`, `.py` | synthetic tests and the workbook-reader tests |
| `results/tables/r4_endpoints_*.csv` | metrics, paired differences, per-repeat metrics, flow, missingness, OS reconciliation, status crosstab, definitions, source checksum, cumulative incidence, gene selection, fold audit, consistency, provenance, runtime |
| `results/figures/r4_endpoints_*.png` | paired differences; cumulative incidence |

## Reproduce

From the repository root, single-threaded, with R's heap enlarged:

```sh
export LC_ALL=C OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 R_NSIZE=5000000 R_VSIZE=500M
python -B analysis/tests/r4_endpoints.py
Rscript analysis/r4/endpoints/test.R
Rscript analysis/r4/endpoints/run.R --workers 2
```

It needs the stage-31 inputs and stored predictions, Python, and network access the first time (the table is downloaded and checksummed). The 100 fold tasks took about 7 worker-hours, so about 3.5 hours on 2 workers on this shared machine. Folds are checkpointed under `tmp/r4/endpoints/main/`; rerun the same command after an interruption. Set `R4_LOCAL=1` for the tests to also reproduce stored stage-31 repeat 1 fold 1.

## Determinism

An independent run with its own scratch and table directories (`--scratch tmp/r4/endpoints/rerun --table-dir tmp/r4/endpoints/rerun/tables`) was compared with the reported run:

| Compared | Result |
| --- | --- |
| Fold checkpoints (keys, fold assignments, predictions, audit) | 100 of 100 identical |
| Aggregate tables except runtime | 14 of 14 byte-identical |
| Figures | 2 of 2 byte-identical |
| `r4_endpoints_runtime.csv` | differs (timing) |

Both runs used the same machine, code and inputs, and both were assembled over several sessions. MD5 of the main tables: metrics `5f7321a255e1662d3911524280033d24`, paired differences `f1efdc526c77ca73218fabbf1be82d9f`, fold audit `5c567e6a87685ba2cac610359309e90d`.

## Pipeline switch for WP10

`run_pipeline.ps1` is not owned by this work package. Proposed change:

```powershell
# param block
  [switch]$R4Endpoints,

# next to the other opt-in routes
if ($R4Endpoints) {
  $steps += @("analysis/r4/endpoints/test.R", "analysis/r4/endpoints/run.R")
}

# in the step dispatch
  } elseif ($step -eq "analysis/r4/endpoints/run.R") {
    $env:LC_ALL = "C"; $env:OMP_NUM_THREADS = "1"; $env:OPENBLAS_NUM_THREADS = "1"
    $env:R_NSIZE = "5000000"; $env:R_VSIZE = "500M"
    Invoke-RStep -RscriptPath $rscript -Step $step -StepArgs @("--workers", "2")
```

Also add `-or $R4Endpoints` to the `-R2Cached` rejection (and its message) and `R4Endpoints=$R4Endpoints` to the command-log line. The environment settings persist in the PowerShell session, so WP10 may prefer to restore them after the step.
