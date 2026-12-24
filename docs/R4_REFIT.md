# Extended selection-aware refit and selection stability (Round 4, WP4 `refit`)

**Status: exploratory, research use only. Nothing here is for clinical use.** The original HYDRA prediction criterion and its failure are unchanged.

**Summary.** All 500 draws are valid, and the prefix and rerun checks are identical (section 3). HYDRA's Harrell-corrected C difference against the clinical model is +0.0107 (−0.0025 to +0.0360), which includes zero. Ridge's is +0.0379 (+0.0104 to +0.0805), although its out-of-bag range includes zero. The chosen gene is unstable: 77 different genes across 500 draws, the full-cohort choice in 17%.

## 1. Amendment of 23 December 2026: details fixed before any Round 4 refit output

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

## 2. Post hoc addition of 24 December 2026: machine-fault check

Added after the run finished and its results were on disk, because the computer produced transient R errors and worker crashes during the run (section 6). It changes no result. [fault_check.R](../analysis/r4/refit/fault_check.R) refits every draw that had a logged runtime fault, or whose worker process died while fitting it, once more in a fresh process and compares it with the kept record. **All 8 such draws (260, 306, 388, 476, 483, 488, 491, 497) were identical** in rows, predictions and gene sets (`r4_refit_fault_check.csv`).

## 3. Results

The run finished on 24 December 2026: 500 of 500 draws valid, none failed, none with an unsupported Brier score, so every contrast meets the 95% rule at every prefix. Seeds: 2026122201 (streams, as in Round 3) and 2026122304 (rerun IDs, Monte Carlo resampling).

**Acceptance checks**

| Check | Result | File (`results/tables/r4_refit_*.csv`) |
| --- | --- | --- |
| Draws 0–60 refitted against Round 3 records | 61 of 61 identical, largest difference 0 | `prefix_check` |
| Four Round 3 tables rebuilt from draws 0–60 | All byte-identical to the committed files | `prefix_tables` |
| Independent rerun of 20 sampled draws | 20 of 20 identical in rows, predictions and gene sets | `rerun_check` |

### 3.1 Expression arm minus clinical, 500 draws

For Harrell C, positive favors the expression arm. For the three-year Brier score, negative does. Intervals are 95% location-shifted bootstrap percentile intervals. The OOB row gives the 2.5th–97.5th percentile of the draws, a sensitivity range and **not** a confidence interval. "MC SE" is the Monte Carlo error of the estimate. Source: `r4_refit_summary.csv`.

| Metric | Estimator | HYDRA − clinical | MC SE | Ridge − clinical | MC SE |
| --- | --- | --- | --- | --- | --- |
| Harrell C | Apparent | +0.0223 | | +0.0535 | |
| | **Harrell corrected** (primary) | **+0.0107** (−0.0025 to +0.0360) | 0.0004 | +0.0379 (+0.0104 to +0.0805) | 0.0005 |
| | .632 | +0.0084 (−0.0047 to +0.0338) | 0.0005 | +0.0335 (+0.0060 to +0.0762) | 0.0003 |
| | .632+ | +0.0076 (−0.0055 to +0.0329) | 0.0005 | +0.0322 (+0.0047 to +0.0748) | 0.0003 |
| | OOB mean (range) | +0.0004 (−0.0410 to +0.0273) | 0.0007 | +0.0218 (−0.0006 to +0.0411) | 0.0005 |
| Brier, 3 years | Apparent | −0.0072 | | −0.0189 | |
| | Harrell corrected | −0.0020 (−0.0134 to +0.0048) | 0.0002 | −0.0121 (−0.0300 to −0.0015) | 0.0002 |
| | .632 | −0.0012 (−0.0127 to +0.0055) | 0.0002 | −0.0103 (−0.0282 to +0.0003) | 0.0002 |
| | .632+ | −0.0006 (−0.0121 to +0.0061) | 0.0002 | −0.0094 (−0.0273 to +0.0011) | 0.0002 |
| | OOB mean (range) | +0.0022 (−0.0109 to +0.0194) | 0.0003 | −0.0052 (−0.0149 to +0.0068) | 0.0003 |

- **HYDRA's one gene.** No interval excludes zero for either metric. The OOB mean is near zero for C and slightly worse than clinical for Brier. The primary estimate moved from +0.0119 at 60 draws to +0.0107 at 500; the Round 3 reading is unchanged.
- **Ridge.** C is higher than clinical under every estimator (+0.022 to +0.038), and the three location-shifted intervals exclude zero. The OOB range includes zero (485 of 500 draws are above zero). The Brier gain is less secure: only the Harrell interval excludes zero.
- **Arm levels, OOB means** (`arms`): C 0.751 clinical, 0.752 HYDRA, 0.773 ridge; Brier 0.151, 0.153, 0.146.

### 3.2 Convergence

Harrell-corrected estimate (Monte Carlo SE) on the first B draws (`convergence`, figure `r4_refit_convergence.png`):

| B | HYDRA C | Ridge C | HYDRA Brier | Ridge Brier |
| --- | --- | --- | --- | --- |
| 60 | +0.0119 (0.0013) | +0.0401 (0.0013) | −0.0019 (0.0007) | −0.0126 (0.0007) |
| 100 | +0.0109 (0.0011) | +0.0396 (0.0011) | −0.0018 (0.0005) | −0.0125 (0.0005) |
| 250 | +0.0111 (0.0006) | +0.0387 (0.0007) | −0.0021 (0.0003) | −0.0123 (0.0003) |
| 500 | +0.0107 (0.0004) | +0.0379 (0.0005) | −0.0020 (0.0002) | −0.0121 (0.0002) |

Point estimates were close to their final values from 60 draws on. Interval limits are noisier than estimates, and two borderline ridge statements differ between 60 and 500 draws: the OOB C range excluded zero at 60 (+0.0010 to +0.0412) but not at 500, and the .632 Brier interval's upper limit moved from −0.0001 to +0.0003. Neither should be read as a firm result.

### 3.3 Selection stability, 500 draws

Sources: `stability`, `selection`, figure `r4_refit_selection.png`. These are bootstrap diagnostics with no false-selection guarantee. Monte Carlo SEs are in parentheses.

- **Chosen gene.** 77 different genes were chosen. CYFIP2, the full-cohort choice, was chosen in 17.4% (1.7) of draws, then HHLA2 9.8%, SPATA18 9.6%, CRYL1 7.0% and DONSON 6.2%.
- **Entropy** of the chosen gene: 4.88 bits (0.09), Miller–Madow 4.99, an effective number of 29 genes. Two different draws choose the same gene with probability 6.4% (0.5).
- **Fallback.** HYDRA fell back to the clinical model in 1 of 500 draws (0.2%), the one with an empty shortlist. Ridge never did.
- **Shortlist** (genes passing every gate): median 71 genes, range 0–310 (20 in the full cohort). Pairwise Jaccard overlap: mean 0.146 (0.004), median 0.138, central 95% of pairs 0.010–0.327, zero in 2.0% of pairs.
- **Inclusion probability.** 1,163 genes were shortlisted at least once, 24 in at least half the draws and only PANK1 (0.84) in at least 80%. The 20 full-cohort shortlist genes average 0.59.
- **Context.** The reproducible-DEG sets feeding the gates overlap far more (mean Jaccard 0.907). Most of the instability arises after the differential-expression step, in the survival gates and the choice of one gene.
- Each draw trained on 305–351 distinct patients (mean 327) and left 166–212 out of bag (mean 190, 40–78 deaths).

## 4. Limitations

- Exploratory, one cohort (TCGA-KIRC, 517 patients, 170 deaths). No external validation in this package.
- Monte Carlo SEs measure only the error from using finitely many draws. They say nothing about sampling uncertainty over patients, and 500 draws do not add patients.
- The location-shifted intervals ignore the uncertainty of the optimism correction and can undercover (Noma et al. 2021; see [R3_FULL_REFIT.md](R3_FULL_REFIT.md)). Coverage was not checked here.
- Harrell's estimator can be optimistic because about 63% of the evaluated patients are in each training set; .632, .632+ and OOB are shown for that reason. A draw trains on fewer distinct patients than the full cohort, so OOB values lean pessimistic.
- Gates evaluated on repeated rows are more liberal, which affects shortlist sizes.
- The two GEO differential-expression tables are fixed inputs, and normal samples are a reference panel that is not resampled with patients, as in Round 3.
- The selection diagnostics are descriptive. This is not stability selection, and no error bound is claimed.
- **Machine reliability.** This computer raised transient R errors and worker crashes (section 6). Affected, sampled and prefix draws all reproduced exactly, but an undetected error in a draw that was not refitted cannot be ruled out.
- The run used R's default JIT setting. `run_pipeline.ps1` turns the JIT off; that setting was not tested for this package.

## 5. Runtime

| Item | Value |
| --- | --- |
| Elapsed, first to last finished fit | 23 December 08:39 to 24 December 10:25 (about 26 h, with interruptions) |
| Fit time summed over draws 0–500 | 110,628 s (30.7 worker-hours), 2 workers |
| Per draw | median 193 s, maximum 611 s |
| Independent rerun, 20 draws | 4,280 s summed |
| Peak worker working set | 4,827 MiB |
| Scratch in `tmp/r4/refit/` | about 29 MB |

`supervised_wall_seconds_sum` in `provenance` (19,023 s) counts only supervisor phases that ended normally and understates the elapsed time.

## 6. Run history and how to resume

- **23 December.** Five-draw pilot (draws 0–5, identical to Round 3, 224–311 s per draw). The session hosting the run was restarted more than once, so the run moved to a detached launcher at 13:31. Prefix comparison passed at 14:17 and the extension began. It is repeated at every restart and passed each time.
- **24 December.** The computer was powered off at 01:12. The launcher was restarted at 07:43 and continued from the keyed records.
- **Faults.** Four runtime-fault retries on the same stream (draws 260, 306, 388, 497: unrelated R errors that this code should not raise, from dplyr, DESeq2 and base R). Four worker processes died with exit status −1073741681 (`0xC000008F`); replacements refitted draws 476, 483, 488 and 491. No draw was redrawn and no record was set aside.
- **Finalize.** The first attempt (10:25) stopped with an R error, `attributes must be a list or NULL`, after writing part of the outputs. The launcher's second attempt (10:30) rewrote all of them and completed. All tables and figures come from that attempt.

The run is complete (`tmp/r4/refit/logs/launcher.log` ends with `complete=True`). If a later run is interrupted, the same command resumes it from the keyed records:

```powershell
powershell -NoProfile -ExecutionPolicy Bypass -File analysis/r4/refit/launch.ps1 -Detach   # start or resume
powershell -NoProfile -ExecutionPolicy Bypass -File analysis/r4/refit/launch.ps1 -Status   # progress
```

A second copy exits at once while one is running. Do not edit `run.R`, `worker.R`, `fit.R` or the Round 3 sources while a run is in progress; `fit.R` and the Round 3 sources are part of the checkpoint key.

## Outputs

Aggregate tables in `results/tables/`, with no patient identifiers:

| File (`r4_refit_*.csv`) | Content |
| --- | --- |
| `summary` | Contrast × metric × estimator on 500 draws, with intervals or ranges and Monte Carlo SEs |
| `convergence` | The same at 60, 100, 250 and 500 draws |
| `arms` | Per-arm apparent, boot, orig and OOB means |
| `draws` | One row per draw: status, sample composition, DE and selection counts, chosen gene, metrics |
| `validity` | Valid and failed draws per contrast, metric and prefix, against the 95% rule |
| `stability` | Fallback, entropy, inclusion and Jaccard diagnostics at each prefix |
| `selection` | Per gene: selection frequency and inclusion probability at each prefix |
| `prefix_check`, `prefix_tables` | Draws 0–60 against Round 3, record by record and table by table |
| `rerun_check` | The 20 independently rerun draws against the main run |
| `fault_check` | The 8 fault-affected draws refitted once more (section 2) |
| `launches`, `provenance` | Run timing, memory, seeds, input and source hashes, versions, failures |

Figures: `results/figures/r4_refit_convergence.png` and `r4_refit_selection.png`.

## Input for WP5 (ignored, patient level)

`tmp/r4/refit/oob_predictions.csv.gz`, one row per draw and out-of-bag patient (draws 1–500 with a fitted pipeline):

| Column | Meaning |
| --- | --- |
| `draw` | Draw ID, 1–500 |
| `patient_id` | TCGA patient barcode |
| `selected_gene`, `selected_symbol` | HYDRA's gene in that draw; `NA` when no gene passed |
| `hydra_fallback` | `TRUE` when the HYDRA prediction is the clinical one |
| `ridge_fitted` | `FALSE` when the ridge arm fell back to clinical |
| `clinical_lp`, `hydra_lp`, `ridge_lp` | Linear predictors; higher means higher risk |

Compare linear predictors only between patients within one draw and one arm. `tmp/r4/refit/patients.csv.gz` holds `patient_barcode`, `os_time` (days), `os_event`, `age`, `sex`, `stage` and `grade` for all 517 patients.

## Reproduce

From the repository root, R 4.6.1, on a machine with about 10 GB of free RAM:

```powershell
$env:LC_ALL = 'C'; $env:OMP_NUM_THREADS = '1'; $env:OPENBLAS_NUM_THREADS = '1'
$env:R_NSIZE = '5000000'; $env:R_VSIZE = '500M'
Rscript --no-init-file analysis/r4/refit/test.R
Rscript --no-init-file analysis/r4/refit/run.R --draws 5 --workers 2      # pilot
Rscript --no-init-file analysis/r4/refit/run.R --draws 500 --workers 2    # or launch.ps1 -Detach
Rscript --no-init-file analysis/r4/refit/fault_check.R                    # only if faults were logged
python analysis/tests/r4_refit.py                                         # no R or raw data needed
```

The full run needs the stored Round 3 records in `tmp/r3-full-refit/full/draws` (made by `analysis/r3_full_refit.R`) for the prefix comparison. A run from an empty scratch directory is: delete `tmp/r4/refit/`, then run the commands above.

## Pipeline integration (proposed `-R4Refit`, for WP10)

`run_pipeline.ps1` belongs to WP10, so it is not edited here. Opt-in, and not combinable with `-R2Cached`:

```powershell
# param block
  [switch]$R4Refit,
# step list, after the R3 routes
if ($R4Refit) {
  $steps += @("analysis/r4/refit/test.R", "analysis/r4/refit/run.R")
}
# add `-or $R4Refit` to the -R2Cached guard and its message
# Invoke-RStep, next to the other environment settings
  if ($Step -like "analysis/r4/refit/*") {
    $r3Env["LC_ALL"] = "C"; $r3Env["OMP_NUM_THREADS"] = "1"; $r3Env["OPENBLAS_NUM_THREADS"] = "1"
    $r3Env["R_NSIZE"] = "5000000"; $r3Env["R_VSIZE"] = "500M"
  }
# step loop, before the generic R branch
  } elseif ($step -eq "analysis/r4/refit/run.R") {
    Invoke-RStep -RscriptPath $rscript -Step $step -StepArgs @("--draws", "500", "--workers", "2")
# record R4Refit=$R4Refit in the final command-log line
```

`Invoke-RStep` turns the R JIT off; the run reported here used the default. The Python check needs no R or raw inputs and can join `verify.py` and CI.
