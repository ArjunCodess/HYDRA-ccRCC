# Selection-aware bootstrap refit of the HYDRA pipeline (Round 3, package A)

**Status: exploratory, research use only. Nothing here is for clinical use.** The refit asks how much of HYDRA's out-of-sample performance survives when every TCGA data-dependent step is relearned on each resample. It changes no selection rule, benchmark or acceptance criterion.

**Summary.** HYDRA's tumor-versus-normal DE, survival gates, evidence-score selection and ridge tuning were rerun on each of 60 patient bootstraps of the 517 TCGA-KIRC patients, and once on the full cohort. Every one of the 61 fits was valid.

- **HYDRA's one gene (primary).** The preregistered primary estimate, the Harrell optimism-corrected Harrell C difference (HYDRA minus clinical), is **+0.0119**. Its 95% location-shifted bootstrap interval is **−0.0010 to +0.0337**, which includes zero.
- **Other estimators of HYDRA's gain** give less:
  - .632+: +0.0081, interval −0.0049 to +0.0298.
  - Mean out-of-bag difference: +0.0011. HYDRA ranked out-of-bag patients better in 31 of 60 draws.
- **Gene choice was unstable.** The selected gene changed across refits: 28 different genes in 60 draws, and the most frequent in only 10.
- **Ridge on the same in-resample reproducible DEGs** improved C in every estimator:
  - Harrell: +0.0401 (+0.0130 to +0.0670).
  - .632+: +0.0333 (+0.0062 to +0.0603).
  - Out-of-bag mean: +0.0236. Ridge was better in 58 of 60 draws.
- **Three-year Brier.** HYDRA gave no consistent improvement. Ridge improved it on most estimators (Harrell −0.0126, interval −0.0290 to −0.0018), but the .632+ interval (−0.0264 to +0.0008) includes zero.
- **Reproducibility.** Two independent full runs produced byte-identical tables.
- **Coverage of the intervals.** They come from 60 draws, and Noma et al. report that location-shifted intervals can undercover (section 2).

## 1. Preregistered specification

The specification below and `r3_spec()` in [r3_full_refit.R](../analysis/functions/r3_full_refit.R) were fixed on 22 December 2026, before any comparative result of this package was computed or read. Only the run status, timing and memory use of the pilot (section 4) were inspected. The first version was `r3-full-refit-1`. The results come from `r3-full-refit-1.1`, which differs in one rule (next paragraph) and was fixed before any comparative metric of either version was read.

**Amendment, version 1.1 (22 December 2026, before any comparative metric was read).** Version 1 copied stage 22's DESeq2 rule: if DESeq2 raised `default method not implemented for type 'expression'` in `is.finite(partial)`, the fit was redone without Cook outlier replacement and the switch was recorded.

In the two independent version 1 runs, this error occurred in 5 of the first 38 draws of the replicate run and in none of the 61 fits of the first run. The affected draws therefore had different DE results:

- 160 to 172 fewer reproducible DEGs.
- Different ridge penalties.
- In two draws, a different HYDRA pass count, though the same selected gene.

The error is therefore a transient runtime fault on this machine, as stage 31 already treats it ("A transient runtime error must not change that setting"), and not a property of the data. Version 1.1 always uses the default DESeq2 setting. It retries that setting up to three times on this error. If the error persists, the attempt fails with a runtime-fault message and the draw is re-executed on its stream.

Version 1.1 also adds two messages to the runtime-fault list:

- this DESeq2 error;
- the dplyr internal error `` `numeric` must be one of "cast" or "error" ``. It failed draw 37 of the first version 1 run, while the same draw succeeded in the replicate.

Nothing else changed: seed, B, streams, estimators, intervals and outputs are the same. Both version 1 runs were stopped and archived unread under `tmp/r3-full-refit/r3-full-refit-1/`. Both full runs reported below were made from scratch with version 1.1.

### What is refitted inside every resample

Each training set is either the full cohort (draw 0, the *apparent* fit) or a patient bootstrap. On each one, the code repeats every step of stage 31's `make_fold_data()`, HYDRA selection and ridge arm, using training rows only. Copies of a patient are repeated rows and repeated DESeq2 columns.

| Step | Inside each resample? | Detail |
| --- | --- | --- |
| Count filter | Yes | At least 10 counts in at least 10 training columns (`THRESHOLDS`), counting copies. |
| DESeq2 tumor-vs-normal fit and its size factors | Yes | `~ condition` on the training tumor columns plus normals, DESeq2 defaults including Cook outlier replacement (the primary HYDRA setting). The trimmed-mean error is treated as a runtime fault (see the version 1.1 amendment). |
| Normalization of non-training tumors | Yes | Median ratios against the frozen training geometric means (`frozen_size_factors`, as in stage 31). No re-centering on held-out samples. |
| Reproducible-DEG filter | Yes (TCGA part) | TCGA FDR < 0.05 and \|log2FC\| ≥ 1 from the training fit, one row per symbol, same sign as both GEO cohorts, GEO p < 0.05 in at least one. |
| Survival screen, high-confidence gates, sensitivity models, evidence score | Yes | `select_hydra_gene()` from stage 31, unchanged: BH within the training reproducible DEGs, FDR < 0.01, \|log HR\| ≥ log 1.5, GEO \|log2FC\| ≥ 0.25, stage-only and grade-only directions with p < 0.05, highest evidence score. |
| HYDRA predictor | Yes | Clinical Cox plus the selected gene, scaled with training mean and SD. Falls back to clinical when no gene qualifies. |
| Ridge arm | Yes | `fit_ridge_cox()` from stage 31 on the training reproducible DEGs. glmnet with alpha 0 and Efron ties, unpenalized clinical columns, glmnet's own lambda path and `lambda.min` of five-fold inner partial-likelihood deviance. The inner folds are drawn over distinct patients within event status, so copies of a patient never straddle folds. |
| Clinical model | Yes | `coxph(age + sex + stage + grade)`, Efron ties. |
| Three-year risk | Yes | `cox_risk()` (Breslow-type `basehaz`, uncentered) for clinical and HYDRA, glmnet `survfit` for ridge, as in stage 31. |

**What stays fixed, and why.**

- The two GEO limma tables (GSE40435 and GSE53757 in `results/tables/`) are fixed. They come from external paired tumor-normal cohorts that share no patients with TCGA and contain no TCGA outcomes. They cannot be recomputed from TCGA training patients. Stage 31 fixes them the same way.
- The gene symbol map (pinned `org.Hs.eg.db`), the numeric thresholds in `THRESHOLDS`, the aliquot rule and the complete-case eligibility rule are fixed. They are per-sample rules or constants, not estimates from the cohort.
- Normal tissue is a reference panel. Each of the 72 selected normals enters a training set at most once, and normals of out-of-bag cohort patients are excluded, mirroring stage 31's exclusion of test patients' normals. Normals are not resampled with their patients, so for this one input the bootstrap is not a pure patient-level bootstrap.

**Faithfulness check.** Run with stage 31's training patients, outer and inner folds and replacement setting for repeat 1, fold 1, this code reproduces the stored stage-31 results exactly. The HYDRA gene (`ENSG00000055163.20`) and its 48 passing genes match, as do the 31,420-gene training universe, the 3,371 reproducible DEGs and the ridge penalty (34.47488). Every held-out `lp` and `risk3` for the clinical, HYDRA and ridge arms differs from `nested_benchmark_predictions.csv` by exactly 0. This check is part of the test file.

### Cohort, resampling and seeds

- Cohort: the 517 stage-31 complete-case patients (170 deaths), with the stage-31 endpoint and covariates (age, sex, AJCC stage, collapsed grade). The SE and clinical files must match `input_manifest.csv`.
- Resampling: **B = 60** patient bootstraps of 517 drawn with replacement, plus one full-cohort fit. The number was chosen on runtime grounds alone (section 4).
- Seed `2026122201`. `r2_draw_streams()` assigns L'Ecuyer-CMRG streams in advance: stream 1 goes to the full-cohort fit and stream b + 1 to draw b. Each stream fixes the bootstrap rows and the ridge inner folds. Draws are independent of worker count and order.
- Failures: a draw that fails for a statistical reason keeps its row and reason and is not redrawn. This includes a clinical level with no death among distinct training patients, which `r2_check_levels()` names before any fit. Runtime faults matching `spec$runtime_fault_pattern` (out-of-memory errors, and the R faults seen on this machine during Round 2 and this package) are re-executed on the same stream, up to 5 times, and logged to `runtime_faults.csv`. Re-execution reproduces the same draw, never a new one. A failure with any other non-statistical message that appears in only one of the two runs is also re-executed on its stream, following the Round 2 rule. A metric is reported only if at least 95% of the 60 draws are valid for it.

### Evaluation sets and metrics

Each draw's fitted pipeline scores three sets:
- *boot*: its own training rows, with copies.
- *orig*: all 517 patients once.
- *oob*: patients the draw missed, each once.

The full-cohort fit is scored on the 517 patients (*apparent*).

- **Primary metric:** Harrell C difference, HYDRA minus clinical (`survival::concordance`, pairs counted by `r2_pairs`). On repeated rows a pair of distinct patients drawn k and m times counts k × m times, and copies never pair.
- **Secondary metrics:** Harrell C difference for ridge minus clinical, and the three-year (day 1,095) IPCW Brier difference for both contrasts. For Brier, a negative value favors the expression arm.
- **Brier conventions:** [RISK_AUDIT.md](RISK_AUDIT.md) via `r2_ipcw()`. Weights are uncapped, deaths use the exact left limit, and patients censored by the horizon get zero weight. The censoring curve is fitted once per evaluation set and shared by all arms.

### Estimators and intervals

For each contrast and metric, with Δ = arm − clinical:

| Estimator | Definition | Interval reported |
| --- | --- | --- |
| Apparent | Δ of the full-cohort fit on the 517 patients | None |
| **Harrell optimism-corrected (primary)** | Δ_app − Ô, where Ô = mean over draws of (Δ_boot − Δ_orig) | Location-shifted bootstrap percentile interval |
| .632 | 0.368 Δ_app + 0.632 mean Δ_oob | Location-shifted |
| .632+ | Efron–Tibshirani .632+ applied to each arm, then differenced. For C the loss is 1 − C with no-information value 0.5; for Brier the no-information value is every patient's outcome against every patient's full-fit prediction. | Location-shifted |
| OOB mean | mean Δ_oob over draws | 2.5th–97.5th percentile of Δ_oob, labeled as a sensitivity range, **not a confidence interval** |

The **location-shifted bootstrap interval** is from Noma et al. (2021, *Stat Med* 40:5691–5701, Algorithm 1). It takes the 2.5th and 97.5th percentiles of Δ_boot across draws and shifts them by δ = Δ_app − corrected estimate (for Harrell, δ = Ô).

- **What it covers.** The sampling variability of the apparent Δ of a pipeline fitted to 517 patients from this population, including the variability created by re-running DE, selection and tuning. It is centered on the optimism-corrected estimate.
- **What it does not cover.**
  - The variability of the optimism estimate itself, and the correlation between it and Δ_app. Noma et al. report that the interval can undercover at moderate sample sizes for this reason. Their two-stage bootstrap would cover it but needs about B² full pipeline fits, which is infeasible here.
  - Monte Carlo error from B = 60. Each tail percentile interpolates between the 2nd and 3rd most extreme draws. The Monte Carlo SE of Ô is reported.
  - Transport to other cohorts, platforms, institutions or plates.
  - Uncertainty in the fixed GEO evidence.
- BCa is not used because its acceleration needs a jackknife of the full pipeline (517 DESeq2 fits).

The OOB per-draw percentile range describes how the comparison moves across refits on about 63% of distinct patients. It is a sensitivity range, as in Round 2.

### Outputs

Aggregate rows only, with no patient identifiers. Per-patient predictions stay in ignored `tmp/r3-full-refit/*/draws`.

- `results/tables/r3_full_refit_summary.csv`: one row per contrast × metric × estimator.
- `results/tables/r3_full_refit_draws.csv`: one row per draw, holding status, sample composition, DE and selection counts, the selected HYDRA gene, the ridge penalty, and C and Brier for every arm and evaluation set.
- `results/tables/r3_full_refit_arms.csv`: per-arm apparent, boot, orig and OOB means.
- `results/tables/r3_full_refit_selection.csv`: how often each gene was selected by HYDRA across draws.

**Reproducibility requirement:** two independent full runs, in separate scratch directories with no shared records, must produce byte-identical tables.

## 2. Results

Source tables: [r3_full_refit_summary.csv](../results/tables/r3_full_refit_summary.csv), [r3_full_refit_draws.csv](../results/tables/r3_full_refit_draws.csv), [r3_full_refit_arms.csv](../results/tables/r3_full_refit_arms.csv) and [r3_full_refit_selection.csv](../results/tables/r3_full_refit_selection.csv). Specification `r3-full-refit-1.1`, seed 2026122201.

All 60 bootstrap draws and the full-cohort fit had status `ok`, with 60 of 60 valid for every metric, so the 95% rule is met. No draw lacked a HYDRA gene. No DESeq2 fit used the no-replacement setting, no ridge fit failed and every out-of-bag set passed the censoring support check.

### Paired differences, arm minus clinical

The interval for the apparent row is blank. The Harrell, .632 and .632+ rows use the location-shifted bootstrap interval. The OOB row's range is a sensitivity range, not a confidence interval. For Brier, negative favors the expression arm.

| Contrast | Metric | Apparent | Harrell corrected (95% LS interval) | .632 (95% LS interval) | .632+ (95% LS interval) | OOB mean (2.5th–97.5th percentile range) | OOB draws > 0 |
| --- | --- | ---: | --- | --- | --- | --- | ---: |
| **HYDRA − clinical** | **Harrell C (primary)** | +0.0223 | **+0.0119 (−0.0010 to +0.0337)** | +0.0089 (−0.0041 to +0.0307) | +0.0081 (−0.0049 to +0.0298) | +0.0011 (−0.0323 to +0.0274) | 31 / 60 |
| HYDRA − clinical | 3-yr Brier | −0.0072 | −0.0019 (−0.0152 to +0.0053) | −0.0013 (−0.0146 to +0.0058) | −0.0007 (−0.0140 to +0.0065) | +0.0021 (−0.0137 to +0.0152) | 40 / 60 |
| Ridge − clinical | Harrell C | +0.0535 | +0.0401 (+0.0130 to +0.0670) | +0.0346 (+0.0075 to +0.0615) | +0.0333 (+0.0062 to +0.0603) | +0.0236 (+0.0010 to +0.0412) | 58 / 60 |
| Ridge − clinical | 3-yr Brier | −0.0189 | −0.0126 (−0.0290 to −0.0018) | −0.0108 (−0.0272 to −0.0001) | −0.0100 (−0.0264 to +0.0008) | −0.0061 (−0.0154 to +0.0047) | 7 / 60 |

For Brier, an OOB draw above zero is one where the expression arm scored worse. No OOB difference was exactly zero.

Optimism (mean of Δ_boot − Δ_orig) was 0.0103 for HYDRA C, with a Monte Carlo SE of 0.0013, and 0.0134 for ridge C (SE 0.0013). For Brier it was −0.0053 (SE 0.0007) for HYDRA and −0.0063 (SE 0.0007) for ridge. The Monte Carlo SE of the OOB mean C difference was 0.0021 for HYDRA and 0.0013 for ridge.

### Per arm

| Arm | Apparent C | Mean OOB C | Apparent 3-yr Brier | Mean OOB 3-yr Brier |
| --- | ---: | ---: | ---: | ---: |
| Clinical | 0.7634 | 0.7504 | 0.1449 | 0.1523 |
| HYDRA (clinical + 1 gene) | 0.7857 | 0.7515 | 0.1377 | 0.1543 |
| Ridge (clinical + reproducible DEGs) | 0.8169 | 0.7740 | 0.1260 | 0.1462 |

### Selection under refitting

- **Full-cohort fit.** It kept 32,100 genes after the count filter and found 3,344 reproducible DEGs. Twenty genes passed every HYDRA gate, and the top evidence score was `ENSG00000055163.20` (CYFIP2). The ridge penalty was 28.36.
- **Across the 60 bootstraps:**
  - Reproducible DEGs ranged from 3,158 to 3,605, with a mean of 3,343.
  - Genes passing all HYDRA gates ranged from 7 to 271 (mean 81). Gates evaluated on repeated rows are more liberal; see Limitations.
  - The ridge penalty ranged from 15.3 to 195.2.
- **The selected gene was unstable.** Twenty-eight different genes were chosen in 60 draws. SPATA18 was chosen in 10, CYFIP2 (the full-cohort choice) in 6, HHLA2 and CRYL1 in 5 each, DONSON in 4, and 23 other genes in 3 or fewer.
- **Sample composition.** Each draw trained on 308 to 337 distinct patients (mean 326, 63%) with 95 to 118 distinct deaths. Out-of-bag sets held 180 to 209 patients and 52 to 75 deaths, of which 30 to 51 fell by day 1,095. Each OOB set averaged 7,372 comparable pairs. Each training set used 38 to 52 normals.
- **Censoring weights.** Censoring survival at the horizon was about 0.73, and the largest OOB weight in any draw was 1.5.

### Reading

- **HYDRA's estimators disagree.** The preregistered Harrell estimate for HYDRA (+0.0119) is about ten times the OOB mean (+0.0011).
  - Harrell's method scores each bootstrap model on the original cohort, about 63% of which it trained on. Noma et al. note that this overlap can overstate performance.
  - The .632+ estimator is designed for overfit procedures and gives +0.0081.
  - Every HYDRA interval includes zero.
  - None of the three corrected estimates combines a value of at least 0.01 with an interval above zero, which is what the project's prediction criterion asks of the cross-validated increment. The criterion was defined for stage 22's cross-validation, so this is a comparison, not a new test of it.
- **Ridge gains on ranking.** The ridge arm, using the same in-resample DEG pool, improves concordance under every estimator, and its location-shifted intervals exclude zero.
- **Ridge's Brier gain is less consistent.** Its improvement holds under Harrell and .632, but the .632+ interval and the OOB range include zero.
- **Consistency with stage 31.** Stage 31's 10 × 5-fold cross-validation gave +0.0047 (patient bootstrap −0.0069 to +0.0191) for HYDRA and +0.0257 (+0.0115 to +0.0412) for ridge. These numbers are consistent with the OOB means here, but they estimate different things: 5-fold training uses 80% of distinct patients, a bootstrap draw about 63%, and stage 31's interval conditions on its fitted models.

### What the intervals mean

- **Location-shifted bootstrap interval (Harrell, .632, .632+ rows).** It takes the spread of the apparent difference across 60 refitted pipelines and centers it on the corrected estimate. It accounts for variation from re-running DE, selection and tuning on a new sample of 517 patients from this cohort.
  - It ignores the uncertainty of the optimism correction itself, which is why it can undercover. The two-stage bootstrap that would include it needs about 3,600 pipeline fits.
  - Its tails rest on the 2nd and 3rd most extreme of 60 draws, so they carry visible Monte Carlo error.
  - Here the apparent-difference spread for HYDRA (2.5th–97.5th percentile of Δ_boot: +0.0093 to +0.0441) is narrower than the OOB spread, consistent with the interval being too narrow rather than too wide.
- **OOB percentile ranges.** These describe how much the comparison moves between refits evaluated on about 190 held-out patients. They are not confidence intervals, as in Round 2.
- **What no interval covers.** Other cohorts, institutions, plates or platforms, the fixed GEO evidence, or clinical utility.

### Reproducibility

The two version 1.1 full runs used separate scratch directories, `tmp/r3-full-refit/full` and `tmp/r3-full-refit/replicate`, so neither reused the other's records. Both started on 22 December 2026 at 21:26–21:27 from the same sources:
- `analysis/r3_full_refit.R` MD5 `ac4c504ffb58ef1a15339714f0b02395`
- `analysis/functions/r3_full_refit.R` MD5 `4b3caf69c3daaffbc4c8258d2781ba36`

Both loaded the same cohort digest. All four tables are byte-identical between the runs, and all 61 per-draw records, including every patient-level prediction, are `identical()` in R:

| Table | MD5 (both runs) | Bytes |
| --- | --- | ---: |
| `r3_full_refit_draws.csv` | `e94222582d6c8eb01119453b37e4c1d2` | 29,997 |
| `r3_full_refit_summary.csv` | `b05c7734454a3aa0a8919d30085e141d` | 4,328 |
| `r3_full_refit_arms.csv` | `82befd70468ab745bde289c35b6e3ef9` | 507 |
| `r3_full_refit_selection.csv` | `a31457de9c96c85076ecccf00d954052` | 1,076 |

`python -m unittest discover -s analysis/tests -p test_r3_full_refit.py` independently recomputes every summary estimate and interval from the draws table and passes, as does `Rscript analysis/tests/r3_full_refit_test.R` with the local inputs.

### Run history and faults

- **Version 1** (archived unread in `tmp/r3-full-refit/r3-full-refit-1/`).
  - The first full run finished 61 fits. Its draw 37 failed with a dplyr internal error (`` `numeric` must be one of "cast" or "error" ``), while the same draw succeeded in the replicate, so it was re-executed on its stream and matched the replicate exactly.
  - Comparing the two runs' records then showed the DESeq2 nondeterminism described in the version 1.1 amendment (5 of the first 38 replicate draws).
  - Both version 1 runs were stopped and archived before any comparative metric was read. Their tables were moved to `results_tables_unread/` without being opened.
- **Version 1.1, interruptions.** Both runs were stopped once by the session's 2-hour limit on background commands. Each was restarted with the same command and resumed from its keyed records: run 1 with 47 valid records, the replicate with 49.
- **Version 1.1, empty record.** In run 1, the record for draw 24 was written with 0 bytes at 22:30, while drive C: had no free space. The unreadable record was moved to `full/faulted/` and re-executed on its stream at resume (`full/runtime_faults_manual.csv`).
- **Version 1.1, automatic retries.** No automatic runtime-fault retry was triggered in either run, so `runtime_faults.csv` is absent.
- **Effect.** None of these events changed a result, as the byte-identical replicate shows.

### Compute

Each fit (one DESeq2 run on about 560 columns plus selection and ridge tuning) took a median of 277 s, ranging from 180 to 425 s depending on machine load. Each R process peaked at up to 4.4 GiB of working set.

- **Run 1:** 17,333 s of fit time.
- **Replicate:** 17,275 s of fit time.
- **Both version 1.1 runs together:** about 2.5 h of wall time (21:27 to 23:58), running concurrently on two workers each. That is within the 3–4 hour target. The 9.6 CPU-hours of fit time exceed it, and the discarded version 1 runs used about another 2.6 h of wall time.
- **Scratch:** 1.6 MiB of draw records per run.


## 3. Reproduce

Run from the repository root with R 4.6.1 and the project library, one count-heavy R job at a time where possible.

```powershell
$env:LC_ALL = 'C'; $env:OMP_NUM_THREADS = '1'; $env:OPENBLAS_NUM_THREADS = '1'
Rscript analysis/tests/r3_full_refit_test.R
Rscript analysis/r3_full_refit.R --draws 5 --workers 3 --output-dir tmp/r3-full-refit/pilot
Rscript analysis/r3_full_refit.R --workers 2
Rscript analysis/r3_full_refit.R --workers 2 --output-dir tmp/r3-full-refit/replicate
python -m unittest discover -s analysis/tests -p test_r3_full_refit.py
```

Compare the tables with `Get-FileHash -Algorithm MD5 results/tables/r3_full_refit_*.csv, tmp/r3-full-refit/replicate/r3_full_refit_*.csv`. The runs above also set `R_NSIZE=5000000` and `R_VSIZE=500M`, as Round 2 did.

The test run takes 3 to 5 minutes with the local inputs; set `R3_SKIP_LOCAL=1` for the synthetic part only. A run with fewer than the planned 60 draws must use `--output-dir` and writes only a status table. Draw records are reused only when the specification, input hashes, source hashes, package versions, loaded-cohort digest and stream all match.

### Pipeline integration (applied as `-R3FullRefit`)

`run_pipeline.ps1 -R3FullRefit` now runs `tests/r3_full_refit_test.R` and `r3_full_refit.R --workers 2` (with `LC_ALL=C`, single-threaded BLAS and the larger initial R heap), and `-R2Cached` rejects it. The original proposal follows for the record. The step needs `--workers 2`, because a single worker takes about twice as long:

```powershell
# param block
  [switch]$R3FullRefit,
# after the R2 steps are appended
if ($R3FullRefit) {
  $steps += @("analysis/tests/r3_full_refit_test.R", "analysis/r3_full_refit.R")
}
# in the step loop, before the generic R branch
} elseif ($step -eq "analysis/r3_full_refit.R") {
  Invoke-RStep -RscriptPath $rscript -Step $step -StepArgs @("--workers", "2")
# in the -R2Cached guard
  if ($ForceDownload -or $R2Refit -or $R2Transfer -or $R3FullRefit) { throw "..." }
```

The cached Python check `python -m unittest analysis.tests.test_r3_full_refit` (or `python -m unittest discover -s analysis/tests -p test_r3_full_refit.py`) needs no R or raw inputs and now runs in `python verify.py` and CI, together with `test_r3_tables.py`. Outside the pipeline, a fresh run takes about 2.5 h of wall time on two workers on this machine, so it should stay opt-in.

## 4. Pilot

On 22 December 2026 the pilot (`--draws 5 --workers 3`, specification before the re-execution rule) ran for 422 s. Each worker peaked at up to 4.3 GiB of working set (12.6 GiB summed over the master and three workers). Another agent's R jobs were running at the same time and free RAM fell to about 1.4 GB. Four of the six fits failed with `cannot allocate vector` or `std::bad_alloc`. The two bootstrap fits that completed took 229 s and 256 s. Only status, reason, seconds and memory were read.

This led to three decisions, all fixed before any comparative output existed:
- The runtime-fault re-execution rule above.
- Freeing the DESeq2 objects earlier, which changes no number.
- Two workers and B = 60. At about 230 s per fit, 61 fits on two workers take about 1.9 h, so the run and its replicate together fit the 3–4 hour budget. In practice fits took a median of 277 s (section 2, Compute).

Earlier, a local test run failed once with `cannot change value of locked binding for '.Generic'` inside `rownames()`. The identical rerun passed with a maximum difference of 0. This matches the intermittent R faults recorded in [R2_REFIT.md](R2_REFIT.md).

## 5. Limitations

- Exploratory and post hoc relative to Round 1. For research use only, with no clinical claim.
- One cohort and one assay. Nothing here tests transport.
- The disagreement between the Harrell estimate and the OOB and .632+ estimates for HYDRA is itself a finding. The preregistered primary estimator is the most favorable of the three for HYDRA.
- The GEO evidence and normal panel are fixed, as described above.
- B = 60 is small for percentile tails.
- Harrell's estimator can be optimistic because about 63% of the evaluated patients are in each bootstrap training set. The .632, .632+ and OOB estimators bracket this.
- P-value gates evaluated on repeated rows are more liberal than on distinct patients. This is how the bootstrap mimics re-running the procedure, but it means the bootstrap world selects more freely than the real one.
- Harrell C depends on the censoring pattern. The Brier score assumes independent censoring.
