# Paired decision curves on fixed three-year risks

This exploratory Round 2 analysis compares the six saved strategies, plus treat-all and treat-none references, with decision-curve net benefit at day 1,095. It reads the cached out-of-fold `risk3` values, so no model is refit. It was designed after the Round 1 results were known, adds no selection gate, and does not change the historical HYDRA selection rule or acceptance criterion. It is for research use only. The thresholds are illustrative analytic scenarios, and the analysis recommends no threshold, intervention, or clinical action.

## Method

The analysis reads [nested_benchmark_predictions.csv](../results/tables/nested_benchmark_predictions.csv) through the shared `read_predictions` function in [risk_audit.py](../analysis/risk_audit.py). The six arms (clinical, de_only, hydra, matched_control, ridge_eligible, and survival_only) each use `risk3`. The 31,020 prediction rows cover 517 patients, 10 repeats and 6 arms. Their normalized SHA-256 is `53fae4c4e74774b7e75aa082bf8df4b88a1aa64f9bdf5fdb930a226fd35a931e`.

- **Thresholds.** Frozen before the run at 0.05, 0.10, 0.15, 0.20, 0.25 and 0.30. A patient is flagged when `risk3 >= p`, so a risk exactly equal to the threshold is flagged. Thresholds were not chosen from the curves.
- **Net benefit.** `[sum(w * TP) - p/(1 - p) * sum(w * FP)] / n`. Here TP is a flagged patient who died by day 1,095, FP is a flagged patient observed alive past day 1,095, and `n` counts every patient, including zero-weight patients. Treat-all flags everyone and treat-none flags no one, so treat-none is exactly 0.
- **Censoring weights.** Same convention as the [risk audit](RISK_AUDIT.md). The censoring Kaplan–Meier curve treats censoring as the event. Deaths through day 1,095 get `1/G(t-)` (at tied times both curves use the risk set just before that time), patients followed past day 1,095 get `1/G(1095)`, and patients censored at or before day 1,095 get zero. The weights depend only on outcomes, so every arm, repeat, treat-all and treat-none share them. The weight sample is the whole 517-patient cohort, not clinical-risk groups.
- **Repeats.** Net benefit is calculated per repeat and averaged with equal weight. Because the weights are identical across repeats, the code averages each patient's repeat-level flags first, which gives the same result by linearity.
- **Contrasts.** `delta_net_benefit` is arm minus clinical. Positive favors the arm on this metric. Treat-all and treat-none also receive a contrast against clinical.
- **Uncertainty.** A paired patient bootstrap with 1,000 draws and seed `2026122103`. Each draw resamples 517 patient IDs with replacement, using the draw's multiplicities for every arm and repeat, and refits the censoring Kaplan–Meier curve and the weights on that draw. Intervals are the 2.5th and 97.5th percentiles (linear interpolation between order statistics, as R's default `quantile`). They are pointwise per threshold and arm, without multiplicity adjustment, and condition on the saved predictions.
- **Cap-10 sensitivity.** Rows with `weight_cap = 10` truncate raw weights at 10 in both the point estimate and every draw, keeping `n` as the denominator. The largest raw weight in the full cohort is 1.370, and the cap-10 rows equal the uncapped rows to the written precision, so the cap did not bind for the point estimates. The cap-10 bootstrap intervals also equal the uncapped intervals to the written precision, so the sensitivity changed no reported value.
- **Support.** The CSV reports `n`, `events_by_horizon`, `followed_past_horizon`, `censored_by_horizon`, `censor_survival_at_horizon`, `max_raw_weight`, `weights_truncated`, `effective_sample_size` (Kish, over positive weights), `zero_weight_patients`, `fraction_treated` with bootstrap interval, `valid_draws`, `valid_fraction` and `status`. A draw is valid when its censoring survival at day 1,095 is positive and either someone in the draw is followed to day 1,095 or the event Kaplan–Meier risk has reached one (the risk-audit support rule). Estimates are never extrapolated. If the point estimate is unsupported, `status` is `unsupported_point_estimate`, and if fewer than 95% of draws are valid it is `insufficient_valid_draws`. In both cases the affected estimates or intervals are blank.

## Reproduce

Run from the repository root with Python 3.10 or newer and the standard library only.

```powershell
python -m unittest discover -s analysis/tests -p test_r2_decision_curve.py
python analysis/r2_decision_curve.py
python analysis/r2_curve_figure.py
python -m unittest discover -s analysis/tests -p test_r2_curve_figure.py
```

The script writes [r2_decision_curve.csv](../results/tables/r2_decision_curve.csv) with 96 aggregate rows (6 thresholds × 8 arms × 2 weight settings) and no patient-level data. Floats are written rounded to 12 decimal places with `\n` line endings. `--draws`, `--seed`, `--input` and `--output` override the defaults for smoke runs, and the defaults give the committed table. Bootstrap indices use `random.Random(seed).random()`, whose sequence is stable across platforms and Python versions.

The figure generator reads the aggregate CSV and writes [r2_curve_figure.tex](../paper/r2_curve_figure.tex). The supplement can include it with `\input{r2_curve_figure}` when building from `paper/`, and refer to it with `\ref{fig:r2-decision-curve}`. The figure test regenerates the LaTeX from the CSV and checks it against the saved artifact.

## Verified run

The decision-curve table was generated on 2026-12-21 with Python 3.14.0 on Windows 10 against `a6db01f` plus uncommitted sibling work.

| Check | Result |
| --- | --- |
| `python -m unittest discover -s analysis/tests -p test_r2_decision_curve.py` | 21 tests passed, including hand-calculated censored examples, the weights and net benefit cross-checked against `risk_audit.horizon_outcomes` on the cached predictions, bootstrap-with-multiplicities equal to the expanded sample, and a null paired contrast of exactly zero |
| `python analysis/r2_decision_curve.py`, run twice | Byte-identical outputs. SHA-256 `d8e2e20198a22448345944864c0667604867d5bf8029ab2eb31438a47c53503f` |
| Runtime and memory | About 8 s elapsed and 46 MiB peak resident memory per run, with no scratch beyond a 23 KB comparison copy in ignored `tmp/r2-dc/` |

Cohort support in the full sample: 517 patients, 108 deaths by day 1,095, 287 followed past it, 122 censored at or before it (zero weight), censoring survival at day 1,095 of 0.7299, maximum raw weight 1.370, and an effective sample size of 392.0. All 96 rows have status `ok`, and every row has 1,000 of 1,000 valid draws.

## Results

Net benefit in IPCW event-equivalent units per patient, mean of 10 repeats. Intervals are pointwise 95% fixed-fit percentile intervals. The last column shows the repeat-averaged share of patients flagged at each threshold.

| Threshold | Clinical NB [95% CI] | Treat-all NB | HYDRA − clinical [95% CI] | Ridge eligible − clinical [95% CI] | Share flagged: clinical / HYDRA / ridge |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.05 | 0.1996 [0.1590, 0.2423] | 0.1993 | +0.0018 [+0.0004, +0.0031] | +0.0017 [+0.0007, +0.0029] | 0.975 / 0.936 / 0.948 |
| 0.10 | 0.1685 [0.1279, 0.2120] | 0.1548 | −0.0029 [−0.0110, +0.0042] | +0.0029 [−0.0026, +0.0079] | 0.753 / 0.683 / 0.703 |
| 0.15 | 0.1326 [0.0963, 0.1727] | 0.1051 | +0.0067 [−0.0006, +0.0152] | +0.0120 [+0.0023, +0.0227] | 0.533 / 0.518 / 0.504 |
| 0.20 | 0.1162 [0.0795, 0.1560] | 0.0492 | +0.0022 [−0.0090, +0.0140] | +0.0099 [−0.0020, +0.0222] | 0.415 / 0.396 / 0.392 |
| 0.25 | 0.1042 [0.0690, 0.1443] | −0.0142 | +0.0016 [−0.0106, +0.0131] | +0.0077 [−0.0052, +0.0209] | 0.330 / 0.305 / 0.317 |
| 0.30 | 0.0880 [0.0526, 0.1267] | −0.0866 | −0.0018 [−0.0168, +0.0134] | +0.0103 [−0.0060, +0.0278] | 0.262 / 0.245 / 0.259 |

Of the 30 non-reference arm-by-threshold contrasts against clinical, 4 have 95% intervals that exclude zero: HYDRA, ridge eligible and survival only at 0.05, and ridge eligible at 0.15. The estimates are small and near the clinical curve, with no multiplicity adjustment across the 30 pointwise intervals. The 0.05 threshold sits very close to treat-all, where clinical flags 97.5% of patients, so those contrasts are weakly informative about discrimination. At the other thresholds the HYDRA contrast intervals include zero, with point estimates of mixed sign, and the HYDRA and ridge-eligible contrasts are not an independently confirmed improvement. Treat-all is below clinical at every threshold, and the gap widens as the threshold rises. The results for the remaining strategies (de_only, matched_control, survival_only) are in the CSV. Cap-10 rows equal these rows.

## Limitations

- **Retrospective and exploratory.** The analysis was specified after Round 1 results were known, and the predictions come from a benchmark whose selection rule and acceptance criterion are unchanged.
- **Fixed-fit intervals.** The intervals omit uncertainty from model fitting, feature selection, and cross-validation split assignment. Each bootstrap draw resamples patients jointly across all repeats to preserve their dependence.
- **Miscalibrated risks.** Net benefit can be estimated for the saved flag rule even when `risk3` is miscalibrated. The [risk audit](RISK_AUDIT.md) documents underestimation in the highest clinical-risk third, so a cutoff on `risk3` may fail to represent the intended absolute-risk threshold. This analysis uses the saved risks directly. A calibration extension would need to fit each calibrator within its outer training set and apply it only to that fold's disjoint test patients. Splitting the pooled out-of-fold table cannot establish that separation.
- **Censoring.** The IPCW estimate assumes censoring is independent of outcome given the cohort-wide Kaplan–Meier model, which is untested, and uses no covariate-dependent censoring model.
- **Single cohort and time point.** One TCGA cohort, one horizon, six illustrative thresholds, and no external validation. Net benefit values refer to this cohort's weighting and flag rule only. They are not a statement about clinical decisions, benefits, harms or treatment, and thresholds are not mapped to any real decision.
