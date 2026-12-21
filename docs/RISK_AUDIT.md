# Three-year absolute-risk audit

The audit compares the six strategies on the same held-out patients, outcomes, and folds within each repeat. At 1,095 days, HYDRA's mean paired Brier difference versus clinical was −0.00102 overall, with a stored 95% patient bootstrap interval of [−0.00813, +0.00579] that spans zero. HYDRA's mean predicted risk was 0.75 percentage points below the overall Kaplan–Meier event estimate, compared with 0.41 points below for clinical.

## Why it was added

The benchmark reports one three-year Brier change and one calibration slope per strategy. A Brier score combines discrimination and calibration, and a cohort average can cancel errors of opposite sign. This audit reports the calibration gap directly, within thirds of clinical predicted risk, and pairs each Brier change with the clinical model using the same patients, folds, and censoring weights. Fixing the groups by the clinical model keeps them identical for every strategy.

Censoring-weighted Brier scores and grouped calibration are established methods, and no new estimator is claimed. [Verified sources](REVIEW_SOURCE_VERIFICATION.md) are listed separately. The audit is retrospective. It was specified after the benchmark results were known, adds no selection gate, and is for research use only.

## Reproduce

Run from the repository root with Python 3.10 or newer and the standard library. The Python audit uses fixed predictions and is deterministic.

```powershell
python -m unittest discover -s analysis/tests
python analysis/risk_audit.py
python analysis/risk_audit.py --reference results/tables/nested_benchmark_repeat_metrics.csv
```

The CLI reads [nested_benchmark_predictions.csv](../results/tables/nested_benchmark_predictions.csv) and writes [risk_audit.csv](../results/tables/risk_audit.csv). It exports aggregate rows by repeat, clinical risk group, strategy, and weight cap. The optional reference check compares uncapped overall Brier, clinical Brier, and their difference against all 60 stored repeat-strategy rows at an absolute tolerance of 10⁻¹². The benchmark R code uses day minus one for event weights and floors the censoring survival at 0.01. This audit uses the exact left limit and uncapped weights for its primary calculation. The stored day-scale predictions give the same overall scores at the stated tolerance.

The overall interval comes from `patient_bootstrap_brier_ci_low` and `patient_bootstrap_brier_ci_high` in [nested_benchmark_summary.csv](../results/tables/nested_benchmark_summary.csv). The [benchmark script](../analysis/31_nested_selection_benchmark.R) used 1,000 draws with seed `RESAMPLING$seed + 31L` (`20260756` with the [configured base seed](../analysis/00_config.R)). Each draw resampled patient IDs once, applied the same sample across strategies and repeats, and averaged the paired Brier differences across repeats. The interval uses the 2.5th and 97.5th percentiles of those differences and is conditional on the saved predictions.

## Calibration and censoring

The low and middle group boundaries are the clinical risks at ordered ranks ⌈n/3⌉ and ⌈2n/3⌉ within each repeat. Patients tied at a boundary stay together in the lower group. All strategies use the same group assignments. An empty group produces no rows. The calibration gap is mean predicted risk minus the observed event risk, estimated as one minus Kaplan–Meier event survival at day 1,095. A positive gap means the group's mean prediction exceeds its estimated event risk.

The censoring Kaplan–Meier curve is fitted once within each repeat and group by treating censoring as the event. Deaths through day 1,095 receive inverse censoring survival immediately before death. Patients followed past day 1,095 receive inverse censoring survival at the horizon. Patients censored on or before the horizon receive zero weight. At tied times, both Kaplan–Meier curves use the risk set immediately before that time. The Brier score averages weighted squared errors over every patient in the group, including those with zero weight. The paired difference averages the weighted strategy loss minus clinical loss for each patient using those same weights. Negative differences favor the strategy on this metric.

The table records the counts in each outcome category, censoring survival at the horizon, maximum raw weight, and number of weights changed at caps of 5, 2, and 1.5. Capping changes the weight, with the group size still used as the denominator. The calibration calculation is identical across caps. A group has `ipcw_supported = 1` when censoring survival at the horizon is positive and either follow-up reaches the horizon or estimated event survival has already reached zero. The flag checks whether the audit can report estimates. A group can pass with few or even zero events, so event counts still matter for interpreting the estimates. When the flag is zero, the observed-risk, calibration-gap, and Brier fields are blank, and the CSV still reports predicted means and support counts.

## Stored prediction results

All 10 repeats had 517 patients, with 173 in the low group and 172 each in the middle and high groups. Every group passed the IPCW support check, but the low group had only 6 to 11 deaths by day 1,095 per repeat, versus 18 to 27 in the middle group and 75 to 80 in the high group. With so few low-group events, its calibration gaps and paired Brier differences warrant cautious interpretation.

Censoring survival was 0.730 overall and ranged from 0.640 to 0.864 across groups and repeats. The maximum raw weight was 1.562. Caps of 5 and 2 never bound, and the cap of 1.5 bound only in the low group, where it changed 103 to 110 weights in nine repeats and moved the mean HYDRA difference from +0.000877 to +0.000852. The caps therefore probe weight sensitivity only in those nine low-group rows per strategy.

Mean uncapped paired Brier differences across the ten repeats are shown below. Each repeat receives equal weight.

| Strategy | Overall | Low clinical risk | Middle clinical risk | High clinical risk |
| --- | ---: | ---: | ---: | ---: |
| Clinical | 0.000000 | 0.000000 | 0.000000 | 0.000000 |
| DE only | +0.002508 | +0.000366 | −0.000302 | +0.006762 |
| HYDRA | −0.001019 | +0.000877 | −0.001982 | −0.001391 |
| Matched control | −0.000564 | −0.000165 | −0.001146 | −0.000336 |
| Ridge eligible | −0.006240 | −0.000106 | −0.007170 | −0.011289 |
| Survival only | +0.002859 | +0.003279 | −0.000822 | +0.005755 |

For clinical and HYDRA, respectively, mean calibration gaps were +2.53 and +2.45 percentage points in the low group, +1.59 and +1.28 in the middle group, and −3.00 and −3.65 in the high group. For ridge they were +2.41, +0.97, and −1.33. The high-group gap was negative for every strategy, including clinical, in all ten repeats, so mean predicted risk there was below the Kaplan–Meier estimate. Overall gaps were smaller than one point in size for every strategy because errors in the lower and upper groups partly cancel. The CSV gives the corresponding predicted means, observed risks, and gaps for every strategy.

These descriptive estimates are conditional on the existing cohort, fitted models, and splits. Group-level uncertainty intervals are unavailable. The same patients recur across repeats and group membership can change with the clinical predictions, so the repeat estimates are dependent. The risk groups use cohort-relative thresholds, and group means can conceal miscalibration within groups. The Kaplan–Meier and IPCW estimates rely on independent censoring within the evaluated cohort or group. Independent censoring remains untested, as do refitting uncertainty, external calibration, and clinical utility.
