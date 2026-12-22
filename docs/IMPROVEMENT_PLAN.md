# HYDRA improvement plan

The published workflow pools out-of-fold scores across models trained on different folds. Cox scores can differ by arbitrary offsets. Test whether the apparent gain survives comparison only within the same fitted model. Separately examine absolute risk and disagreement with clinical predictions. Both are retrospective exploratory audits on fixed predictions, conditional on the fitted splits. Leave the primary estimand and historical results intact.

## A. Within-fold ranking (analysis/within_fold.py, analysis/tests/test_within_fold.py, results/tables/within_fold.csv, docs/WITHIN_FOLD.md)

Compare every nested benchmark strategy with clinical using within-fold comparable pairs. Decompose gains into corrections and harms. Require matched patients, outcomes and splits, explicit ties and a paired patient bootstrap across repeats with a fixed seed. Verify by hand examples, fold-offset invariance and running python analysis/within_fold.py.

## B. Absolute risk (analysis/risk_audit.py, analysis/tests/test_risk_audit.py, results/tables/risk_audit.csv, docs/RISK_AUDIT.md)

Contrast three-year calibration and paired IPCW Brier changes against clinical across strategies and clinical risk groups. Report censoring support and sensitivity to weight truncation. Verify hand calculations, censoring boundaries and python analysis/risk_audit.py.

## C. Portable verification (verify.py, .github/workflows/verify.yml, analysis/tests/test_verify.py, docs/VERIFY.md, .gitignore)

Provide one offline command with pinned Python CI, source hashes, syntax checks, synthetic tests and deterministic regeneration checks for A and B. Verify python verify.py and deliberate failures in temporary fixtures. Keep expensive R fits separate.

## Integration and follow-up (lead owns remaining paths)

Document commands, seeds, provenance and conditional interpretation in README and supplement, add a generated comparison figure and check against stored metrics. Run R tests, cached pipeline, Python audits and paper build. Retain the package snapshot and verify cached input hashes. Keep clinical, DE-only, survival-only, matched control and ridge comparisons paired. Treat all new contrasts as exploratory with pointwise intervals, no new selection gates or significance claims. Existing BH screens do not correct post-selection inference.

Before claiming generalization, freeze preprocessing, endpoint, risk horizon and clinical covariates, audit patient overlap and hold out entire sites or plates before any screening. Repeat selection inside training sets and report paired differences with refitting uncertainty. Use an untouched external cohort with outcome and censoring support, compare original and independently recalibrated risks separately and account for platform mapping failures. Previously inspected cohorts cannot serve as confirmation. Investigate source and purity alongside selection frequency before assigning biological meaning. Clinical benefit requires an agreed intervention and threshold plus prospective evaluation. These data-dependent studies remain future work.

## Status, 2026-12-22

Round 1 is below. Round 2 followed it, and its plan, results and status are in [IMPROVEMENT_PLAN_R2.md](IMPROVEMENT_PLAN_R2.md). The Round 2 analyses are exploratory, leave the Round 1 conclusions and the acceptance criterion unchanged, and do not establish clinical utility.

| Item | State | Evidence |
| --- | --- | --- |
| A. Within-fold ranking | Done | `results/tables/within_fold.csv`, 1,000 draws with seed 20260778, from `python analysis/within_fold.py` |
| B. Absolute risk | Done | `results/tables/risk_audit.csv`, no random draws, from `python analysis/risk_audit.py --reference results/tables/nested_benchmark_repeat_metrics.csv` |
| C. Portable verification | Implemented, hosted result pending | `python verify.py` and `.github/workflows/verify.yml`. GitHub Actions run 50828118967 on `a6db01f` failed when the regenerated `risk_audit.csv` was compared with the committed table. Round 2 added LF attributes, a canonical run-manifest contract, multiplication-based squared errors with fixed 14-decimal Brier output, and an Ubuntu plus Windows matrix ([VERIFY.md](VERIFY.md)). The cause of the hosted failure is not confirmed, and the matrix has not yet been observed passing on the integration commit. |
| Generated comparison for the paper | Done | `python analysis/paired_figure.py` writes `paper/paired_macros.tex` and `paper/paired_audit.tex` |
| README, protocol, method notes, main text and supplement | Done | Claims A1 to A4 and R2 in `paper/claim_evidence.csv` |
| Cached pipeline, final paper build and provenance refresh | Tracked separately | Exit statuses in `docs/REVIEW_VALIDATION.md` |
| Fresh refit of the nested benchmark for this work | TODO | The audits use saved predictions, and the pipeline reuses matching benchmark checkpoints |
| Bootstrap intervals for group-specific calibration gaps and Brier changes | TODO | None computed |
| ClearCode34 interval on the per-repeat estimand, and paired audits of that arm | TODO | `analysis/32_published_signature_benchmark.R` ranks all repeats together in its bootstrap |
| Refitting uncertainty for a reduced ridge model | Done in Round 2 | [R2_REFIT.md](R2_REFIT.md): 249 of 250 patient-bootstrap refits, percentile ranges only. This is not a refit of HYDRA or of the benchmark ridge arm. |
| Cross-platform score transfer and decision curves on saved risks | Done in Round 2 | [R2_TRANSFER.md](R2_TRANSFER.md) and [R2_DECISION_CURVE.md](R2_DECISION_CURVE.md). Both are exploratory, use previously inspected cohorts or saved predictions, and recommend no clinical action. |
| Full selection-aware HYDRA refit, held-out sites or plates, untouched external cohort, recalibration, prospective evaluation | TODO | Described above as future work |

### Findings

- HYDRA's within-fold change is +0.0076 (95% interval −0.0066 to +0.0212) with 6,316 corrections and 5,502 harms. Its direction is unresolved, and the one-gene criterion still fails on the unchanged pooled estimand.
- The ridge gain persists within folds at +0.0259 (+0.0103 to +0.0409). It is not explained by comparisons across fold models. Round 1 tested no external cohort. Round 2 applied a separate TCGA-trained score to two previously inspected cohorts, with results mixed (see below).
- Survival-only selection reordered 12.6% of comparable pairs for a net change of −0.0001.
- In the highest clinical-risk third, mean predicted three-year risk was below the Kaplan–Meier estimate for every model, by 3.00 points for clinical, 3.65 for HYDRA and 1.33 for ridge.
- All five overall Brier intervals include zero.
- Round 2 (exploratory, see [IMPROVEMENT_PLAN_R2.md](IMPROVEMENT_PLAN_R2.md)): in a reduced refit, ridge minus clinical Harrell C averaged +0.0166 with a percentile range of −0.0127 to +0.0410 (249 valid draws). In E-MTAB-1980 the paired change was +0.0349 with an interval of −0.0060 to +0.0773, and in the GSE29609 assay-mismatch stress test, as deposited, it was −0.1670. **Superseded by Round 3:** the GSE29609 values as deposited appear sign-inverted ([R3_EXTERNAL.md](R3_EXTERNAL.md)). The -0.1670 is an as-deposited number only; with the inferred sign reversal the same Round 2 score changes concordance by +0.0550 (-0.0323 to +0.1409), and the assay-mismatch reading is withdrawn. Decision-curve contrasts against clinical were small, with 4 of 30 intervals excluding zero. These results do not establish transportability or clinical utility.
