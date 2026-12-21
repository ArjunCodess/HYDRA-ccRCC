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
