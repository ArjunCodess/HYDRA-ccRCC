# Portable verification

`python verify.py` runs the offline Python checks from the repository root or any other directory. It needs Python 3.10 or newer and only the standard library. CI (`.github/workflows/verify.yml`) runs the same command on every push and pull request, on Ubuntu 24.04 with Python 3.12.7, and asserts the version before running. No R fit, download or network access is involved, and the child processes get a dead local proxy so an accidental download fails.

## Checks, in order

1. **Input hash.** `results/tables/nested_benchmark_predictions.csv` must match the SHA-256 pinned in `verify.py` (computed after normalizing CRLF to LF, so Windows and Linux checkouts agree). Hashes of all `*.py` sources are printed for the record; they are not pinned, because the scripts are expected to change.
2. **Syntax.** Every `*.py` file in the root and under `analysis/` must parse.
3. **Unit tests.** `python -m unittest discover -s analysis/tests` must pass and discover at least one test. New `test_*.py` files are picked up automatically, so CI needs no change. The R tests in `analysis/tests` run in `run_pipeline.ps1` and are not part of CI.
4. **Deterministic regeneration.** `analysis/within_fold.py` and `analysis/risk_audit.py` each run twice, four runs concurrently, as `python analysis/<name>.py` in separate temporary workspaces. Each workspace holds a copy of `analysis/` and of the predictions CSV only, with `PYTHONHASHSEED=0`. A run fails if it exits nonzero, writes no `results/tables/<name>.csv` or changes its input. The two outputs must be identical, and must equal the committed table after line-ending normalization.

The first failure stops the run with `FAIL ...` and exit status 1.

## Tests on the saved results

Most unit tests use small synthetic inputs. Two files check the saved results instead.

- `test_benchmark_agreement.py` recomputes the change in concordance and the three-year Brier metrics for every repeat and strategy from the saved predictions, and compares them with `nested_benchmark_repeat_metrics.csv` at an absolute tolerance of 10⁻¹². It treats each repeat as one fold to match the pooled concordance.
- `test_paired_figure.py` copies `analysis/paired_figure.py` and its three input tables into a temporary repository, runs the script there and compares the results with the saved `paper/paired_audit.tex` and `paper/paired_macros.tex` after line-ending normalization. The script itself stops if the tables no longer support the wording in the main text and supplement, and that also fails the test.
- `test_paired_figure.py` also recomputes the 2.5 and 97.5 percentiles of the three-year Brier change from the 1,000 draws per strategy in `nested_benchmark_patient_bootstrap.csv` and compares them with `nested_benchmark_summary.csv` at an absolute tolerance of 10⁻¹². The percentile rule is R's default (type 7). This confirms the stored bounds follow from the stored draws. It does not rerun the bootstrap.

If an audit table changes on purpose, run `python analysis/paired_figure.py` and commit the new `paper/paired_audit.tex` and `paper/paired_macros.tex` with it.

## Scope and limits

- The check shows the committed audit tables follow from the cached predictions and the committed scripts, and the supplementary figure and tables and the numbers quoted in the paper follow from those audit tables and the stored benchmark summary. It does not refit models or validate the predictions themselves.
- When the benchmark is deliberately refit, regenerate the audit tables, then update `INPUT_SHA256` in `verify.py` in the same change.
- Expensive R fits stay in `run_pipeline.ps1`, `rebuild_prediction.ps1` and the R tests.
- CI actions are pinned to major tags, not commit SHAs.

## Testing the checker

`analysis/tests/test_verify.py` builds temporary fixture repositories with stub scripts and runs `verify.py --root <fixture> --input-sha256 <hash>`. Besides a passing fixture and CRLF tolerance, it checks that these fail with a clear message: wrong or changed input, syntax error, failing or missing unit tests, missing script or committed table, stale committed table, script writing no output, nondeterministic output, script modifying its input and a script that exits nonzero.
