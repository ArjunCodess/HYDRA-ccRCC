# Portable verification

`python verify.py` runs the offline Python checks from the repository root or any other directory. It needs Python 3.10 or newer and only the standard library. CI (`.github/workflows/verify.yml`) runs the same command on Ubuntu 24.04 and Windows Server 2025 on every push and pull request, and asserts Python 3.12.7 on both runners. The verifier performs cached calculations offline and gives its child processes a dead local proxy.

## Checks, in order

1. **Input hash.** `results/tables/nested_benchmark_predictions.csv` must match the SHA-256 pinned in `verify.py` (computed after normalizing CRLF to LF, so Windows and Linux checkouts agree). Hashes of all `*.py` sources are printed for the record; they are not pinned, because the scripts are expected to change.
2. **Syntax.** Every `*.py` file in the root and under `analysis/` must parse.
3. **Unit tests.** `python -m unittest discover -s analysis/tests` must pass and discover at least one test. New `test_*.py` files are picked up automatically, so CI needs no change. The R tests in `analysis/tests` run in `run_pipeline.ps1` and are not part of CI.
4. **Deterministic regeneration.** `analysis/within_fold.py`, `analysis/risk_audit.py` and `analysis/r2_decision_curve.py` each run twice concurrently as `python analysis/<name>.py` in separate temporary workspaces. Each workspace holds a copy of `analysis/` and the predictions CSV, with `PYTHONHASHSEED=0`. A run fails if it exits nonzero, writes no `results/tables/<name>.csv` or changes its input. The two outputs must be identical, and must equal the committed table after line-ending normalization.

The first failure stops the run with `FAIL ...` and exit status 1. The risk audit squares residuals by multiplication to avoid platform-dependent rounding from floating-point exponentiation. Its CSV writes the three Brier columns to 14 decimal places, while the audit API returns full-precision values and the uncapped reference check retains its absolute tolerance of 10⁻¹².

## Tests on the saved results

Most unit tests use small synthetic inputs. Two files check the saved results instead.

- `test_benchmark_agreement.py` recomputes the change in concordance and the three-year Brier metrics for every repeat and strategy from the saved predictions, and compares them with `nested_benchmark_repeat_metrics.csv` at an absolute tolerance of 10⁻¹². It treats each repeat as one fold to match the pooled concordance.
- `test_paired_figure.py` copies `analysis/paired_figure.py` and its three input tables into a temporary repository, runs the script there and compares the results with the saved `paper/paired_audit.tex` and `paper/paired_macros.tex` after line-ending normalization. The script itself stops if the tables no longer support the wording in the main text and supplement, and that also fails the test.
- `test_paired_figure.py` also recomputes the 2.5 and 97.5 percentiles of the three-year Brier change from the 1,000 draws per strategy in `nested_benchmark_patient_bootstrap.csv` and compares them with `nested_benchmark_summary.csv` at an absolute tolerance of 10⁻¹². The percentile rule is R's default (type 7). This confirms the stored bounds follow from the stored draws. It does not rerun the bootstrap.

If an audit table changes on purpose, run `python analysis/paired_figure.py` and commit the new `paper/paired_audit.tex` and `paper/paired_macros.tex` with it.

## Round 2 regeneration

From the repository root, run `.\run_pipeline.ps1 -R2Cached` to recompute the decision-curve CSV from saved predictions and regenerate `paper/r2_curve_figure.tex`, `paper/r2_macros.tex` and `paper/r2_results.tex` from saved aggregate tables. Add `-StartAt analysis/r2_curve_figure.py` to rebuild the presentation directly from existing tables. This route requires Python, the saved Round 2 summaries, and the paper generators. It logs the commands and exits after presentation generation.

Use `-R2Refit` and `-R2Transfer` with the standard pipeline to enable stages 53 and 54 independently. With both flags, the pipeline runs the refit and transfer serially before the cached decision curve and presentation. Stage 53 runs with its production defaults and stage 54 runs with no arguments. The standalone refit pilot is `Rscript analysis/53_r2_refit.R --draws 10 --output-dir tmp/r2-refit/pilot` and the transfer smoke test is `Rscript analysis/54_r2_transfer.R --smoke`.

## Run manifest

Stage 18 writes `results/tables/run_manifest.csv` with contract `artifact-bytes-v1`. For the text paths listed in `.gitattributes`, both the byte count and MD5 are computed after replacing CRLF with LF. The conversion preserves all other bytes, including a UTF-8 BOM, standalone carriage returns, and any final newline. Other paths use their original bytes. Stage 42 applies the same policy to its SHA-256 hashes. Input manifest entries and checkpoint signatures retain their original byte-exact semantics.

Run `Rscript analysis/12_validate_outputs.R --manifest-only` from the repository root to check the run manifest without raw inputs or analysis fits. It reads the manifest with readr, which it takes from the locked library in `environment/R-library` when that folder exists; in a copy without that library, readr must already be on the R library path, for example through `R_LIBS`. You can pass an alternate manifest CSV path after `--manifest-only`. The validator checks the contract, file presence, canonical length and digest, and reports the first changed or missing path. Regenerate an older run manifest with stage 18 after stage 42. The pipeline runs the mixed-ending and content-drift test using the project R library. To run it directly with that library, use `Rscript -e ".libPaths(c('environment/R-library', .libPaths())); source('analysis/tests/test_run_manifest.R')"`.

## Cross-platform reproduction status

A local comparison of the historical risk audit between Linux and Windows with Python 3.12.7 found that 90 of 960 rows differed in `delta_brier`, by tiny floating-point amounts. That comparison was a local reproduction on the maintainers' machines. It is not hosted CI evidence and does not show that the hosted Ubuntu and Windows jobs pass. The risk audit now squares residuals by multiplication and writes the Brier columns to 14 decimal places (see above) to avoid platform-dependent rounding. The `r2_decision_curve.py` effective sample size likewise uses `total * total` in place of exponentiation, which left the aggregate `results/tables/r2_decision_curve.csv` byte-identical in a scratch replay. Hosted confirmation requires the workflow runs described below.

For hosted release verification, use `gh run list --workflow verify.yml --commit <SHA>` and `gh run view <run-id>` to check both matrix jobs at the integration SHA.

## Scope and limits

- The check shows the committed audit tables follow from the cached predictions and the committed scripts, and the supplementary figure and tables and the numbers quoted in the paper follow from those audit tables and the stored benchmark summary. It does not refit models or validate the predictions themselves.
- When the benchmark is deliberately refit, regenerate the audit tables, then update `INPUT_SHA256` in `verify.py` in the same change.
- Expensive R fits stay in `run_pipeline.ps1`, `rebuild_prediction.ps1` and the R tests.
- CI actions are pinned to major tags, not commit SHAs.

## Testing the checker

`analysis/tests/test_verify.py` builds temporary fixture repositories with stub scripts and runs `verify.py --root <fixture> --input-sha256 <hash>`. Besides a passing fixture and CRLF tolerance, it checks that these fail with a clear message: wrong or changed input, syntax error, failing or missing unit tests, missing script or committed table, stale committed table, script writing no output, nondeterministic output, script modifying its input and a script that exits nonzero. The nondeterministic stub writes a fresh `uuid.uuid4()` value, because `time.time_ns()` can return identical values for concurrent runs on Windows and made the test flaky.
