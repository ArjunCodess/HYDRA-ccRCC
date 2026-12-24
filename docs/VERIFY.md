# Portable verification

`python verify.py` runs the offline Python checks from the repository root or any other directory. It needs Python 3.10 or newer and only the standard library. CI (`.github/workflows/verify.yml`) runs the same command on Ubuntu 24.04 and Windows Server 2025 on every push and pull request, and asserts Python 3.12.7 on both runners. The verifier performs cached calculations offline and gives its child processes a dead local proxy.

## What a pass means

| Level | What you need | How to check it | What it shows |
| --- | --- | --- | --- |
| Lightweight checkout | the Git files and Python | `python verify.py` | saved tables are consistent with each other and with the committed Python scripts |
| Restored R environment | plus `environment/r4/restore.R` | `Rscript environment/r4/run_r_tests.R` | R code passes synthetic fixtures and checks of committed tables, without raw data |
| Full local reproduction | plus downloaded inputs and the locked model | the opt-in routes of `run_pipeline.ps1` and the Round 4 `run.R` scripts | analyses can be recomputed and compared with the saved tables |

The first line of the check list, `ok mode ...`, says whether local inputs (`data/`, the locked model, Round 3 scores, the project R library) are present. `verify.py` never uses them, so its pass is the first level on every machine. It does not restore artifacts or rerun R.

## Checks, in order

1. **Input hash.** `results/tables/nested_benchmark_predictions.csv` must match the SHA-256 pinned in `verify.py` (computed after normalizing CRLF to LF, so Windows and Linux checkouts agree). Hashes of all `*.py` sources are printed for the record; they are not pinned, because the scripts are expected to change.
2. **Syntax.** Every `*.py` file in the root and under `analysis/` must parse.
3. **Unit tests.** `python -m unittest discover -s analysis/tests` must pass and discover at least one test. New `test_*.py` files are picked up automatically, so CI needs no change; this includes the Round 3 table checks below. `verify.py` runs no R. The R tests that need no raw data run through `environment/r4/run_r_tests.R`, in CI through `.github/workflows/r-tests.yml` (see [R4_ENVIRONMENT.md](R4_ENVIRONMENT.md)); tests that need local data stay in `run_pipeline.ps1`.
4. **Round 4 Python tests.** Each `analysis/tests/r4_*.py` runs as its own script, because the `test_*.py` pattern does not find them. A test whose tables are absent skips itself and is printed as `skip`; a failure or an empty test file stops the run.
5. **Round 4 outputs.** No file matching `results/{tables,figures}/r4_*` may exceed 5,000,000 bytes, and no `r4_*.csv` may contain a TCGA, CPTAC-3, Dartmouth, GEO sample or ICGC donor identifier. This is a pattern scan, not a proof that a table holds aggregates only.
6. **Deterministic regeneration.** `analysis/within_fold.py`, `analysis/risk_audit.py` and `analysis/r2_decision_curve.py` each run twice concurrently as `python analysis/<name>.py` in separate temporary workspaces. Each workspace holds a copy of `analysis/` and the predictions CSV, with `PYTHONHASHSEED=0`. A run fails if it exits nonzero, writes no `results/tables/<name>.csv` or changes its input. The two outputs must be identical, and must equal the committed table after line-ending normalization.

The first failure stops the run with `FAIL ...` and exit status 1. The risk audit squares residuals by multiplication to avoid platform-dependent rounding from floating-point exponentiation. Its CSV writes the three Brier columns to 14 decimal places, while the audit API returns full-precision values and the uncapped reference check retains its absolute tolerance of 10⁻¹².

## Tests on the saved results

Most unit tests use small synthetic inputs. These files check the saved results instead.

- `test_benchmark_agreement.py` recomputes the change in concordance and the three-year Brier metrics for every repeat and strategy from the saved predictions, and compares them with `nested_benchmark_repeat_metrics.csv` at an absolute tolerance of 10⁻¹². It treats each repeat as one fold to match the pooled concordance.
- `test_paired_figure.py` copies `analysis/paired_figure.py` and its three input tables into a temporary repository, runs the script there and compares the results with the saved `paper/paired_audit.tex` and `paper/paired_macros.tex` after line-ending normalization. The script itself stops if the tables no longer support the wording in the main text and supplement, and that also fails the test.
- `test_paired_figure.py` also recomputes the 2.5 and 97.5 percentiles of the three-year Brier change from the 1,000 draws per strategy in `nested_benchmark_patient_bootstrap.csv` and compares them with `nested_benchmark_summary.csv` at an absolute tolerance of 10⁻¹². The percentile rule is R's default (type 7). This confirms the stored bounds follow from the stored draws. It does not rerun the bootstrap.

- `test_r3_tables.py` checks the Round 3 aggregate tables `results/tables/r3_*.csv` without any R fit. It pins each table's header and its LF-normalized SHA-256, scans every cell for patient or sample identifiers (TCGA barcodes, CPTAC-3 case ids, Dartmouth sample columns, GEO sample file names), and recomputes relationships that follow from the tables: the paired concordance difference of every external cell, equality of the bootstrap draws and valid draws, the flow counts, the pre-registered GSE29609 orientation decision rule from the orientation and channel tables, the baseline summaries from the per-repeat metrics and the paired baseline differences. When one of these tables is regenerated on purpose, update its `TABLE_SHA256` entry (the failure message prints the new digest) and, if the columns changed, `SCHEMAS`, in the same change.
- `test_r3_full_refit.py` recomputes every estimator and interval of `r3_full_refit_summary.csv` (apparent, Harrell optimism-corrected, .632, .632+ and out-of-bag) from `r3_full_refit_draws.csv` with the standard library and checks that the tables hold no patient identifiers.
- `test_r3_external_python.py` tests the pure helpers of the Round 3 external scripts (channel arithmetic, Agilent file parsing, download checksums and search-log helpers) with synthetic inputs and no network.

If an audit table changes on purpose, run `python analysis/paired_figure.py` and commit the new `paper/paired_audit.tex` and `paper/paired_macros.tex` with it.

## Round 2 regeneration

From the repository root, run `.\run_pipeline.ps1 -R2Cached` to recompute the decision-curve CSV from saved predictions and regenerate `paper/r2_curve_figure.tex`, `paper/r2_macros.tex` and `paper/r2_results.tex` from saved aggregate tables. Add `-StartAt analysis/r2_curve_figure.py` to rebuild the presentation directly from existing tables. This route requires Python, the saved Round 2 summaries, and the paper generators. It logs the commands and exits after presentation generation.

Use `-R2Refit` and `-R2Transfer` with the standard pipeline to enable stages 53 and 54 independently. With both flags, the pipeline runs the refit and transfer serially before the cached decision curve and presentation. Stage 53 runs with its production defaults and stage 54 runs with no arguments. The standalone refit pilot is `Rscript analysis/53_r2_refit.R --draws 10 --output-dir tmp/r2-refit/pilot` and the transfer smoke test is `Rscript analysis/54_r2_transfer.R --smoke`.

## Round 3 regeneration

The Round 3 analyses are opt-in routes of `run_pipeline.ps1` and are not part of `python verify.py`, which checks the saved aggregate tables only. `-R3FullRefit` runs the selection-aware bootstrap refit (`tests/r3_full_refit_test.R`, then `r3_full_refit.R` with two workers), `-R3Baselines` runs the stage and grade baselines (`tests/test_r3_baselines.R`, then `r3_baselines.R`), and `-R3External` runs the three downloads with `python -I`, `tests/test_r3_external.R`, `r3_external_orientation.R` and `r3_external_run.R`. The external route needs `tmp/r2-transfer/locked_model.rds` from `-R2Transfer` and refuses to start without it. `-R2Cached` rejects all three. The three Round 3 R steps set `LC_ALL=C` and single-threaded BLAS for their process, and the refit and baselines also a larger initial R heap, so the logged command in `results/tables/revision_command_log.csv` shows the environment they ran under. `analysis/r3_external_search.py` is a dated network snapshot and is not in any route. Downloads, patient-level scores, count matrices and per-draw records stay under ignored `tmp/r3-*` directories.

Two properties are tested rather than assumed. The association bootstrap behind the orientation decision retries a draw that raises a transient base-R error on the same resampled indices and stops the run if a draw keeps failing, so no draw is dropped and `valid_draws` in `r3_external_orientation.csv` is 1,000 for every bootstrap row (`tests/test_r3_external.R` injects both a transient and a persistent fault). `r3_external_run.R` stops if any bootstrap in `r3_external_metrics.csv` kept fewer draws than planned.

## Round 4

Round 4 analyses are exploratory and opt-in; each package documents its commands in `docs/R4_<ID>.md`. Their patient-level files and checkpoints stay under ignored `tmp/r4/`, and `.gitignore` also ignores `results/**/r4_*` names used for patient-level or binary output. The `r2_*` and `r3_*` checks above are unchanged.

### Commands

```powershell
python verify.py                                      # offline, includes analysis/tests/r4_*.py
Rscript environment/r4/run_r_tests.R                  # R tests that need no raw data (also in r-tests.yml)
.\run_pipeline.ps1 -SkipInstall -ListSteps -R4Refit   # print the stages and check inputs; runs nothing
.\run_pipeline.ps1 -SkipInstall -R2Transfer -R3FullRefit -R3External -R4Refit -R4Reordering -R4Nulls -R4Metrics -R4Endpoints -R4External -R4Inference
```

The last command recomputes every Round 4 package and the Round 2 and 3 inputs they read. It takes well over a day. The switches can also be given one at a time; the README lists what each needs and roughly how long it takes. Each switch runs the package's `test.R` and `run.R` with `LC_ALL=C` and single-threaded BLAS (the refit and endpoint fits also with a larger initial R heap). `-R4Refit` adds `run.R --draws 500 --workers 2`, `-R4External` first downloads RECA-EU with `python -I`, and `-R4Inference` runs its test after its `run.R`, because the test reads the committed tables. A switch whose input is missing, and not produced earlier in the same command, stops before anything runs. `-R2Cached` rejects all seven.

The R tests that need no raw data run in `.github/workflows/r-tests.yml`; `verify.py` runs no R. The `verify` and `r-tests` workflows passed on Ubuntu 24.04 and Windows Server 2025 at commit `0397b06`; later edits are covered by the CI run of their own commit (see Actions). Tests and analyses that need local data stay in `run_pipeline.ps1` and the package `run.R` scripts.

A note for new R code, from a damaged cache found in WP3: `readRDS` can return data with only a warning ("invalid or incomplete compressed data"). Treat any warning while loading a cache as an error, and check the loaded object against a stored checksum.

## Large and patient-level tracked tables

Eight tracked tables exceed 5,000,000 bytes and several tracked tables hold patient-level rows. All are still tracked. [R4_ARTIFACTS.md](R4_ARTIFACTS.md) records why and what would have to change first.

## Run manifest

Stage 18 writes `results/tables/run_manifest.csv` with contract `artifact-bytes-v1`. For the text paths listed in `.gitattributes`, both the byte count and MD5 are computed after replacing CRLF with LF. The conversion preserves all other bytes, including a UTF-8 BOM, standalone carriage returns, and any final newline. Other paths use their original bytes. Stage 42 applies the same policy to its SHA-256 hashes. Input manifest entries and checkpoint signatures retain their original byte-exact semantics.

Run `Rscript analysis/12_validate_outputs.R --manifest-only` from the repository root to check the run manifest without raw inputs or analysis fits. It reads the manifest with readr, which it takes from the locked library in `environment/R-library` when that folder exists; in a copy without that library, readr must already be on the R library path, for example through `R_LIBS`. You can pass an alternate manifest CSV path after `--manifest-only`. The validator checks the contract, file presence, canonical length and digest, and reports the first changed or missing path. Regenerate an older run manifest with stage 18 after stage 42. The pipeline runs the mixed-ending and content-drift test using the project R library. To run it directly with that library, use `Rscript -e ".libPaths(c('environment/R-library', .libPaths())); source('analysis/tests/test_run_manifest.R')"`.

## Cross-platform reproduction status

A local comparison of the historical risk audit between Linux and Windows with Python 3.12.7 found that 90 of 960 rows differed in `delta_brier`, by tiny floating-point amounts. That comparison was a local reproduction on the maintainers' machines. It is not hosted CI evidence. The risk audit now squares residuals by multiplication and writes the Brier columns to 14 decimal places (see above) to avoid platform-dependent rounding. The `r2_decision_curve.py` effective sample size likewise uses `total * total` in place of exponentiation, which left the aggregate `results/tables/r2_decision_curve.csv` byte-identical in a scratch replay. The `verify` and `r-tests` workflows passed on Ubuntu 24.04 and Windows Server 2025 at commit `0397b06`; later edits are covered by the CI run of their own commit (see Actions).

For hosted release verification, use `gh run list --workflow verify.yml --commit <SHA>` and `gh run view <run-id>` to check both matrix jobs at the integration SHA.

## Scope and limits

- The check shows the committed audit tables follow from the cached predictions and the committed scripts, and the supplementary figure and tables and the numbers quoted in the paper follow from those audit tables and the stored benchmark summary. It does not refit models or validate the predictions themselves.
- When the benchmark is deliberately refit, regenerate the audit tables, then update `INPUT_SHA256` in `verify.py` in the same change.
- Expensive R fits stay in `run_pipeline.ps1`, `rebuild_prediction.ps1` and the R tests.
- CI actions are pinned to major tags, not commit SHAs.

## Testing the checker

`analysis/tests/test_verify.py` builds temporary fixture repositories with stub scripts and runs `verify.py --root <fixture> --input-sha256 <hash>`. Besides a passing fixture and CRLF tolerance, it checks that these fail with a clear message: wrong or changed input, syntax error, failing or missing unit tests, missing script or committed table, stale committed table, script writing no output, nondeterministic output, script modifying its input and a script that exits nonzero. The nondeterministic stub writes a fresh `uuid.uuid4()` value, because `time.time_ns()` can return identical values for concurrent runs on Windows and made the test flaky.
