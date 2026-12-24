# Reproducible environment and CI (Round 4, WP8)

Research use only. This package is engineering: it computes no scientific result and uses no random numbers (seed 2026122308 is reserved and unused).

**Container validation is intentionally out of scope.** The repository ships no Dockerfile or other container files, by the owner's decision of 2026-12-23. This replaces the container item in the frozen WP8 specification. Cross-platform checks come from the Ubuntu and Windows CI jobs.

## What is pinned

| Item | Pin | Source of truth |
|---|---|---|
| R | 4.6.1 | `renv.lock`, `environment/r4/common.R`, workflow |
| Bioconductor | 3.23 | `renv.lock` |
| R packages | 243 exact versions | `renv.lock`, generated from the installed library |
| CRAN repository | Posit snapshot of 2026-07-24 | `environment/r4/common.R` |
| Python packages | `pypdf` 6.10.2, plus `typing_extensions` 4.15.0 below Python 3.11 | `requirements-lock.txt`, with SHA-256 hashes |
| Test packages | the subset in `environment/r4/test-packages.txt` and their dependencies (91 packages) | same `renv.lock` |

The 243 lock entries and the 15 packages that ship with R (14 base packages and `translations`) are the 258 rows of `environment/package_versions.csv`, which matched the installed library exactly.

About 30 Bioconductor packages in the working library were binaries from r-universe. The lock names Bioconductor as their source, so a restore gets the same version numbers, not byte-identical builds.

`pypdf` is the only third-party Python import (`analysis/43_review_pdf_audit.py`). ReportLab appears in `environment/review_tool_versions.txt` for an earlier figure export; no current script imports it, so it is not locked.

Not pinned: the operating system, system libraries, BLAS, MiKTeX, the Chrome export of the overview figure and Poppler. CI runs Python 3.12.7 for `verify.py`; the working installation is Python 3.14.0.

## Restore on Windows

1. Install R 4.6.1 from CRAN. The commands below assume `Rscript` is on `PATH`; otherwise use `"C:\Program Files\R\R-4.6.1\bin\Rscript.exe"`.
2. Rtools45 was not needed on 2026-12-23. Install it if a restore stops with `'make' not found` (see the limits below).
3. From the repository root:

```powershell
Rscript environment/r4/restore.R                 # all 243 packages into environment/R-library
python -m venv tmp/venv
tmp/venv/Scripts/python -m pip install --require-hashes -r requirements-lock.txt
Rscript analysis/00_check_environment.R          # compares all 258 recorded versions
python verify.py
Rscript environment/r4/run_r_tests.R
```

`restore.R` downloads renv 1.3.1 into `tmp/r4/environment/toollib`, so renv is not part of the project library. It stops unless R is 4.6.1 and every restored version matches the lock. Use `--library DIR` to restore elsewhere and leave a working library untouched. In PowerShell, set `$env:PYTHONIOENCODING = 'utf-8'` before `python verify.py` if the console reports an encoding error.

After a restore, run the pipeline with `.\run_pipeline.ps1 -SkipInstall`; its install step fetches current versions of anything missing.

There is deliberately no `.Rprofile` or `renv/activate.R`. Activating renv on startup would change the library path of every existing run.

## Restore on Linux

Install a compiler toolchain and the libraries listed in `.github/workflows/r-tests.yml`, then run `Rscript environment/r4/restore.R`. Bioconductor packages compile from source. A full restore needs more system libraries than the test subset (graphics and font headers, for example). Only the test subset is exercised by the workflow, and neither has been run on Linux yet.

## Tests and CI

```
Rscript environment/r4/run_r_tests.R
```

The workflow `.github/workflows/r-tests.yml` runs this after `restore.R --tests` on `ubuntu-24.04` and `windows-2025`. By default the runner copies the files Git would commit into a temporary directory and tests them there, so `data/` and `tmp/` are absent locally just as on CI. It sets `R3_SKIP_LOCAL=1`, `R4_SKIP_LOCAL=1` and the C locale. It runs:

- synthetic R tests (identity and endpoints, frozen normalization, nested benchmark, null checkpointing, run manifest, Round 2 refit and transfer, Round 3 refit, baselines and external);
- consistency checks of committed tables and paper macros (limitations, plate sensitivity, candidate ledger);
- every `analysis/r4/*/test.R`, `analysis/tests/r4_*.R` and `analysis/tests/r4_*.py`, found automatically.

A new R test outside the `r4_` prefix stops the runner until it is listed there. A new Round 4 test must pass without local data, and any package it loads must be in `test-packages.txt`. `--in-place` runs in the checkout instead, so sections that find local data run too. Analyses on raw data stay opt-in through `run_pipeline.ps1`.

`Rscript analysis/r4/environment/test.R` checks that the lock, the installed versions behind the tests, the Python hashes and the workflow agree. The runner includes it.

## Update a pin

Install the new version into `environment/R-library`, update `environment/package_versions.csv`, then run `Rscript environment/r4/make_lock.R`. Move the snapshot date in `common.R` with it. For Python, take the hashes of every file of the new release from PyPI.

## Validation on 2026-12-23 (Windows 10, R 4.6.1)

| Check | Result |
|---|---|
| `make_lock.R` run twice | byte-identical locks |
| Full restore into an empty library | 243 of 243 versions; five packages installed from source, none needing a compiler |
| `00_check_environment.R` on that library | 258 recorded versions match |
| Test-subset restore into an empty library | 91 of 91 versions |
| Test runner on the subset library, the full library and the working library | all test files passed (20 at the time) |
| Hash-locked `pip install` in a new virtualenv | installed; a tampered hash was rejected; installed `pypdf` files equal the pinned wheel |
| Workflow | parsed as YAML; `actionlint` 1.7.7 reported nothing (shellcheck and pyflakes passes off) |

Hosted CI: The `verify` and `r-tests` workflows passed on Ubuntu 24.04 and Windows Server 2025 at commit `0397b06`; later edits are covered by the CI run of their own commit (see Actions).

Not validated:

- **Linux.** No restore or test run on Linux.
- **A second Windows machine.** The restores ran on the machine that holds the working library, into empty libraries with their own renv cache.

## Limits

- The Windows restore depends on third-party repositories keeping old builds. `DESeq2`, `BiocParallel`, `apeglm` and `fgsea` had Windows binaries only in the current Bioconductor 3.23 release, not in the dated snapshot. When Bioconductor replaces one of those versions, the restore builds it from source and needs Rtools45.
- `renv.lock` records versions, not file hashes, for R packages.
