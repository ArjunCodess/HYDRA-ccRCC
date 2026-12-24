# Round 4, WP9: artifact hygiene

Research use only. This package is engineering: it computes no scientific result and uses no random numbers (seed 2026122309 is reserved and unused). Dated 2026-12-23, against commit `8433d46` plus the uncommitted Round 4 work.

**Summary.** 489 untracked or ignored files (677,904,971 bytes) were deleted. No tracked file was deleted or removed from the index. The eight tables over 5,000,000 bytes and the patient-level tables stay tracked, so the specification's packaging and untracking step is **not done**; the reasons are below.

## Deleted files

Before deleting, each name was searched for again in tracked files, untracked Round 4 files and the scripts under `tmp/r4/`. None of the deleted paths was tracked, and the script refuses a tracked path (`tmp/cleanup/delete.py`, local only). Free space on C: went from 10,450,325,504 to 11,128,229,888 bytes.

| Path | Files | Bytes | Why it was unused |
| --- | --- | --- | --- |
| `data/processed/tcga_kirc_deseq2_dds.rds` | 1 | 653,519,266 | Written by `analysis/04_deg_tcga.R:55`; no code reads it. Not in `input_manifest.csv`. Stage 04 rebuilds it. |
| `paper/qa_render/` | 257 | 17,555,983 | Visual QA renders and a headless browser profile. `analysis/45_evidence_overview.py` creates the folder again for its own temporaries. |
| `.mypy_cache/` | 18 | 5,431,525 | Tool cache. |
| `data/processed/*.log` | 158 | 573,286 | No file names any of them. Command statuses are in the tracked `revision_command_log.csv`. |
| `data/processed/` ad hoc scripts, page images, text dump and frozen benchmark plan | 14 | 445,296 | Only `frozen_benchmark_plan.{R,csv}` are named, by `rebuild_prediction.ps1`, which writes them before reading them. |
| `__pycache__/` under `analysis/` | 21 | 304,069 | Python bytecode. |
| `tmp/*.log` (top level) | 14 | 45,389 | Manual run logs from 2026-12-21 to 2026-12-23; no file names them. |
| `MANIFEST.txt` | 1 | 28,769 | GDC download side product; named only in `.gitignore`. |
| `.ruff_cache/` | 5 | 1,388 | Tool cache. |

## Kept although possibly unused

| Path | Why kept |
| --- | --- |
| `tmp/r3-external/`, including `verify2/cold_cache.rds`, `collapsed_cache.rds.bak` and `verify2/diag_*.rds` | Round 3 and Round 4 runs use this tree, and the task excluded all of it. The two cache copies (38 MB each) and the diagnostics (278 MB) have no reader and are the largest candidates for the owner to remove later. |
| `tmp/r2-transfer/` | Locked model and scores. |
| `tmp/r4/` | Live Round 4 work. |
| `tmp/r3-full-refit/`, `tmp/r2-refit/`, `tmp/r3-baselines/`, `tmp/external-eligibility/` | Resume records, replication evidence and the only record of a dated search. |
| `tmp/commit_plan.md` | Dated today; it may still be in use for committing. |
| `data/processed/corrupt_git_94d2793...bin` | `docs/REVIEW_VALIDATION.md` states that it is preserved. |
| `data/processed/benchmark_cache_originals/`, `benchmark_memory_cleanup_backups/` | Recorded by path and MD5 in the audit tables. |
| `data/raw/`, other `data/processed/*.rds` | Pinned by `input_manifest.csv` or read by code. |
| `environment/R-library/`, archive checkpoints | Installed library; `protocol.md` says the archive backups remain. |
| `LICENSE`, `CITATION.cff` | Never candidates. |

## Tracked files

No `git rm` is required. Two things have no reader but are recommended to stay:

| Path | Why it stays | Command if the owner decides otherwise |
| --- | --- | --- |
| `results/tables/aliquot_sensitivity/{drop_multi,first_barcode,sum_counts}_high_confidence.csv` | Small audit outputs of stage 36, listed in `REVIEW_ARTIFACT_SOURCES.md`; a rerun recreates them. | `git rm results/tables/aliquot_sensitivity/drop_multi_high_confidence.csv results/tables/aliquot_sensitivity/first_barcode_high_confidence.csv results/tables/aliquot_sensitivity/sum_counts_high_confidence.csv` |
| `docs/IMPROVEMENT_PLAN.md` | Plan history. | `git rm docs/IMPROVEMENT_PLAN.md` |

Either removal also needs stage 42 and then stage 18 rerun. For the aliquot files, stage 36 would have to stop writing them.

The 17 figures that the paper does not include stay: stage 12 or the audit record requires them.

## Tables over 5,000,000 bytes

All eight are aggregate or gene-level tables. All stay tracked: the validator, the tests, the paper audits or later stages read them from the checkout, several R tests read them in CI, and no restoration route has been validated that could replace them. Ignore rules would have no effect on tracked files and none were added for these.

SHA-256 is computed after replacing CRLF with LF. A clone at the commit that contains this file is the retrieval route.

| File in `results/tables/` | Bytes | SHA-256 | Some readers |
| --- | --- | --- | --- |
| `candidate_ledger.csv` | 40,069,928 | `07cf066a18a7de4ae8c2111e8ee75353d24db06104058b3e95e2fb226947d442` | stages 12, 41, `test_candidate_ledger.R` |
| `tcga_kirc_apeglm_all_gene_survival.csv` | 15,238,547 | `f2c56a790c98ebd213a8d91d77a5d2ea7274ab7903252fbaf8e4ab7cf5555876` | stages 12, 24, Round 4 `nulls` |
| `candidate_gene_evidence_table.csv` | 14,550,280 | `9f5bc56b2b632c3e58be4dd2f82a455e6823aa64a4cd9eb459d967a2f1974107` | stages 09 to 20, 39, `test_candidate_ledger.R` |
| `limitations_plate_de_all_genes.csv` | 10,750,283 | `a5cdc83e301f4df2ba9ae6f6b5bbcf333b896675a98b8dd9991b823038fb5e9d` | `test_plate_sensitivity.R` |
| `tracerx_one_region_cox_repeats.csv` | 7,959,476 | `919f643db5ec9b9fd12d43be6d455505f07f40af78bb77d369b4c95e09900514` | stages 12, 34, 38 |
| `tcga_kirc_deseq2_tumor_vs_normal.csv` | 5,873,229 | `e824de0f2d4a0f6ea07cbc0c16465f5716b1fd96d9f78565744b71857ba2c03b` | stages 06 to 09, 12, 49 |
| `gse40435_limma_tumor_vs_normal.csv` | 5,700,812 | `c071829a15f0e24dbcf5cc57ca62f0880cd4ee7a05d9c6523aa25e60183c41cf` | stages 12, 31, 47, Round 4 runs |
| `reproducible_deg_tcga_gse40435_gse53757.csv` | 5,499,829 | `fd180232b6e2986a53562676d6ac67023e09cb561d71d1baba8c39f0cb26db74` | stages 07, 10, 12, 39, `test_candidate_ledger.R` |

## Patient-level tracked tables

These hold TCGA patient barcodes or per-patient rows derived from public data. They were already tracked and are in Git history, which this round does not rewrite.

| File | Bytes | Decision |
| --- | --- | --- |
| `results/tables/nested_benchmark_predictions.csv` | 2,694,348 | Required: `verify.py` pins its hash; scripts and tests read it. |
| `results/tables/nested_cv_predictions.csv` | 616,224 | Required by stages 12 and 34. |
| `results/tables/clearcode34_predictions.csv` | 518,098 | No reader. Candidate for untracking; see below. |
| `results/tables/tracerx_candidate_patient_region_discordance.csv` | 49,612 | Required by stage 12. |
| `results/tables/gse53757_pair_audit.csv` | 10,584 | Required by stages 12 and 25. |
| `results/tables/tcga_aliquot_selection_audit.csv` | 925 | Required by stage 12. |
| `results/tables/tracerx_fixed_subset_patients.csv` | 290 | Required by stage 12. |
| `results/archive/normalization_20261004/nested_benchmark_predictions.csv` | 2,725,299 | Historical record cited by the supplement and protocol. |
| `results/archive/normalization_20261004/nested_cv_predictions.csv` | 621,353 | Same. |

**`clearcode34_predictions.csv` is not untracked yet.** The specification allows it only after regeneration is validated, and stage 32 was not rerun. To finish it:

1. Rerun stage 32 in a scratch copy and confirm the LF-normalized SHA-256 is `03fb7145e58990fee4c88858f925216685637b31e165c3ad68200281954d09be`.
2. `git rm --cached results/tables/clearcode34_predictions.csv`
3. In the same commit, add `results/tables/clearcode34_predictions.csv` to `.gitignore`, and exclude that path in `analysis/18_write_manifest.R`. Without the exclusion the run manifest lists a file that a clean checkout does not have.
4. Rerun stage 42 and then stage 18.

## Round 4 outputs

On 2026-12-23 the `results/{tables,figures}/r4_*` files present (68) held no TCGA, CPTAC-3, Dartmouth, GEO sample or ICGC donor identifier and none exceeded 5,000,000 bytes (largest: `r4_nulls_external_gene_associations.csv`, 1,700,132). Study accessions such as E-MTAB-1980 and the cohort name RECA-EU do appear and are not patient identifiers. Outputs written later are checked by `python verify.py` on each run.

`.gitignore` now also ignores `results/**/r4_*` names for predictions, patient rows, out-of-bag linear predictors and RDS files. Ignore rules match names only; content and size are enforced by `verify.py`. None of the new rules matches a tracked file or an existing Round 4 file.

## Verification changes

- `verify.py` reports whether local inputs are present, runs `analysis/tests/r4_*.py`, and checks Round 4 outputs for identifiers and size. [VERIFY.md](VERIFY.md) describes what a pass means at each level. "Restored artifacts" is not a separate level, because nothing was moved out of Git.
- Stage 42 maps `r4_<id>_*` to `analysis/r4/<id>/run.R` (the accession search log to `search.py`). This is a package-level mapping, not a per-script one. A package without `run.R` fails the coverage check.

## For the release step

- Regenerate manifests in this order: stage 41, 42, 18, then 12. This package did not regenerate them.
- Stage 42 takes its stage list and descriptions from `docs/REVIEW_ARTIFACT_SOURCES.md`; Round 4 results need no entry there. The five `paper/r4_*.tex` files are in the `maintained` set of stage 42, with `paper_round4.py` as their producer.
- Stage 18 also hashes `renv.lock`, `requirements-lock.txt`, `environment/r4/` and `.github/workflows/r-tests.yml`. `.lock` files are LF text in `.gitattributes`, the stage 18 helper and stage 42.
- `docs/REVIEW_ARTIFACT_SOURCES.md` still lists the deleted `dds` file as an output of stage 04, which remains true of a rerun.
