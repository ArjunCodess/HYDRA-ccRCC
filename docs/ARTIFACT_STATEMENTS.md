# Artifact statements

Ready-to-paste text, each in a de-anonymised (A) and a blinded (B) version. Research use only. Checked against the repository on 2026-12-24.

**Before sharing an anonymised copy**, the text alone is not enough. The GitHub repository is public and names the author, so do not link it. Build the anonymous copy without Git history, `LICENSE` copyright line, `CITATION.cff`, the README clone URL, manuscript sources with the author block, and local paths or author names in logs and documents. Search the copy for the author's name, handle and email. No such copy exists yet, and the blinded blocks say so; change that sentence only after the copy is built and offered to reviewers.

## (a) Data availability

### A. De-anonymised

> All analyses use existing public data; no new data were generated from patients and raw cohort files are not redistributed. TCGA-KIRC expression and clinical data are from the NCI Genomic Data Commons (project TCGA-KIRC), with disease-specific survival and progression-free interval from the TCGA Clinical Data Resource (Liu et al., Cell 2018) distributed on the GDC PanCanAtlas publication page. Tumor–normal replication uses GEO GSE40435 and GSE53757. External survival cohorts are GEO GSE29609, ArrayExpress E-MTAB-1980, CPTAC-3 clear cell RCC (GDC project CPTAC-3; case definition from PDC studies PDC000127 and PDC000411), GEO GSE337928 (Dartmouth) and ICGC RECA-EU (release 28 open object store). Supporting analyses use TRACERx Renal (github.com/sanroman-24/tx100_rna_2024), the CheckMate 025 supplementary data of Braun et al. (Nature Medicine 2020), Human Protein Atlas v25.1 and the consensus tumor purity estimates of Aran et al. (Nature Communications 2015). Source locations are listed in `results/tables/source_provenance.csv` and in the package documents; hashes of the core cached inputs are in `results/tables/input_manifest.csv`, and later cohorts are hashed in their own package records. Retrieval dates of the earliest cached inputs were not recorded. The repository tracks derived aggregate and gene-level tables, and also some derived patient-level tables that contain public study identifiers (including TCGA patient barcodes) with survival outcomes and model predictions. Source data remain subject to their providers' terms.

### B. Blinded

> All analyses use existing public data; no new data were generated from patients and raw cohort files are not redistributed. Sources are TCGA-KIRC (Genomic Data Commons) and the TCGA Clinical Data Resource; GEO GSE40435, GSE53757, GSE29609 and GSE337928; ArrayExpress E-MTAB-1980; CPTAC-3 (GDC, with PDC studies PDC000127 and PDC000411); ICGC RECA-EU (release 28); TRACERx Renal; the CheckMate 025 supplementary data; Human Protein Atlas v25.1; and published consensus tumor purity estimates. Source locations, input hashes and derived tables will be released with the code; an anonymised copy is not yet available. The release includes some derived patient-level tables with public study identifiers, survival outcomes and model predictions. Source data remain subject to their providers' terms.

### Tracked patient-level tables (for the record, not for pasting)

From [R4_ARTIFACTS.md](R4_ARTIFACTS.md):

| File | Content |
| --- | --- |
| `results/tables/nested_benchmark_predictions.csv` | TCGA barcodes, outcomes, predictions |
| `results/tables/nested_cv_predictions.csv` | same |
| `results/tables/clearcode34_predictions.csv` | same; no script reads it (candidate for untracking) |
| `results/tables/tcga_aliquot_selection_audit.csv` | TCGA barcodes |
| `results/tables/gse53757_pair_audit.csv` | per-pair sample titles |
| `results/tables/tracerx_candidate_patient_region_discordance.csv` | TRACERx patient codes |
| `results/tables/tracerx_fixed_subset_patients.csv` | TRACERx patient codes and event status |
| `results/archive/normalization_20261004/nested_{benchmark,cv}_predictions.csv` | historical TCGA predictions |

They are also in Git history. Whether each provider's terms allow this redistribution was not checked here; the author should confirm it, in particular for TRACERx and ICGC-derived content. No RECA-EU, CPTAC-3 or Dartmouth patient-level file is tracked, according to [R4_ARTIFACTS.md](R4_ARTIFACTS.md) and the checks described in [VERIFY.md](VERIFY.md) (a pattern scan, not proof).

## (b) Code availability

### A. De-anonymised

> Code is available at https://github.com/ArjunCodess/HYDRA-ccRCC under the MIT License. R package versions are pinned in `renv.lock` (R 4.6.1) and Python requirements, with hashes, in `requirements-lock.txt`. `python verify.py` checks the saved results offline with the Python standard library; it does not refit models. Model refits and the later analyses are opt-in switches of `run_pipeline.ps1` and need the downloaded public inputs. Continuous integration runs the offline verification and the R tests that need no raw data on Ubuntu 24.04 and Windows Server 2025. No Docker or other container files are provided.

### B. Blinded

> Code will be released under the MIT License; an anonymised copy is not yet available. R package versions (R 4.6.1) and hashed Python requirements are pinned. A single command (`python verify.py`) checks the saved results offline; it does not refit models. Model refits are opt-in pipeline switches that need the downloaded public inputs. Continuous-integration workflows for Ubuntu and Windows are included. No container files are provided.

## (c) Use of AI tools

The tool names follow the AI-use statements of the manuscripts: OpenAI Codex, Anthropic Claude models and other LLM agents. Follow the venue's own policy on placement and detail.

### A. De-anonymised

> Large-language-model coding and writing assistants (OpenAI Codex, Anthropic Claude models and other LLM agents) assisted, under the author's direction, with implementing and revising the analysis code, tests, documentation and manuscript, and with review. OpenAI Codex also assisted with artifact auditing and figures; Claude models and other LLM agents also assisted with analysis scaffolding, drafting and review. Reported results are generated by scripts from saved tables, and a claim-audit script checks claim-to-source links, citations and selected counts; it does not establish scientific validity, and interpretive claims need manual review. The author takes responsibility for the content.

### B. Blinded

> Large-language-model coding and writing assistants (OpenAI Codex, Anthropic Claude models and other LLM agents) assisted, under the authors' direction, with implementing and revising the analysis code, tests, documentation and manuscript, and with analysis scaffolding, drafting, review and figures. Reported results are generated by scripts from saved tables, and a claim-audit script checks claim-to-source links, citations and selected counts; it does not establish scientific validity, and interpretive claims need manual review. The authors take responsibility for the content.

**Confirm before submitting.**

- README "Regeneration" still says that author verification is required before submission. The responsibility sentence should be pasted only after the author has done it.
- "All numbers are regenerated by code" would be too strong: some counts and design constants are typed into `paper/main.tex`, and `analysis/41_review_claim_audit.py` leaves interpretive claims to manual review. The wording above avoids that claim.

## (d) Ethics and consent

The first two sentences follow the "Ethics" section of `paper/main.tex`.

### A. De-anonymised

> This secondary analysis uses public de-identified datasets and involves no new recruitment or intervention. No new institutional ethics approval is claimed; applicability of local requirements requires author review. Consent and ethics approval for the original data collection are the responsibility of the source studies and were not re-verified here.

### B. Blinded

> This secondary analysis uses public de-identified datasets and involves no new recruitment or intervention. No new institutional ethics approval is claimed. Consent and ethics approval for the original data collection are the responsibility of the source studies and were not re-verified here.

The clause "requires author review" is an open action. Resolve it (approval, exemption or a statement that none is required under local rules) before submission.

## (e) Limitations of use

### A. De-anonymised

> Research use only. Not for clinical use. HYDRA and the associated scores are not validated clinical tools, diagnostic tests or prognostic tests, and no result should inform patient care, treatment decisions or individual risk estimates. The analyses are retrospective and exploratory, several cohorts had been inspected before, external event counts are small, and fairness across patient subgroups was not assessed. Clinical utility and patient benefit were not evaluated.

### B. Blinded

> Research use only. Not for clinical use. The procedure and the associated scores are not validated clinical, diagnostic or prognostic tools, and no result should inform patient care, treatment decisions or individual risk estimates. The analyses are retrospective and exploratory, several cohorts had been inspected before, external event counts are small, and fairness across patient subgroups was not assessed. Clinical utility and patient benefit were not evaluated.

## Reproducibility checklist

Drawn from [VERIFY.md](VERIFY.md), [R4_ENVIRONMENT.md](R4_ENVIRONMENT.md), [R4_ARTIFACTS.md](R4_ARTIFACTS.md), the README and `environment/sessionInfo.txt`. Do not paste the paths or the table into a blinded submission without checking them for identifying details.

| Aspect | State |
| --- | --- |
| Seeds | Core: 20260530 and `RESAMPLING$seed` 20260725 (`analysis/00_config.R`); benchmark and baseline bootstrap 20260756; within-fold audit 20260778. Round 2: 2026122101–03. Round 3: 2026122201 (refit, orientation), 2026122102 (external), 20260756 (baselines). Round 4: 2026122301–07; 08 and 09 reserved and unused. |
| Versions | R 4.6.1, Bioconductor 3.23, 243 locked R packages plus 15 that ship with R; CRAN snapshot 2026-07-24; `pypdf` 6.10.2 (plus `typing_extensions` below Python 3.11). CI Python 3.12.7; the working installation is Python 3.14.0. |
| Not pinned | Operating system, system libraries, BLAS, MiKTeX, Chrome/Edge figure export, Poppler. About 30 Bioconductor binaries came from r-universe, so a restore matches version numbers, not builds. |
| Offline check | `python verify.py` (Python 3.10+, standard library). Checks a pinned input hash, syntax, unit tests, Round 4 output scan and deterministic regeneration of audit tables. |
| Approximate runtimes (machine used here) | `-R4Refit` 26 h with two workers, resumable; `-R4Nulls` about 6.5 h with two workers; `-R4Endpoints` 3.5 h; `-R4External` 1 h; `-R4Reordering` 13 min; `-R4Metrics` 4 min; `-R4Inference` 2 min. All Round 2–4 recomputation: well over a day. Offline verification runtime is not recorded. |
| Hardware | Windows 10 (build 19045), x86_64. `docs/R4_REFIT.md` asks for about 10 GB free RAM; several GB of free disk are needed. CPU model and total RAM are not recorded. |
| Hash manifests | `results/tables/input_manifest.csv` (MD5, cached inputs), `run_manifest.csv` (contract `artifact-bytes-v1`), `review_artifact_sources.csv` (SHA-256); large-table SHA-256 list in [R4_ARTIFACTS.md](R4_ARTIFACTS.md). |
| Hosted CI | The `verify` and `r-tests` workflows passed on `ubuntu-24.04` and `windows-2025` at commit `0397b06` (checked 2026-12-24). Later edits are covered by the CI run of their own commit; see the repository's Actions tab. |
| Not reproduced by CI | Data downloads; every model fit on real cohort data (benchmark, refits, nulls, endpoints, external scoring, locked model); Round 2–4 `run.R` scripts; figures needing R or a browser; the LaTeX build. `verify.py` runs no R. R tests in CI use synthetic fixtures and committed tables. |
| Restore limits | Restore was validated on one Windows machine. A full Linux restore and a second Windows machine were not tested (the Linux CI job restores the test subset only). Original retrieval dates of early inputs are unknown; `-ForceDownload` is a new retrieval, not a reproduction. |
