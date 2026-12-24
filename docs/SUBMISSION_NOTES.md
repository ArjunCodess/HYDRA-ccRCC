# Submission notes: conference and workshop versions

Research use only. Nothing here establishes clinical utility.

## Versions and build targets

| Target | Output | Contents | Pages at this revision |
| --- | --- | --- | --- |
| `.\build_paper.ps1` | `paper/main.pdf` | Long paper with author name; the extended version, unchanged in scope | 48 total; 11 before references |
| `.\build_paper.ps1 -Target chil` | `paper/chil_main.pdf` | Blinded CHIL-style paper, references, then supplementary material | 9 main-text pages; 41 total |
| `.\build_paper.ps1 -Target workshop` | `paper/workshop.pdf` | Blinded 4-page version, references, appendix tables | 4 main-text pages; 7 total |
| `-Target chil-camera` / `workshop-camera` | `paper/*_camera.pdf` | The same text with the author name | not committed |
| `-Target all` | main, chil, workshop | | |

**Page-count assumptions.** The CHIL-style count includes title, abstract, figures, tables, the data, code, ethics and AI-use statements, and the page on which the references start. It excludes references and supplementary material. The 4-page workshop count excludes references and appendix. Neither venue's current call was checked for this work, so confirm the limit and what it counts.

## Templates

- All three versions use what the repository already had. The conference versions use `paper/neurips_2026.sty` (SHA-256 `cedbda3f16ceae6eeb85b5aacd3e4b4d654de71427dfe82a9b553327f15e9c7c`, added in commit `d5a5946`) with the `preprint` option, an anonymity switch and a neutral footer set in `paper/conf_preamble.tex`. The long paper uses the `article` class with 1-inch margins.
- The origin of that style file was not checked. It is **not** the CHIL, PMLR or ML4H template, and no compliance with any venue format is claimed. **Re-flow the text into the official template of the target venue** and re-count pages; a two-column or PMLR layout will change the count.
- The appendix of `chil_main.pdf` switches to 1-inch margins so that the existing supplementary tables fit.

## Blinding

The switch is `\ifblind` (default true); `\cameraready` turns it off. In the blinded builds the procedure is called "SIG" (`\sysname`), repository file names are replaced by "package notes in the anonymised repository", the generated tables are read from `paper/blind/` (written by `analysis/paper_final.py`) and four figures that printed the name are read from `results/figures/blind/` (`Rscript analysis/blind_figures.R`, which also drops a results file name from one figure caption). The long and camera-ready builds keep "HYDRA". `analysis/43_review_pdf_audit.py` fails on the authors' names and handle, email addresses, web links and URL text, Windows user paths, the procedure and repository name, repository paths and script names, an author field, an XMP packet and embedded source-file paths, in page text, metadata and PDF objects. Text inside raster figures cannot be searched this way; the figures were inspected by eye.

Still the owner's decision or job before submitting:

1. **The titles** of the conference versions differ from the long paper's, but the abstracts and numbers would still match a public copy, and the public repository names the author.
2. **No anonymous repository exists yet**, and the conference versions say so. Build it as described at the top of [ARTIFACT_STATEMENTS.md](ARTIFACT_STATEMENTS.md), then change that sentence in `paper/conf_preamble.tex`. Check that the copy includes the TRIPOD+AI file without commit hashes or names, and rename the procedure in the copy too.
3. **Supplementary file names and commit history** can identify authors; upload a clean export.
4. If the venue wants the supplement as a separate file, split `chil_main.pdf` after the last reference page and scan both parts again.

## Statements that need the author

- The AI-use paragraphs say the authors take responsibility. Verify the manuscript first.
- Ethics: whether local approval or exemption is needed is still open.
- Funding, conflicts and contributions are only in the long paper; add them at camera-ready if required.
- Study registration and patient involvement are not stated anywhere. The TRIPOD+AI self-assessment suggests sentences; add them only if true.
- Re-check the TRIPOD+AI self-assessment after any further manuscript edit. Item 1 (title) is still not met: no title names overall survival. Funding and conflicts appear only in the long paper.

## Traceability

Quoted results come from generated macro files. `analysis/paper_final.py` adds the evidence scorecard, the funnel schematic, one ratio and the cohort and design counts read from saved tables, and stops if a table no longer supports the conference wording. Claim links are rows K1 to K11 of `paper/claim_evidence.csv`.

### Design constants typed in the text

These are choices made in the analysis, not results, and no table is their source:

- Funnel thresholds: FDR 0.05 and 0.01, |log2 fold change| 1 and 0.25, hazard ratios 1.25 and 1.5, at least ten counts in ten samples (10% of training rows in the Round 2 refit).
- Prediction design: ten repeats of five folds, the 0.01 concordance threshold, the 1-, 3- and 5-year horizons (day 1,095), the 80% recurrence cut, at least 30 joint out-of-bag draws, censoring-survival 0.10 and ten events or controls, weight caps 10, 5, 2 and 1.5, 12 penalties from 10 to 0.001, three or five inner folds.
- Simulation and resampling settings: simulated gains 0.01, 0.025 and 0.05; 200 null simulations; 1,000 bootstraps, 2,000 gene-bootstrap draws and 1,000 TRACERx repeats; a 20-repeat per-gene CV; a 20-draw pilot; the 20 most often chosen genes shown in the selection figure; the channel-variance band 0.8 to 1.25 and the correlation thresholds +0.20 and 0.10; seeds written as digits.
- A few small data descriptions are typed as words or digits in the supplement without a macro: four patients with three aliquots each (eight extra), two E-MTAB-1980 patients without numeric grade, and grade level labels such as G1.
