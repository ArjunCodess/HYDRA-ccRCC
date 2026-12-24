# Submission notes: CHIL 2027

Research use only. Nothing here establishes clinical utility.

## Versions and build targets

| Target | Output | Contents | Pages at this revision |
| --- | --- | --- | --- |
| `.\build_paper.ps1 -Target chil2027` | `paper/chil2027.pdf` | **The CHIL 2027 submission**: double-blind main text, required end sections, references, supplementary material | 10 main-text pages; 48 total |
| `.\build_paper.ps1 -Target chil2027-camera` | `paper/chil2027_camera.pdf` | The same text with the author name | not committed |
| `.\build_paper.ps1` | `paper/main.pdf` | Long paper with author name, not a submission | 48 total |
| `.\build_paper.ps1 -Target workshop` | `paper/workshop.pdf` | Blinded 4-page version. **Not in any venue template**; no 2027 workshop call exists yet | 4 main-text pages; 7 total |
| `-Target all` | main, chil2027, workshop | | |

The builds run extra LaTeX passes until the auxiliary file stops changing. The two-column line numbers and the page range in the header are wrong before that.

## Official template

The CHIL version uses the official CHIL 2027 Overleaf template (<https://www.overleaf.com/latex/templates/chil-2027-template/kpsjhfpkbrnp>). The downloaded archive has SHA-256 `1f2b2f9fbfad0531520291265daa1fee1b74b939d00ff3e43653a48841f1dc32`. These files are copied byte for byte into `paper/` (`.gitattributes` keeps Git from converting their line endings):

| File | SHA-256 |
| --- | --- |
| `paper/jmlr.cls` (v1.27, 2020/03/26) | `df6336b2beb3279bac25f477a33d91748c77be1b5570abd030b1c80a91a60fb5` |
| `paper/jmlrbook.cls` | `dd69c77b948660937e607112f1e52ea421ce3d44830f6626c5ac83358f60f4e6` |
| `paper/jmlrutils.sty` | `ac5616401008abd1ff06b9a095be79a12328403f5fc7438009d1358bfe7bf500` |

Compile with `pdflatex` and `bibtex`. Do not use the `jmlr.cls` that ships with MiKTeX (v1.30). `paper/chil2027.tex` changes no margin, font or line spacing. It adjusts only float placement and sets the appendix displays of the main results in place.

The official sample builds to 8 pages here while the `chil-sample.pdf` in the archive has 7. That PDF is an older build of an older source (year 2026, the data and IRB paragraphs directly after the abstract, no AI statement). Page geometry and font sizes are identical, so this is not a typesetting difference.

## Call for papers, as checked on 2026-12-24

Source: <https://chil.ahli.cc/submit/call-for-papers/>. Re-read it before submitting.

| Rule | Status |
| --- | --- |
| 8–10 pages including figures and tables; references, supplement and the three end sections excluded | 10 pages; there is no room to add text without cutting |
| Official template, mutually anonymous | Met; `analysis/43_review_pdf_audit.py` checks text, metadata and PDF objects |
| "Data and Code Availability" | Present; says anonymised code is provided with the submission, so **the zip must be attached** |
| "Institutional Review Board (IRB)", one of three official wordings | "The research does not require IRB approval". **Owner must confirm** |
| "Statement on AI Use": tool, version, task, verification | Present. **Owner must confirm** (below) |
| Reciprocal reviewer | Entered in the OpenReview form, not in the paper |

Dates: OpenReview accounts by **15 January 2027**; submission **3 February 2027**; reviews assigned 10 February and due 2 March; released 12 March; discussion 26 March; meta-reviews 2 April; decisions 12 April; conference 28–30 June 2027, Chicago.

## Owner checklist before submitting

1. **OpenReview account** for every author by 15 January 2027. New accounts without an institutional email can take about two weeks to be activated.
2. **Authors and affiliations** are entered in OpenReview only. Keep them out of the PDF.
3. **Reciprocal reviewer.** Each submission nominates one co-author who reviews at least three papers and has a first- or last-author archival paper at a qualifying venue listed in the call. If nobody qualifies, check the call's exemption option on the form.
4. **IRB wording.** Confirm that no local approval, exemption or registration is needed for this secondary analysis of public data. If one is, use the matching official wording. Do not claim an approval that does not exist.
5. **AI statement.** The tools and versions were reconstructed from local session logs; other agents' versions were not recorded. Correct the list, and paste the responsibility sentence only after you have read and verified the manuscript.
6. **Dual submission.** An earlier version was submitted to ICBINB-BIO 2026 ([response matrix](ICBINB_REVIEW_RESPONSE_MATRIX.md)). Confirm that it was non-archival, has no proceedings version and is not still under review. The call allows extending non-archival workshop papers, without citing them.
7. **Public repository.** The public GitHub repository names the author and holds the same numbers, so a reviewer who searches can find it. Preprints are allowed, but consider making the repository private until decisions.
8. **Anonymised code.** After the final commit run `python tools/make_anonymous_export.py`. It writes `..\_anonymous_export\anonymised_code.zip` and stops if an identity term remains. Unpack it, run `python verify.py` and `python check_claim_links.py`, and open a few files by eye.
9. **Patient-level tables.** Six result files in the zip and the repository carry TCGA barcodes (list in [ARTIFACT_STATEMENTS.md](ARTIFACT_STATEMENTS.md)), and others carry TRACERx patient codes. Confirm that the providers' terms allow this.
10. **Funding and conflicts** appear only in the camera-ready build (`\acks`) and the long paper. Confirm they are correct.

## Supplement and code upload

The call does not ask for a separate supplement file: the appendices follow the references in the same PDF, so no split PDF is produced. If the OpenReview form offers a supplementary-material field, attach the code zip there. It was 40.8 MB at this revision; check the form's size limit when it opens.

If you host the code on <https://anonymous.4open.science> instead, these files exceed 5 MB and may be rejected. Keep them in the repository; drop them from the hosted copy only if the service refuses them, and say so in its README:

`candidate_ledger.csv` (40.1 MB), `tcga_kirc_apeglm_all_gene_survival.csv` (15.2 MB), `candidate_gene_evidence_table.csv` (14.6 MB), `limitations_plate_de_all_genes.csv` (10.8 MB), `tracerx_one_region_cox_repeats.csv` (8.0 MB), `tcga_kirc_deseq2_tumor_vs_normal.csv` (5.9 MB), `gse40435_limma_tumor_vs_normal.csv` (5.7 MB), `reproducible_deg_tcga_gse40435_gse53757.csv` (5.5 MB), all in `results/tables/`.

## Blinding

The switch is `\ifblind` in `paper/conf_blind.tex` (default true); `\cameraready` turns it off. In the blinded builds the procedure is called "SIG" (`\sysname`), repository file names are replaced by "package notes in the anonymised repository", the generated tables are read from `paper/blind/` (written by `analysis/paper_final.py`) and four figures that printed the name are read from `results/figures/blind/` (`Rscript analysis/blind_figures.R`). `analysis/43_review_pdf_audit.py` fails on the author's names and handle, email addresses, web links and URL text, Windows user paths, the procedure and repository name, repository paths and script names, an author field, an XMP packet and embedded source paths. Text inside raster figures cannot be searched; the figures were inspected by eye.

The export renames the procedure to SIG, replaces names, the handle, repository links, commit identifiers, the long paper's title and the earlier venue's name, leaves out internal notes, PDFs and figures that print the old name, regenerates three audit tables whose row order depends on the strategy name, and re-pins the affected file hashes. Third-party package metadata in `renv.lock` and the style files are unchanged.

## Traceability

Quoted results come from generated macro files. `analysis/paper_final.py` adds the evidence scorecard, the cohort, selector-benchmark and paired-audit tables, the funnel schematic, one ratio and design counts read from saved tables, and stops if a table no longer supports the wording. Claim links are rows K1 to K14 of `paper/claim_evidence.csv`.

### Design constants typed in the text

These are choices made in the analysis, not results, and no table is their source:

- Funnel thresholds: FDR 0.05 and 0.01, |log2 fold change| 1 and 0.25, hazard ratios 1.25 and 1.5, at least ten counts in ten samples (10% of training rows in the Round 2 refit).
- Prediction design: ten repeats of five folds, the 0.01 concordance threshold, the 1-, 3- and 5-year horizons (day 1,095), the 80% recurrence cut, at least 30 joint out-of-bag draws, censoring-survival 0.10 and ten events or controls, weight caps 10, 5, 2 and 1.5, 12 penalties from 10 to 0.001, three or five inner folds.
- Simulation and resampling settings: simulated gains 0.01, 0.025 and 0.05; 200 null simulations; 1,000 bootstraps, 2,000 gene-bootstrap draws and 1,000 TRACERx repeats; a 20-repeat per-gene CV; a 20-draw pilot; the 20 most often chosen genes shown in the selection figure; the channel-variance band 0.8 to 1.25 and the correlation thresholds +0.20 and 0.10; seeds written as digits.
- A few small data descriptions are typed as words or digits in the supplement without a macro: four patients with three aliquots each (eight extra), two E-MTAB-1980 patients without numeric grade, and grade level labels such as G1.

## Files to upload

1. `paper/chil2027.pdf`: the paper, as the OpenReview PDF.
2. `..\_anonymous_export\anonymised_code.zip`: the code supplement (built in step 8).

Nothing else. Do not upload `main.pdf`, `workshop.pdf`, the camera copy, this file or a repository link.
