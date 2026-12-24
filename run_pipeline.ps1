param(
  [switch]$ForceDownload,
  [switch]$SkipInstall,
  [string]$StartAt = "",
  [ValidateRange(1, 5)][int]$NestedWorkers = 1,
  [switch]$R2Refit,
  [switch]$R2Transfer,
  [switch]$R2Cached,
  [switch]$R3FullRefit,
  [switch]$R3External,
  [switch]$R3Baselines,
  [switch]$R4Refit,
  [switch]$R4Reordering,
  [switch]$R4Nulls,
  [switch]$R4Metrics,
  [switch]$R4Endpoints,
  [switch]$R4External,
  [switch]$R4Inference,
  # Print the step list after all option checks and exit without running anything.
  [switch]$ListSteps
)

$ErrorActionPreference = "Stop"

function Find-Rscript {
  $cmd = Get-Command Rscript -ErrorAction SilentlyContinue
  if ($cmd) {
    return $cmd.Source
  }

  $candidate = Get-ChildItem -Path "C:\Program Files\R" -Recurse -Filter Rscript.exe -ErrorAction SilentlyContinue |
    Sort-Object FullName -Descending |
    Select-Object -First 1

  if ($candidate) {
    return $candidate.FullName
  }

  throw "Rscript.exe was not found. Install R for Windows or add Rscript to PATH."
}

function Invoke-PythonStep {
  param(
    [string]$Step,
    [string[]]$StepArgs = @(),
    [switch]$Isolated
  )

  Write-Host ""
  Write-Host "==> $Step"
  $interpreterFlags = if ($Isolated) { @("-I") } else { @() }
  & python @interpreterFlags $Step @StepArgs
  $exitCode = $LASTEXITCODE
  $recordedPython = (@("python") + $interpreterFlags) -join ' '
  [pscustomobject]@{command = "$recordedPython $Step $($StepArgs -join ' ')".Trim(); exit_status = $exitCode; completed_utc = [DateTime]::UtcNow.ToString('o')} |
    Export-Csv -LiteralPath "results/tables/revision_command_log.csv" -Append -NoTypeInformation
  if ($exitCode -ne 0) { throw "Pipeline step failed: $Step" }
}

function Invoke-RStep {
  param(
    [string]$RscriptPath,
    [string]$Step,
    [string[]]$StepArgs = @()
  )

  Write-Host ""
  Write-Host "==> $Step"

  $previousPreference = $ErrorActionPreference
  $ErrorActionPreference = "Continue"
  $previousNullSetting = $env:HYDRA_NULL_SIMS
  $previousGcGrowth = $env:R_GC_MEM_GROW
  $previousJitLevel = $env:R_ENABLE_JIT
  Remove-Item Env:R_GC_MEM_GROW -ErrorAction SilentlyContinue
  $env:R_ENABLE_JIT = "0"
  # Round 3 stages were run and validated with a C locale and single-threaded BLAS; the two
  # count-heavy ones also with a larger initial R heap, as in Round 2.
  $r3Env = [ordered]@{}
  if ($Step -like "analysis/*r3_*") {
    $r3Env["LC_ALL"] = "C"; $r3Env["OMP_NUM_THREADS"] = "1"; $r3Env["OPENBLAS_NUM_THREADS"] = "1"
  }
  if ($Step -in @("analysis/r3_full_refit.R", "analysis/r3_baselines.R")) {
    $r3Env["R_NSIZE"] = "5000000"; $r3Env["R_VSIZE"] = "500M"
  }
  # Round 4 stages use the same locale and thread settings; the refit and endpoint fits the larger heap.
  if ($Step -like "analysis/r4/*") {
    $r3Env["LC_ALL"] = "C"; $r3Env["OMP_NUM_THREADS"] = "1"; $r3Env["OPENBLAS_NUM_THREADS"] = "1"
  }
  if ($Step -like "analysis/r4/refit/*" -or $Step -eq "analysis/r4/endpoints/run.R") {
    $r3Env["R_NSIZE"] = "5000000"; $r3Env["R_VSIZE"] = "500M"
  }
  $previousR3Env = @{}
  foreach ($name in $r3Env.Keys) {
    $previousR3Env[$name] = [Environment]::GetEnvironmentVariable($name)
    [Environment]::SetEnvironmentVariable($name, $r3Env[$name])
  }
  if ($Step -eq "analysis/22_nested_cv.R") { $env:HYDRA_NULL_SIMS = "0" }
  $scriptArgs = @($Step) + $StepArgs
  $recordedCommand = "Rscript $($scriptArgs -join ' ')"
  if ($Step -eq "analysis/tests/test_run_manifest.R") {
    # The standalone test avoids the analysis configuration and needs the local library.
    $expression = ".libPaths(c('environment/R-library', .libPaths())); source('$Step')"
    $scriptArgs = @("-e", $expression)
    $recordedCommand = "Rscript -e `"$expression`""
  }
  & $RscriptPath @scriptArgs
  $exitCode = $LASTEXITCODE
  if ($null -eq $previousGcGrowth) { Remove-Item Env:R_GC_MEM_GROW -ErrorAction SilentlyContinue }
  else { $env:R_GC_MEM_GROW = $previousGcGrowth }
  if ($null -eq $previousJitLevel) { Remove-Item Env:R_ENABLE_JIT -ErrorAction SilentlyContinue }
  else { $env:R_ENABLE_JIT = $previousJitLevel }
  if ($Step -eq "analysis/22_nested_cv.R") {
    if ($null -eq $previousNullSetting) { Remove-Item Env:HYDRA_NULL_SIMS -ErrorAction SilentlyContinue }
    else { $env:HYDRA_NULL_SIMS = $previousNullSetting }
  }
  foreach ($name in $r3Env.Keys) { [Environment]::SetEnvironmentVariable($name, $previousR3Env[$name]) }
  $ErrorActionPreference = $previousPreference

  if ($Step -eq "analysis/22_nested_cv.R") { $recordedCommand = "HYDRA_NULL_SIMS=0 $recordedCommand" }
  $recordedCommand = "R_ENABLE_JIT=0 $recordedCommand"
  if ($r3Env.Count) { $recordedCommand = (($r3Env.Keys | ForEach-Object { "$_=$($r3Env[$_])" }) -join ' ') + " $recordedCommand" }
  [pscustomobject]@{command = $recordedCommand; exit_status = $exitCode; completed_utc = [DateTime]::UtcNow.ToString('o')} |
    Export-Csv -LiteralPath "results/tables/revision_command_log.csv" -Append -NoTypeInformation

  if ($exitCode -ne 0) {
    throw "Pipeline step failed: $Step"
  }
}

function Invoke-NestedCV {
  param([string]$RscriptPath, [int]$Workers)
  if ($Workers -eq 1) {
    Invoke-RStep -RscriptPath $RscriptPath -Step "analysis/22_nested_cv.R"
    return
  }

  $processes = @()
  try {
    foreach ($worker in 0..($Workers - 1)) {
      $repeatIds = @(1..10 | Where-Object { (($_ - 1) % $Workers) -eq $worker })
      $env:HYDRA_REPEAT_IDS = $repeatIds -join ','
      $stdout = "data/processed/nested_worker_$worker.stdout.log"
      $stderr = "data/processed/nested_worker_$worker.stderr.log"
      $processes += Start-Process -FilePath $RscriptPath -ArgumentList "analysis/22_nested_cv.R" `
        -WorkingDirectory (Get-Location).Path -WindowStyle Hidden -PassThru `
        -RedirectStandardOutput $stdout -RedirectStandardError $stderr
      Write-Host "Nested worker $worker started for repeats $env:HYDRA_REPEAT_IDS"
    }
  }
  finally {
    Remove-Item Env:HYDRA_REPEAT_IDS -ErrorAction SilentlyContinue
  }

  $failed = @()
  foreach ($process in $processes) {
    $process.WaitForExit()
    if ($process.ExitCode -ne 0) {
      $failed += $process.Id
    }
  }
  if ($failed.Count -gt 0) {
    throw "Nested CV workers $($failed -join ', ') failed. Inspect data/processed/nested_worker_*.stderr.log."
  }
  Invoke-RStep -RscriptPath $RscriptPath -Step "analysis/22_nested_cv.R"
}

$r2CachedSteps = @(
  "analysis/r2_decision_curve.py",
  "analysis/r2_curve_figure.py",
  "analysis/r2_paper.py"
)
$steps = @()
if (-not $SkipInstall) {
  $steps += @("analysis/00_install_packages.R")
}
$steps += @(
  "analysis/00_check_environment.R",
  "analysis/tests/test_identity_and_endpoints.R",
  "analysis/tests/test_nested_benchmark.R",
  "analysis/tests/test_frozen_normalization.R",
  "analysis/tests/test_null_checkpointing.R",
  "analysis/tests/test_run_manifest.R",
  "analysis/01_download_tcga.R",
  "analysis/02_download_geo_manifest.R",
  "analysis/02_download_geo.R",
  "analysis/00_verify_inputs.R",
  "analysis/03_qc_tcga.R",
  "analysis/04_deg_tcga.R",
  "analysis/04b_paired_deg_tcga.R",
  "analysis/05_inspect_geo_metadata.R",
  "analysis/05_deg_geo.R",
  "analysis/06_reproducibility.R",
  "analysis/07_survival_tcga.R",
  "analysis/07b_apeglm_global_survival_sensitivity.R",
  "analysis/08_enrichment_tcga.R",
  "analysis/10_candidate_table.R",
  "analysis/10b_paired_candidates.R",
  "analysis/10c_compare_prior.R",
  "analysis/35_gse53757_pairing.R",
  "analysis/36_aliquot_sensitivity.R",
  "analysis/11_hardening_outputs.R",
  "analysis/13_external_survival_gse29609.R",
  "analysis/14_external_survival_emtab1980.R",
  "analysis/15_cox_bootstrap_uncertainty.R",
  "analysis/16_cv_clinical_increment.R",
  "analysis/17_hpa_cell_source.R",
  "analysis/19_direct_tumor_purity.R",
  "analysis/20_tracerx_multiregion_transportability.R",
  "analysis/21_checkmate025_treatment_interaction.R",
  "analysis/22_nested_cv.R",
  "analysis/50_clinical_null_refits.R",
  "analysis/28_null_summary.R",
  "analysis/33_survival_permutation_null.R",
  "analysis/31_nested_selection_benchmark.R",
  "analysis/within_fold.py",
  "analysis/risk_audit.py",
  "analysis/paired_figure.py"
)
if ($R2Refit) {
  $steps += @("analysis/tests/test_r2_refit.R", "analysis/53_r2_refit.R")
}
if ($R2Transfer) {
  $steps += @("analysis/tests/test_r2_transfer.R", "analysis/54_r2_transfer.R")
}
# Round 3 routes are opt-in. A default run reuses the saved results/tables/r3_*.csv aggregates.
if ($R3FullRefit) {
  $steps += @("analysis/tests/r3_full_refit_test.R", "analysis/r3_full_refit.R")
}
if ($R3Baselines) {
  $steps += @("analysis/tests/test_r3_baselines.R", "analysis/r3_baselines.R")
}
if ($R3External) {
  # The downloads write to ignored tmp/r3-external/. r3_external_search.py is a dated network
  # snapshot and is deliberately not part of this route.
  $steps += @(
    "analysis/r3_external_download_cptac3.py",
    "analysis/r3_external_download_dartmouth.py",
    "analysis/r3_external_gse29609_channels.py",
    "analysis/tests/test_r3_external.R",
    "analysis/r3_external_orientation.R",
    "analysis/r3_external_run.R"
  )
}
# Round 4 routes are opt-in too. A default run reuses the saved results/tables/r4_*.csv aggregates.
# The order matters: reordering reads the refit predictions, and inference reads every other package.
if ($R4Refit) {
  $steps += @("analysis/r4/refit/test.R", "analysis/r4/refit/run.R")
}
if ($R4Reordering) {
  $steps += @("analysis/r4/reordering/test.R", "analysis/r4/reordering/run.R")
}
if ($R4Nulls) {
  $steps += @("analysis/r4/nulls/test.R", "analysis/r4/nulls/run.R")
}
if ($R4Metrics) {
  $steps += @("analysis/r4/metrics/test.R", "analysis/r4/metrics/run.R")
}
if ($R4Endpoints) {
  $steps += @("analysis/r4/endpoints/test.R", "analysis/r4/endpoints/run.R")
}
if ($R4External) {
  # download_recaeu.py is a network step. search.py is a dated snapshot and is not part of this route.
  $steps += @(
    "analysis/r4/external/download_recaeu.py",
    "analysis/r4/external/test.R",
    "analysis/r4/external/run.R"
  )
}
if ($R4Inference) {
  # The test checks the committed tables, so it follows the run that rewrites them.
  $steps += @("analysis/r4/inference/run.R", "analysis/r4/inference/test.R")
}
$steps += $r2CachedSteps
$steps += @(
  "analysis/48_normalization_report.R",
  "analysis/32_published_signature_benchmark.R",
  "analysis/34_evidence_display.R",
  "analysis/37_central_results.R",
  "analysis/38_presentation_figures.R",
  "analysis/23_survival_shape.R",
  "analysis/24_funnel_ablations.R",
  "analysis/26_acceptance_report.R",
  "analysis/25_paper_numbers.R",
  "analysis/46_limitations_sensitivity.R",
  "analysis/49_plate_de_sensitivity.R",
  "analysis/tests/test_limitations_sensitivity.R",
  "analysis/tests/test_plate_sensitivity.R",
  # Formats the saved Round 3 aggregates, and the stage 13, 24 and 46 GSE29609 tables, for the paper.
  "analysis/paper_round3.py"
)
# Formats the saved Round 4 aggregates for the paper. Skipped if the script is absent.
if (Test-Path -LiteralPath "analysis/paper_round4.py") {
  $steps += "analysis/paper_round4.py"
}
# Macros, tables and blinded copies of the conference versions, built by build_paper.ps1 -Target chil,
# workshop or all; analysis/blind_figures.R redraws their figures and runs after stage 40.
if (Test-Path -LiteralPath "analysis/paper_final.py") {
  $steps += "analysis/paper_final.py"
}
$steps += @(
  "analysis/39_candidate_ledger.R",
  "analysis/40_review_figures.R",
  "analysis/blind_figures.R",
  "analysis/45_evidence_overview.py",
  "analysis/30_update_readme.R",
  "analysis/tests/test_candidate_ledger.R",
  "analysis/41_review_claim_audit.py",
  "analysis/09_figures_tcga.R",
  "analysis/27_audit_figures.R",
  "analysis/42_review_artifact_manifest.py",
  "analysis/18_write_manifest.R",
  "analysis/12_validate_outputs.R"
)

if ($R2Cached) {
  if ($ForceDownload -or $R2Refit -or $R2Transfer -or $R3FullRefit -or $R3External -or $R3Baselines -or
      $R4Refit -or $R4Reordering -or $R4Nulls -or $R4Metrics -or $R4Endpoints -or $R4External -or $R4Inference) {
    throw "-R2Cached cannot be combined with -ForceDownload, -R2Refit, -R2Transfer, -R3FullRefit, -R3External, -R3Baselines, -R4Refit, -R4Reordering, -R4Nulls, -R4Metrics, -R4Endpoints, -R4External or -R4Inference."
  }
  $steps = $r2CachedSteps
}

if ($R3External -and -not $R2Transfer -and -not $R2Cached -and -not (Test-Path -LiteralPath "tmp/r2-transfer/locked_model.rds")) {
  throw "-R3External needs the locked Round 2 model tmp/r2-transfer/locked_model.rds. Run with -R2Transfer first or in the same command."
}

# Round 4 preconditions: each input must already exist or be produced earlier in the same command.
function Assert-R4Input {
  param([string]$Switch, [string]$Path, [string]$Hint, [bool]$ProducedEarlier)
  if (-not $ProducedEarlier -and -not (Test-Path -LiteralPath $Path)) {
    throw "$Switch needs $Path. $Hint"
  }
}
if ($R4Refit) {
  Assert-R4Input "-R4Refit" "tmp/r3-full-refit/full/draws" "Run with -R3FullRefit first or in the same command." $R3FullRefit
}
if ($R4Reordering) {
  foreach ($need in "tmp/r4/refit/oob_predictions.csv.gz", "tmp/r4/refit/patients.csv.gz") {
    Assert-R4Input "-R4Reordering" $need "Run with -R4Refit first or in the same command." $R4Refit
  }
}
if ($R4Metrics) {
  Assert-R4Input "-R4Metrics" "tmp/r3-external/scores/CPTAC_3_as_deposited_H0_scores.csv" "Run with -R3External first or in the same command." $R3External
}
if ($R4External) {
  Assert-R4Input "-R4External" "tmp/r2-transfer/locked_model.rds" "Run with -R2Transfer first or in the same command." $R2Transfer
  Assert-R4Input "-R4External" "tmp/r3-external/cptac3/counts_unstranded.tsv.gz" "Run with -R3External first or in the same command." $R3External
}
if ($R4Inference) {
  Assert-R4Input "-R4Inference" "tmp/r3-external/scores/CPTAC_3_as_deposited_H0_scores.csv" "Run with -R3External first or in the same command." $R3External
  Assert-R4Input "-R4Inference" "tmp/r4/endpoints/main/prepared.rds" "Run with -R4Endpoints first or in the same command." $R4Endpoints
  Assert-R4Input "-R4Inference" "tmp/r4/nulls/panels/allqc_r01_f1.rds" "Run with -R4Nulls first or in the same command." $R4Nulls
}

if ($StartAt) {
  $startIndex = [Array]::IndexOf($steps, $StartAt)
  if ($startIndex -lt 0) { throw "Unknown resume stage: $StartAt" }
  $steps = $steps[$startIndex..($steps.Count - 1)]
  Write-Host "Resuming at $StartAt; prior-stage outputs must already be validated."
}

if ($ListSteps) {
  $steps
  return
}

Write-Host "HYDRA-ccRCC reproducible pipeline"
if (-not $R2Cached) {
  $rscript = Find-Rscript
  if ($ForceDownload) {
    $env:HYDRA_FORCE_DOWNLOAD = "1"
  } else {
    Remove-Item Env:HYDRA_FORCE_DOWNLOAD -ErrorAction SilentlyContinue
  }
  Write-Host "Rscript: $rscript"
  & $rscript --version
}

foreach ($step in $steps) {
  if ($step -eq "analysis/22_nested_cv.R") {
    Invoke-NestedCV -RscriptPath $rscript -Workers $NestedWorkers
  } elseif ($step -eq "analysis/31_nested_selection_benchmark.R") {
    & (Join-Path (Get-Location) "rebuild_prediction.ps1") -Workers 1 -RscriptPath $rscript
    if (-not $?) { throw "Per-fold benchmark rebuild failed." }
  } elseif ($step -eq "analysis/r3_full_refit.R") {
    # One worker takes about twice as long and gives identical tables.
    Invoke-RStep -RscriptPath $rscript -Step $step -StepArgs @("--workers", "2")
  } elseif ($step -eq "analysis/r3_baselines.R") {
    # Any worker count gives identical tables (docs/R3_BASELINES.md).
    Invoke-RStep -RscriptPath $rscript -Step $step -StepArgs @("--workers", "2")
  } elseif ($step -eq "analysis/r4/refit/run.R") {
    # Resumes from its keyed draw records if interrupted.
    Invoke-RStep -RscriptPath $rscript -Step $step -StepArgs @("--draws", "500", "--workers", "2")
  } elseif ($step -eq "analysis/r4/endpoints/run.R") {
    Invoke-RStep -RscriptPath $rscript -Step $step -StepArgs @("--workers", "2")
  } elseif ($step -like "analysis/r3_external_*.py" -or $step -like "analysis/r4/external/*.py") {
    Invoke-PythonStep -Step $step -Isolated
  } elseif ($step -eq "analysis/risk_audit.py") {
    Invoke-PythonStep -Step $step -StepArgs @("--reference", "results/tables/nested_benchmark_repeat_metrics.csv")
  } elseif ($step.EndsWith(".py")) {
    Invoke-PythonStep -Step $step
  } else {
    Invoke-RStep -RscriptPath $rscript -Step $step
  }
}

Write-Host ""
Write-Host "Pipeline complete."
[pscustomobject]@{command = "run_pipeline.ps1 (SkipInstall=$SkipInstall; ForceDownload=$ForceDownload; NestedWorkers=$NestedWorkers; StartAt=$StartAt; R2Refit=$R2Refit; R2Transfer=$R2Transfer; R2Cached=$R2Cached; R3FullRefit=$R3FullRefit; R3External=$R3External; R3Baselines=$R3Baselines; R4Refit=$R4Refit; R4Reordering=$R4Reordering; R4Nulls=$R4Nulls; R4Metrics=$R4Metrics; R4Endpoints=$R4Endpoints; R4External=$R4External; R4Inference=$R4Inference)"; exit_status = 0; completed_utc = [DateTime]::UtcNow.ToString('o')} |
  Export-Csv -LiteralPath "results/tables/revision_command_log.csv" -Append -NoTypeInformation
