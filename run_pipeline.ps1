param(
  [switch]$ForceDownload,
  [switch]$SkipInstall,
  [string]$StartAt = "",
  [ValidateRange(1, 5)][int]$NestedWorkers = 1,
  [switch]$R2Refit,
  [switch]$R2Transfer,
  [switch]$R2Cached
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
    [string[]]$StepArgs = @()
  )

  Write-Host ""
  Write-Host "==> $Step"
  & python $Step @StepArgs
  $exitCode = $LASTEXITCODE
  [pscustomobject]@{command = "python $Step $($StepArgs -join ' ')".Trim(); exit_status = $exitCode; completed_utc = [DateTime]::UtcNow.ToString('o')} |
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
  $ErrorActionPreference = $previousPreference

  if ($Step -eq "analysis/22_nested_cv.R") { $recordedCommand = "HYDRA_NULL_SIMS=0 $recordedCommand" }
  $recordedCommand = "R_ENABLE_JIT=0 $recordedCommand"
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
  "analysis/39_candidate_ledger.R",
  "analysis/40_review_figures.R",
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
  if ($ForceDownload -or $R2Refit -or $R2Transfer) {
    throw "-R2Cached cannot be combined with -ForceDownload, -R2Refit or -R2Transfer."
  }
  $steps = $r2CachedSteps
}

if ($StartAt) {
  $startIndex = [Array]::IndexOf($steps, $StartAt)
  if ($startIndex -lt 0) { throw "Unknown resume stage: $StartAt" }
  $steps = $steps[$startIndex..($steps.Count - 1)]
  Write-Host "Resuming at $StartAt; prior-stage outputs must already be validated."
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
[pscustomobject]@{command = "run_pipeline.ps1 (SkipInstall=$SkipInstall; ForceDownload=$ForceDownload; NestedWorkers=$NestedWorkers; StartAt=$StartAt; R2Refit=$R2Refit; R2Transfer=$R2Transfer; R2Cached=$R2Cached)"; exit_status = 0; completed_utc = [DateTime]::UtcNow.ToString('o')} |
  Export-Csv -LiteralPath "results/tables/revision_command_log.csv" -Append -NoTypeInformation
