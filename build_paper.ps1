param(
  # main (default): the long paper, as before. chil: blinded CHIL-style version with supplement.
  # workshop: blinded 4-page version. *-camera: the de-anonymised variants. all: main, chil, workshop.
  [ValidateSet("main", "chil", "workshop", "chil-camera", "workshop-camera", "all")]
  [string[]]$Target = @("main")
)

$ErrorActionPreference = "Stop"

$pdflatex = Get-Command pdflatex -ErrorAction SilentlyContinue
$bibtex = Get-Command bibtex -ErrorAction SilentlyContinue
if (-not $pdflatex -or -not $bibtex) {
  throw "pdflatex and bibtex are required to build paper/main.pdf."
}

$paperDir = Join-Path (Get-Location) "paper"
$validationLog = Join-Path (Get-Location) "results/tables/revision_command_log.csv"
function Invoke-PaperCommand {
  param([string]$Executable, [string[]]$Arguments, [string]$Pass)
  & $Executable @Arguments
  $code = $LASTEXITCODE
  [pscustomobject]@{command = "$(Split-Path $Executable -Leaf) $($Arguments -join ' ') [$Pass]"; exit_status = $code; completed_utc = [DateTime]::UtcNow.ToString('o')} |
    Export-Csv -LiteralPath $validationLog -Append -NoTypeInformation
  if ($code -ne 0) { throw "Paper command failed: $Pass" }
}

function Invoke-PaperBuild {
  param([string]$Source, [string]$JobName, [string]$TexInput)
  Write-Host "Building paper/$JobName.pdf"
  Push-Location $paperDir
  try {
    $arguments = @('-interaction=nonstopmode', '-halt-on-error')
    if ($JobName -ne $Source) { $arguments += "-jobname=$JobName" }
    $arguments += $TexInput
    Invoke-PaperCommand $pdflatex.Source $arguments 'first pass'
    Invoke-PaperCommand $bibtex.Source @($JobName) 'bibliography'
    Invoke-PaperCommand $pdflatex.Source $arguments 'second pass'
    Invoke-PaperCommand $pdflatex.Source $arguments 'final pass'
    $finalLog = Get-Content -LiteralPath (Join-Path $paperDir "$JobName.log") -Raw
    if ($finalLog -match 'undefined (references|citations)|Citation.+undefined|Reference.+undefined|multiply[ -]defined|Overfull \\hbox') {
      throw "$JobName still has undefined or duplicate references, undefined citations or overflowing text."
    }
  }
  finally {
    Pop-Location
  }
  Remove-Item -LiteralPath ('aux', 'bbl', 'blg', 'log', 'out' | ForEach-Object { Join-Path $paperDir "$JobName.$_" }) `
    -Force -ErrorAction SilentlyContinue
  Write-Host "Built paper/$JobName.pdf"
}

if ($Target -contains 'all') { $Target = @('main', 'chil', 'workshop') }

if ($Target -contains 'main') {
  Invoke-PaperCommand (Get-Command python).Source @('analysis/45_evidence_overview.py') 'overview export'
  Invoke-PaperBuild 'main' 'main' 'main.tex'
}
if ($Target -ne 'main') {
  Invoke-PaperCommand (Get-Command python).Source @('analysis/paper_final.py') 'conference tables'
}
foreach ($name in $Target) {
  switch ($name) {
    'chil' { Invoke-PaperBuild 'chil_main' 'chil_main' 'chil_main.tex' }
    'workshop' { Invoke-PaperBuild 'workshop' 'workshop' 'workshop.tex' }
    'chil-camera' { Invoke-PaperBuild 'chil_main' 'chil_main_camera' '\def\cameraready{}\input{chil_main.tex}' }
    'workshop-camera' { Invoke-PaperBuild 'workshop' 'workshop_camera' '\def\cameraready{}\input{workshop.tex}' }
  }
}

[pscustomobject]@{command = "build_paper.ps1$(if (($Target -join ' ') -ne 'main') { ' -Target ' + ($Target -join ',') })"; exit_status = 0; completed_utc = [DateTime]::UtcNow.ToString('o')} |
  Export-Csv -LiteralPath $validationLog -Append -NoTypeInformation
