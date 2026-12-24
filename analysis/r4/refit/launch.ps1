# WP4 detached, resumable launcher around run.R (docs/R4_REFIT.md). The run continues
# from the keyed draw records, so starting it again after a reboot resumes it.
#
#   powershell -NoProfile -ExecutionPolicy Bypass -File analysis/r4/refit/launch.ps1 -Detach
#   powershell -NoProfile -ExecutionPolicy Bypass -File analysis/r4/refit/launch.ps1 -Status
#
# -Detach creates the process through WMI, so it is not a child of the calling shell
# and survives that shell or agent being closed. An exclusive lock file allows one
# launcher at a time. To stop: create tmp/r4/refit/STOP (no restart after the current
# run.R ends) and, to stop at once, end the launcher's process tree with
# taskkill /PID <launcher pid> /T /F. Do not edit run.R or worker.R while it runs.
param(
  [switch]$Detach,
  [switch]$Status,
  [int]$MaxRestarts = 30,
  [string]$Rscript = ""
)

$ErrorActionPreference = "Stop"
$root = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot "..\..\..")).Path
Set-Location -LiteralPath $root
$scratch = Join-Path $root "tmp\r4\refit"
$logs = Join-Path $scratch "logs"
New-Item -ItemType Directory -Force $logs | Out-Null
$lockPath = Join-Path $scratch "launcher.lock"
$statusLog = Join-Path $logs "launcher.log"
$stopFile = Join-Path $scratch "STOP"
$done = "Tables, figures and the WP5 prediction file written"

function Write-Status([string]$Message) {
  Add-Content -LiteralPath $statusLog -Encoding utf8 -Value "$(Get-Date -Format 'yyyy-MM-dd HH:mm:ss') pid=$PID $Message"
}

if (-not $Rscript) {
  $Rscript = Join-Path $env:ProgramFiles "R\R-4.6.1\bin\Rscript.exe"
  if (-not (Test-Path -LiteralPath $Rscript)) { $Rscript = (Get-Command Rscript).Source }
}

if ($Status) {
  if (Test-Path -LiteralPath $statusLog) { Get-Content -LiteralPath $statusLog -Tail 5 }
  $count = { param($dir) @(Get-ChildItem -LiteralPath $dir -Filter "draw_*.rds" -ErrorAction SilentlyContinue).Count }
  "draw records: $(& $count (Join-Path $scratch 'draws')) of 501; rerun records: $(& $count (Join-Path $scratch 'rerun\draws')) of 20"
  $latest = Get-ChildItem -LiteralPath $logs -Filter "master_detached_*.err.log" | Sort-Object LastWriteTime | Select-Object -Last 1
  if ($latest) { "--- $($latest.Name)"; Get-Content -LiteralPath $latest.FullName -Tail 6 }
  "--- processes"
  Get-CimInstance Win32_Process -Filter "Name='Rscript.exe' or Name='Rterm.exe' or Name='powershell.exe'" |
    Where-Object { $_.CommandLine -match "analysis[/\\]r4[/\\]refit[/\\](launch\.ps1|run\.R|worker\.R)" -and $_.ProcessId -ne $PID } |
    ForEach-Object { "pid $($_.ProcessId) parent $($_.ParentProcessId) ws $([math]::Round($_.WorkingSetSize/1GB,2)) GB $($_.CommandLine)" }
  exit 0
}

if ($Detach) {
  $command = "powershell.exe -NoProfile -ExecutionPolicy Bypass -WindowStyle Hidden -File `"$PSCommandPath`" -MaxRestarts $MaxRestarts -Rscript `"$Rscript`""
  $created = Invoke-CimMethod -ClassName Win32_Process -MethodName Create -Arguments @{ CommandLine = $command; CurrentDirectory = $root }
  if ($created.ReturnValue -ne 0) { throw "Could not start the detached launcher (return $($created.ReturnValue))." }
  "Started detached launcher, pid $($created.ProcessId). Log: $statusLog"
  exit 0
}

try { $lock = [System.IO.File]::Open($lockPath, "OpenOrCreate", "ReadWrite", "None") }
catch { Write-Status "another launcher holds the lock; exiting"; exit 2 }

try {
  $env:LC_ALL = "C"; $env:OMP_NUM_THREADS = "1"; $env:OPENBLAS_NUM_THREADS = "1"; $env:MKL_NUM_THREADS = "1"
  $env:R_NSIZE = "5000000"; $env:R_VSIZE = "500M"
  for ($attempt = 1; $attempt -le $MaxRestarts; $attempt++) {
    if (Test-Path -LiteralPath $stopFile) { Write-Status "STOP file present; not starting"; break }
    $stamp = Get-Date -Format "yyyyMMdd_HHmmss"
    $out = Join-Path $logs "master_detached_$stamp.out.log"
    $err = Join-Path $logs "master_detached_$stamp.err.log"
    Write-Status "attempt $attempt started (log master_detached_$stamp.err.log)"
    $process = Start-Process -FilePath $Rscript -WorkingDirectory $root -NoNewWindow -PassThru `
      -ArgumentList "--no-init-file", "analysis/r4/refit/run.R", "--draws", "500", "--workers", "2" `
      -RedirectStandardOutput $out -RedirectStandardError $err
    $null = $process.Handle  # keeps ExitCode readable after the process ends
    $process.WaitForExit()
    $complete = $process.ExitCode -eq 0 -and (Select-String -LiteralPath $err -SimpleMatch $done -Quiet)
    Write-Status "attempt $attempt ended with exit code $($process.ExitCode); complete=$([bool]$complete)"
    if ($complete) { break }
    Start-Sleep -Seconds 300
  }
}
finally { $lock.Dispose() }
