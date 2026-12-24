# Detached, resumable launcher for the Round 4 WP1 random-panel run. From the repository root:
#   powershell -File analysis/r4/nulls/launch.ps1 [-Workers 2]     start (returns at once)
#   powershell -File analysis/r4/nulls/launch.ps1 -Status          progress
#   powershell -File analysis/r4/nulls/launch.ps1 -Stop            stop supervisor and workers
# The supervisor is created through WMI, so it does not belong to the calling shell and keeps
# running if that shell or agent is interrupted. It keeps up to -Workers R workers alive until no
# task remains, the 24 CPU-hour cap is reached, or workers repeatedly fail. After a reboot or a
# stop, run the start command again: completed fits are reused.
param([int]$Workers = 2, [int]$WallSeconds = 6900, [switch]$Status, [switch]$Stop, [switch]$Supervise,
      [string]$Rscript = "C:/Program Files/R/R-4.6.1/bin/Rscript.exe")
$ErrorActionPreference = "Stop"
$root = (Resolve-Path (Join-Path $PSScriptRoot "../../..")).Path
Set-Location $root
$dir = Join-Path $root "tmp/r4/nulls/panels"
$log = Join-Path $dir "supervisor.log"
New-Item -ItemType Directory -Force (Join-Path $dir "logs") | Out-Null

function Get-NullsProcess([string]$pattern) {
  Get-CimInstance Win32_Process | Where-Object { $_.ProcessId -ne $PID -and $_.CommandLine -match $pattern }
}
$workerPattern = 'r4[/\\]nulls[/\\]panels\.R"?\s+"?--wall-seconds'
$supervisorPattern = 'r4[/\\]nulls[/\\]launch\.ps1.*-Supervise'

if ($Stop) {
  @(Get-NullsProcess $supervisorPattern) + @(Get-NullsProcess $workerPattern) |
    ForEach-Object { Stop-Process -Id $_.ProcessId -Force -ErrorAction SilentlyContinue; "stopped $($_.ProcessId)" }
  return
}
if ($Status) {
  "supervisor PIDs: " + ((@(Get-NullsProcess $supervisorPattern) | ForEach-Object ProcessId) -join ", ")
  "worker PIDs: " + ((@(Get-NullsProcess $workerPattern) | ForEach-Object ProcessId) -join ", ")
  $cpu = 0.0
  Get-ChildItem (Join-Path $dir "cpu") -Filter *.txt | ForEach-Object { $cpu += [double](Get-Content $_.FullName -TotalCount 1) }
  "CPU hours: {0:N2} of 24" -f ($cpu / 3600)
  "checkpoint files: {0} of 550" -f @(Get-ChildItem $dir -Filter *.rds).Count
  if (Test-Path $log) { Get-Content $log -Tail 8 }
  return
}
if ($Workers -lt 1 -or $Workers -gt 2) { throw "Use 1 or 2 workers." }

if (-not $Supervise) {
  if (Get-NullsProcess $supervisorPattern) { throw "A supervisor is already running (see -Status)." }
  if (Get-NullsProcess $workerPattern) { throw "A panel worker is already running (see -Status)." }
  $command = "powershell.exe -NoProfile -ExecutionPolicy Bypass -WindowStyle Hidden -File `"$PSCommandPath`" -Supervise -Workers $Workers -WallSeconds $WallSeconds -Rscript `"$Rscript`""
  $result = Invoke-CimMethod -ClassName Win32_Process -MethodName Create `
    -Arguments @{ CommandLine = $command; CurrentDirectory = $root }
  if ($result.ReturnValue -ne 0) { throw "Process creation failed with code $($result.ReturnValue)." }
  "supervisor started, PID $($result.ProcessId); log: $log"
  return
}

# ---- Supervisor (detached) ----
$env:LC_ALL = "C"; $env:OMP_NUM_THREADS = "1"; $env:OPENBLAS_NUM_THREADS = "1"
function Write-Log([string]$text) { Add-Content -Path $log -Encoding ascii -Value ("{0} {1}" -f (Get-Date -Format "yyyy-MM-dd HH:mm:ss"), $text) }
function Remove-DeadLocks {
  Get-ChildItem (Join-Path $dir "locks") -Directory -ErrorAction SilentlyContinue | ForEach-Object {
    $pidFile = Join-Path $_.FullName "pid"
    $owner = if (Test-Path $pidFile) { [int](Get-Content $pidFile -TotalCount 1) } else { 0 }
    if ($owner -and (Get-Process -Id $owner -ErrorAction SilentlyContinue)) { return }
    if (-not $owner -and $_.CreationTime -gt (Get-Date).AddMinutes(-1)) { return }
    Remove-Item -Recurse -Force $_.FullName
    Write-Log "removed stale lock $($_.Name)"
  }
}
function Get-Remaining {
  $out = & $Rscript "analysis/r4/nulls/panels.R" "--remaining"
  if ($LASTEXITCODE -ne 0) { return -1 }
  return [int]($out | Select-Object -Last 1)
}

try {
  Write-Log "supervisor PID $PID started with $Workers worker(s)"
  $active = @{}
  $failures = 0
  $started = 0
  while ($true) {
    foreach ($id in @($active.Keys)) {
      $p = $active[$id]
      if ($p.HasExited) {
        Write-Log "worker $id exit $($p.ExitCode)"
        if ($p.ExitCode -eq 0) { $failures = 0 } else { $failures++ }
        $active.Remove($id)
      }
    }
    Remove-DeadLocks
    if (Test-Path (Join-Path $dir "cap_reached")) { if ($active.Count -eq 0) { Write-Log "CPU cap reached"; break } }
    elseif ($failures -ge 6) { if ($active.Count -eq 0) { Write-Log "STOPPED: six consecutive worker failures"; break } }
    elseif ($active.Count -lt $Workers) {
      $remaining = Get-Remaining
      if ($remaining -eq 0 -and $active.Count -eq 0) { Write-Log "all tasks complete"; break }
      $free = (Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory / 1MB
      $locked = @(Get-ChildItem (Join-Path $dir "locks") -Directory -ErrorAction SilentlyContinue).Count
      if ($remaining -gt $locked -and $free -ge 3) {
        $started++
        $stamp = "{0}_{1}" -f (Get-Date -Format "yyyyMMdd_HHmmss"), $started
        $p = Start-Process -FilePath $Rscript -NoNewWindow -PassThru `
          -ArgumentList "analysis/r4/nulls/panels.R", "--wall-seconds", $WallSeconds `
          -RedirectStandardOutput (Join-Path $dir "logs/$stamp.out") -RedirectStandardError (Join-Path $dir "logs/$stamp.err")
        $null = $p.Handle
        $active[$p.Id] = $p
        Write-Log ("worker {0} started; {1} tasks remaining; {2:N1} GB free" -f $p.Id, $remaining, $free)
        Start-Sleep -Seconds 60
        continue
      }
    }
    Start-Sleep -Seconds 30
  }
  Write-Log "supervisor finished"
} catch {
  Write-Log "supervisor error: $($_.Exception.Message)"
  throw
}
