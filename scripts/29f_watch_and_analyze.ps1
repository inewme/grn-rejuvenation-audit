# Watch ensemble v2 driver; when done, run the 3 analysis scripts sequentially (ASCII only)
$R = "D:\program\bioinformaticsEnv\tools\R-4.4.3\bin\x64\Rscript.exe"
$S = "D:\code\bioinformatics\yinguojiyintiaokongwangluo\scripts"
$log = "D:\code\bioinformatics\yinguojiyintiaokongwangluo\results\ensemble_v2_log.txt"
$deadline = (Get-Date).AddHours(4)

while ((Get-Date) -lt $deadline) {
  if ((Test-Path $log) -and (Select-String -Path $log -Pattern "ALL_ENSEMBLE_V2_DONE" -Quiet)) {
    Write-Output ">>> PIPELINE DONE, starting analysis"
    break
  }
  # bail out if driver process is gone without the DONE marker
  $driver = Get-Process powershell -ErrorAction SilentlyContinue | Where-Object { $_.Id -ne $PID }
  if (-not $driver) {
    Start-Sleep -Seconds 60
    if (-not (Select-String -Path $log -Pattern "ALL_ENSEMBLE_V2_DONE" -Quiet)) {
      Write-Output ">>> WARNING: no powershell driver found and no DONE marker; running analysis anyway"
    }
    break
  }
  Start-Sleep -Seconds 60
}

foreach ($script in @("24b_diff_grn_ensemble.R", "25b_grn_stability_ensemble.R", "24c_freq_diff_ensemble.R")) {
  Write-Output (">>> RUN " + $script)
  $out = & $R (Join-Path $S $script) 2>&1; $out | ForEach-Object { Write-Output "$_" }
  Write-Output (">>> EXIT " + $script + " code=" + $LASTEXITCODE)
}
$n = (Get-ChildItem "D:\code\bioinformatics\yinguojiyintiaokongwangluo\results\netID_grn_ensemble" -Recurse -Filter GRN.rds).Count
Write-Output ("GRN_COUNT=" + $n)
Write-Output "ANALYSIS_WATCHER_DONE"
