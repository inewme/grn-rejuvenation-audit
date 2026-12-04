# 65_pdx_ensemble.ps1: perturb-seq control-arm GRN ensemble driver (29e recipe, single label)
$R = "D:\program\bioinformaticsEnv\tools\R-4.4.3\bin\x64\Rscript.exe"
$S = "D:\code\bioinformatics\yinguojiyintiaokongwangluo\scripts"
$env:GRN_ENS_DIR = "D:\code\bioinformatics\yinguojiyintiaokongwangluo\results\netID_grn_pdx"
$lab = "PD32_control"
$seeds = @(11, 101, 1001, 4242, 987654)

$grn = "$env:GRN_ENS_DIR\$lab\GRN.rds"
if (Test-Path $grn) { Write-Output ">>> SKIP (done): $lab" } else {
  Write-Output ">>> PREP: $lab"
  $out = & $R "$S\65b_pdx_prep.R" 2>&1; $out | ForEach-Object { Write-Output "$_" }
  if ($LASTEXITCODE -ne 0) { Write-Output ">>> PREP FAILED"; exit 1 }
  foreach ($sd in $seeds) {
    Write-Output ">>> SEED $sd : $lab"
    $out = & $R "$S\65c_pdx_one_seed.R" $lab $sd 2>&1; $out | ForEach-Object { Write-Output "$_" }
    if ($LASTEXITCODE -ne 0) { Write-Output ">>> SEED FAILED: $lab seed=$sd" }
    Start-Sleep -Seconds 3
  }
  Write-Output ">>> AGGREGATE: $lab"
  $out = & $R "$S\29d_aggregate.R" $lab 2>&1; $out | ForEach-Object { Write-Output "$_" }
  Write-Output ">>> EXIT: $lab (code=$LASTEXITCODE)"
}
Write-Output "PDX_ENSEMBLE_DONE"
