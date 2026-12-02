# Ensemble driver v2: prep once, one process per seed, then aggregate (ASCII only)
$R = "D:\program\bioinformaticsEnv\tools\R-4.4.3\bin\x64\Rscript.exe"
$S = "D:\code\bioinformatics\yinguojiyintiaokongwangluo\scripts"
$labels = @(
  "Astrocyte_qNSC_old_control", "Astrocyte_qNSC_old_svz_PR",
  "OPC_old_control", "OPC_old_svz_PR",
  "Oligodendrocyte_old_control", "Oligodendrocyte_old_svz_PR",
  "Microglia_old_control", "Microglia_old_svz_PR",
  "Neuroblast_old_control", "Neuroblast_old_svz_PR",
  "Endothelial_old_control", "Endothelial_old_svz_PR",
  "Cycling_old_control", "Cycling_old_svz_PR"
)
$seeds = @(11, 101, 1001, 4242, 987654)

foreach ($lab in $labels) {
  $grn = "D:\code\bioinformatics\yinguojiyintiaokongwangluo\results\netID_grn_ensemble\$lab\GRN.rds"
  if (Test-Path $grn) { Write-Output ">>> SKIP (done): $lab"; continue }
  Write-Output ">>> PREP: $lab"
  $out = & $R "$S\29b2_prep.R" $lab 2>&1; $out | ForEach-Object { Write-Output "$_" }
  foreach ($sd in $seeds) {
    Write-Output ">>> SEED $sd : $lab"
    $out = & $R "$S\29c_one_seed.R" $lab $sd 2>&1; $out | ForEach-Object { Write-Output "$_" }
    if ($LASTEXITCODE -ne 0) { Write-Output ">>> SEED FAILED: $lab seed=$sd" }
    Start-Sleep -Seconds 3
  }
  Write-Output ">>> AGGREGATE: $lab"
  $out = & $R "$S\29d_aggregate.R" $lab 2>&1; $out | ForEach-Object { Write-Output "$_" }
  Write-Output ">>> EXIT: $lab (code=$LASTEXITCODE)"
}
Write-Output "ALL_ENSEMBLE_V2_DONE"
