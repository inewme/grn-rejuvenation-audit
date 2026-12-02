# Per-run isolated process driver for GRN ensemble pipeline (ASCII only for PS5 compatibility)
$R = "D:\program\bioinformaticsEnv\tools\R-4.4.3\bin\x64\Rscript.exe"
$Script = "D:\code\bioinformatics\yinguojiyintiaokongwangluo\scripts\29_grn_ensemble.R"
$labels = @(
  "Astrocyte_qNSC_old_control", "Astrocyte_qNSC_old_svz_PR",
  "OPC_old_control", "OPC_old_svz_PR",
  "Oligodendrocyte_old_control", "Oligodendrocyte_old_svz_PR",
  "Microglia_old_control", "Microglia_old_svz_PR",
  "Neuroblast_old_control", "Neuroblast_old_svz_PR",
  "Endothelial_old_control", "Endothelial_old_svz_PR",
  "Cycling_old_control", "Cycling_old_svz_PR"
)
foreach ($lab in $labels) {
  Write-Output ">>> LAUNCH: $lab"
  $out = & $R $Script $lab 2>&1
  $out | ForEach-Object { Write-Output "$_" }
  Write-Output ">>> EXIT: $lab (code=$LASTEXITCODE)"
  Start-Sleep -Seconds 5
}
Write-Output "ALL_DRIVER_DONE"
