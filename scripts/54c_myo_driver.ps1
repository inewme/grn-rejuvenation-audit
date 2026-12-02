# 54c_myo_driver.ps1: myo GRN ensemble driver (fate prep -> 5 seeds -> aggregate)
$env:GRN_ENS_DIR = "D:/code/bioinformatics/yinguojiyintiaokongwangluo/results/netID_grn_myo"
$R = "D:\program\bioinformaticsEnv\tools\R-4.4.3\bin\Rscript.exe"
$S = "D:\code\bioinformatics\yinguojiyintiaokongwangluo\scripts"
$labels = @("Myo_AdipoA_Tgneg", "Myo_LungMyo_Tgneg")
$seeds = @(11, 101, 1001, 4242, 987654)
foreach ($lab in $labels) {
  & $R "$S\54b_myofate_prep.R" $lab 2>&1 | Out-File -Append "$S\..\results\myo_grn_log.txt"
  foreach ($sd in $seeds) {
    & $R "$S\29c_one_seed.R" $lab $sd 2>&1 | Out-File -Append "$S\..\results\myo_grn_log.txt"
  }
  & $R "$S\29d_aggregate.R" $lab 2>&1 | Out-File -Append "$S\..\results\myo_grn_log.txt"
}
"MYO_GRN_ALL_DONE" | Out-File -Append "$S\..\results\myo_grn_log.txt"
