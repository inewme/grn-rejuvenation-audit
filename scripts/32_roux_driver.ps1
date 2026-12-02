# Roux validation GRN driver: full 15 combos x 2 tissues (Aged) + Young NT reference
# Chain per label: 31_roux_fate_prep.R -> 29c_one_seed.R x5 -> 29d_aggregate.R
# Output dir: results/netID_grn_roux (via GRN_ENS_DIR env var). ASCII only.
$R = "D:\program\bioinformaticsEnv\tools\R-4.4.3\bin\x64\Rscript.exe"
$S = "D:\code\bioinformatics\yinguojiyintiaokongwangluo\scripts"
$env:GRN_ENS_DIR = "D:\code\bioinformatics\yinguojiyintiaokongwangluo\results\netID_grn_roux"
$seeds = @(11, 101, 1001, 4242, 987654)

$man = Import-Csv "D:\code\bioinformatics\yinguojiyintiaokongwangluo\data\roux_grn\manifest_roux.csv"
$labels = @($man | Where-Object { $_.skip -eq "" } | ForEach-Object { $_.label })
# optional arg1: substring filter, e.g. "msc" runs only msc labels
if ($args.Count -ge 1 -and $args[0]) {
  $filter = "$($args[0])"   # capture BEFORE scriptblock: $args is empty inside Where-Object
  $labels = @($labels | Where-Object { $_ -like "*$filter*" })
  Write-Output "FILTER: $filter -> $($labels.Count) labels"
}

foreach ($lab in $labels) {
  $prep = Join-Path $env:GRN_ENS_DIR "$lab\prep.rds"
  if (-not (Test-Path $prep)) {
    Write-Output ">>> PREP: $lab"
    $out = & $R "$S\31_roux_fate_prep.R" $lab 2>&1; $out | ForEach-Object { Write-Output "$_" }
    if ($LASTEXITCODE -ne 0) { Write-Output ">>> PREP FAILED: $lab"; continue }
  } else { Write-Output ">>> SKIP PREP (done): $lab" }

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
Write-Output "ALL_ROUX_GRN_DONE"
