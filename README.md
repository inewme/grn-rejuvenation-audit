# Network-propagation audit of GRN-based partial-reprogramming predictions

Companion repository for the manuscript *"Network-propagation topology shows no detectable ranking of rejuvenation magnitude or factor-level identity cost among reprogramming combinations"* (Lianqing Huang; submitted to *Science China Life Sciences*).

## What this repository contains

- **Scripts `01`–`66`** (`scripts/`): the complete, ordered analysis pipeline — SVZ lineage GRN construction and Pareto search, pooled Yamanaka-factor screen (Roux et al., GSE176206) back-validation, identity-axis quantification (scNym composition, pseudobulk and per-cell drift), in-vivo lane and SOKM/Msx1 out-of-sample tests, the post-hoc audit suite (61–62), and the factor-level back-validation on a single-TF Perturb-seq rejuvenation screen (63–66; Sengstack et al., PNAS 2026).
- **Final tables and figures** (`results/`, `results/figures/`): every number reported in the manuscript is sourced from these files (see `CHANGELOG.md` for the manuscript-version → file mapping).
- **Supplementary Methods S1**: procedure-level documentation of every script, including parameters and sensitivity analyses (in `docs/SCLS_submission/`).
- **Data manifests** (`results/manifests/`): provenance manifests for all processed inputs. No raw or processed single-cell data are stored here — all data are public (GSE224438, GSE176206, and the deposited count matrix of Sengstack et al. 2026) and are re-downloaded/re-derived by the prep scripts.

## Key result

GRN network-propagation predictions, audited end-to-end, show no detectable ranking of measured rejuvenation magnitude at any combination size, and identity-axis information is carried by combination size alone (conditional increment |Δ| < 0.05 after size correction); a factor-level back-validation at size = 1 (187 single-TF perturbation groups) confirms the demarcation (all |ρ| ≤ 0.09, permutation-calibrated). The audit pipeline itself — permutation-calibrated joint nulls, size-stratified and trivial-predictor controls, circularity and coverage controls — is intended as a reusable methodology for auditing network-based perturbation predictions.

## Reproduction

1. Download the public data per `results/manifests/` and the prep scripts.
2. Run scripts `01`–`66` in numeric order (R 4.4.3 with Seurat 5.5/NetID; Python 3.11 with scanpy 1.11.5; see Supplementary Methods S1 for per-script parameters).
3. Regenerate figures with scripts `44`, `49e`, `54f`, `58`.

`CHANGELOG.md` reconciles manuscript versions (v0.1–v0.4) to repository state (v3.1–v3.6).

## Contact

Lianqing Huang — ihwork@163.com (ORCID 0009-0001-7723-066X)
