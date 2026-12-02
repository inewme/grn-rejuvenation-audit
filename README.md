# Identity-Constrained Partial Reprogramming: Pareto Optimization on Causal GRNs

Code companion for the manuscript *"Identity cost, not rejuvenation magnitude, is
predictable from gene-regulatory-network topology: a dual-objective analysis of
partial reprogramming"*.

All analyses use exclusively **public data** (GSE224438, GSE176206) and
**open-source tools** (scanpy, NetID, scNym, pyaging/Pasta, palantir).

## The framework in one minute

1. **Reconstruct** causal GRNs per condition (NetID: GENIE3 skeleton + FateCausal
   signed direction; **5-seed ensemble**, edges kept at cross-seed frequency >= 3/5).
2. **Partition** genes into an *aging-driver module* (up in old, down under
   partial reprogramming) and an *identity-maintenance module* (cell-type markers).
3. **Optimize**: exhaustive enumeration of 2-4-factor TF combinations; each
   combination is scored by network propagation
   `M = W + 0.5W^2 + 0.25W^3` on
   (i) influence on aging-driver genes (**rejuvenation objective**) and
   (ii) influence on identity regulators (**identity-drift objective**);
   keep the **Pareto frontier**.
4. **Validate** (registered, pre-specified): on the Roux pooled Yamanaka-factor
   screens the framework *fails* to rank measured rejuvenation magnitude
   (independent replication of Asiabani et al. 2025 convergence) but its
   **identity-cost predictions replicate out-of-sample in both directions** —
   SOKM ranked most identity-dangerous (rank 1/14 in both tissues) and confirmed;
   Msx1 predicted within-null (identity-safe) and confirmed.

## Repository layout

| Path | Content |
|---|---|
| `scripts/01-10_*` | SVZ (GSE224438) QC, annotation, pasta, scNym baseline |
| `scripts/11,12b,29*,fate_dynamic_robust.py` | NetID GRN pipeline + 5-seed ensemble |
| `scripts/30-46_*` | Roux screens: GRNs, registered back-validation, identity readouts |
| `scripts/47-50_*` | SVZ pasta, tAge second clock, robustness (seeds/sensitivity/LOOCV) |
| `scripts/51_druggability.py` | Translational annotation of candidate factors |
| `scripts/52-54*_` | myo_msx1 third validation (download, GRN, readouts, prediction, figure) |
| `results/pareto_svz/` | Frontiers, candidate tables, seed stability, sensitivity |
| `results/roux_scnym/` | Identity evidence (3 readouts), LOOCV |
| `results/sokm_validation/`, `results/myo_validation/` | Out-of-sample replications |
| `results/figures/` | Manuscript figures |
| `docs/manuscript_cell_systems.md` | Manuscript source |

## Reproduction

```bash
# environment
conda create -n mptr python=3.11 -y && conda activate mptr
pip install -r requirements.txt
# R 4.4.3 side: NetID 0.1.2, GENIE3, RaceID, Seurat, palantir-R deps
# (R packages installed into D:/program/bioinformaticsEnv/R/library on the original machine)

# data (public, ~4 GB)
#   GSE224438 SVZ lanes  -> data/raw/GSE224438/
#   GSE176206 screens    -> data/raw/  (msc/adipo screens + sokm + myo_msx1)
# download helper (parallel-chunk, resumable):
python scripts/52_download_myo.py

# stage 1: SVZ framework  (QC -> GRN ensembles -> modules -> Pareto)
# stage 2: registered back-validation on the screens
# stage 3: out-of-sample SOKM + Msx1 validation
python scripts/54d_myo_readouts.py && python scripts/54e_myo_prediction.py
python scripts/54f_fig4e_myo.py
```

Scripts are numbered in execution order; each header states its inputs/outputs.
Full parameter values are documented in the manuscript STAR Methods.

## License

MIT for code. Data are subject to the original GEO deposits'
terms (public, no restrictions).

## Citation

If you use the framework, please cite the manuscript (preprint DOI to be added
on bioRxiv) and the underlying methods papers: NetID (Deb et al. 2024),
scNym (Kimmel et al. 2021), Pasta (Salignon et al. 2026), pyaging (de Lima
Camillo 2024), CellOracle (Asiabani et al. used v0.22 for the compared
reanalysis).
