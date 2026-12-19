# Supplementary Methods S1 — script-level procedures

This supplement lists every analysis script (`01`–`69`) cited in the manuscript, in pipeline order, with the procedure each implements and the manuscript section or figure it supports. Script numbers are repository identifiers (files `NNb`, `NNc`, … are variants of script `NN`); scripts `33`–`39` were not used and their numbers are skipped. Development-stage inspection and debugging utilities are retained in the archived repository for provenance and are marked as such; they are not steps of the analysis pipeline. Full source code, per-script parameters and outputs are archived on Zenodo (concept DOI: 10.5281/zenodo.24833640, which always resolves to the latest archived version; version records: 10.5281/zenodo.24833641 for v1.0.0, 10.5281/zenodo.25115531 for v1.0.1, 10.5281/zenodo.25391211 for v1.1.0, 10.5281/zenodo.25393050 for v1.1.1, and 10.5281/zenodo.25403979 for v1.1.2 — **v1.1.2 should be cited for reproduction**, as it contains the self-loop correction, the Pareto-frontier fix, the forward-orientation sensitivity and the rerun pipeline whose results the manuscript reports), mirroring the live repository (https://github.com/inewme/grn-rejuvenation-audit). No analysis step was modified after the pre-specified back-validation was run, except where the manuscript states the post-hoc provenance of the audit; scripts `61`–`62` are post-hoc audit additions, scripts `63`–`66` implement the factor-level back-validation of Section 2.8, script `67` the size-normalized re-audit of Section 2.3, script `68` the power/strength audit of Section 2.8, and script `69` the TRRUST gold-standard audit of Section 2.8 (Section I), all from the current revision round.

## A. Data acquisition and single-cell preprocessing (Methods, SVZ processing)

**01_qc_gse224438.py** *(supports Methods (SVZ processing))* — Downloads the six SVZ-targeted lanes of GSE224438, converts the deposited h5 matrices to h5ad, applies QC thresholds (500–60,000 counts, 200–7,000 genes, mitochondrial fraction < 10%; lane GSM7022375 retained under the same thresholds) and concatenates the two lanes per condition.

**01b_inspect_features.py** *(supports development-stage utility)* — Inspects raw feature files of each lane for gene naming and the absence of antibody/hashtag features before preprocessing (development-stage inspection).

**02_install_r_deps.R** *(supports environment setup)* — Installs the R dependency stack required to run NetID into the local library.

**03_netID_smoke_test.R** *(supports environment check)* — Runs NetID on a toy matrix to validate the installation.

**03b_test_parallel.R** *(supports environment check)* — Verifies parallel-worker settings for NetID on the analysis machine.

**04_preprocess_svz.py** *(supports Methods (SVZ processing))* — Normalizes counts, selects highly variable genes and prepares PCA inputs for the SVZ object.

**05_cluster_svz.py** *(supports Methods (SVZ processing))* — PCA, Leiden clustering (resolution sweep) and UMAP embedding of the SVZ data.

**06_annotate_age.py** *(supports Methods (SVZ processing))* — Cell-type and condition annotation; produces the 14-cluster annotation (11 lineages, cycling state, PR-appearing neuron cluster, low-quality cluster) and the annotated object.

**07_pseudobulk_age.py** *(supports Methods (Transcriptomic-age); Section 2.5)* — Pasta transcriptomic-age scoring of SVZ cells (pastamouse through pyaging); writes per-cell Pasta ages used for all downstream rejuvenation fractions.

**08_scnym_identity.py** *(supports Methods (Identity mapping); Section 2.2)* — scNym reference mapping of young cells onto old controls per type; produces identity-confidence statistics (median, q05).

**08b_scnym_predict.py** *(supports Section 2.2)* — scNym confidence prediction for the PR groups with the trained transfer; per-type confidence summaries.

**fate_dynamic_robust.py** *(supports Methods (fate dynamics))* — Diffusion maps, velocity pseudotime and palantir fate probabilities on PR cells; root-cell selection by lowest proliferation score.

## B. Screen datasets (Roux): identity, composition and Pasta (Section 2.3)

**09_roux_pasta.py** *(supports Section 2.3, Fig 2a)* — Pasta scoring of the Roux msc/adipo screens; computes the measured Pasta shift per OSKM subset used as the rejuvenation-ranking target.

**10_roux_identity.py** *(supports Section 2.3)* — Expression-correlation identity drift between each induced subset and its non-induced baseline in both tissues.

**13_roux_composition.py** *(supports Section 2.3)* — Cluster-composition L2 displacement readout per combination (second identity readout).

**13b_msc_cluster_local.py** *(supports Section 2.3)* — Local re-clustering of the msc screen to stabilize the composition readout.

## C. GRN inference: NetID runs and five-seed ensembles (Methods, Ensemble GRN)

**11_prep_grn_metacells.py** *(supports Methods (Ensemble GRN))* — Attempts kmeans metacell aggregation (25 units) per type and condition for NetID input; the metacell path degraded resolution and was abandoned (development-stage). The script's retained role is gene prefiltering (≥3% detection, filter_genes(min_counts = 10)) and the run manifest used by the cell-level NetID runs (12, 12b).

**12_netID_by_type.R** *(supports Methods (Ensemble GRN))* — Runs NetID per cell type and condition on the SVZ data.

**12b_netID_global.R** *(supports Methods (Ensemble GRN))* — Runs NetID globally for the cross-type reference network.

**29_grn_ensemble.R** *(supports Methods (Ensemble GRN))* — Five-seed ensemble wrapper: per-seed NetID runs and edge aggregation into signed ensembles by sign and magnitude agreement.

**29b_run_ensemble.ps1** *(supports Methods (Ensemble GRN))* — Process driver that launches the five per-seed NetID runs with machine-level logging.

**29c_one_seed.R** *(supports Methods (Ensemble GRN))* — Single-seed NetID worker entry point invoked by the ensemble driver.

**29d_aggregate.R** *(supports Methods (Ensemble GRN))* — Aggregates per-seed edge files into the signed ensemble edge lists (edges_signed.csv) per type and condition.

**29e_driver_v2.ps1** *(supports Methods (Ensemble GRN))* — Second-generation ensemble driver with per-seed logging and resume support.

**29f_watch_and_analyze.ps1** *(supports Methods (Ensemble GRN))* — Waits for ensemble completion and triggers aggregation and summary steps.

## C2. NetID development-stage inspection and debugging utilities

The following scripts were used while interfacing with the NetID package during development and are retained on Zenodo for provenance; they are not steps of the analysis pipeline.

**14_inspect_runnetid.R** *(supports development-stage utility)* — Inspects NetID's runNetID entry points to determine expected inputs.

**15_test_fateres.R** *(supports development-stage utility)* — Tests fate-result object naming inside NetID.

**16_test_obsnames.R** *(supports development-stage utility)* — Checks cell-name compatibility between NetID and Scanpy objects.

**17_dump_netid_src.R** *(supports development-stage utility)* — Dumps NetID source functions for inspection.

**18_test_mclust.R** *(supports development-stage utility)* — Tests NetID's Gaussian-mixture smoothing step.

**19_test_mclust_clean.R** *(supports development-stage utility)* — Re-tests the smoothing step with cleaned inputs.

**19b_mclust_compare.R** *(supports development-stage utility)* — Compares smoothing parameterizations.

**20_dump_runnetid.R** *(supports development-stage utility)* — Dumps intermediate runNetID outputs for format checks.

**21_dump_check.R** *(supports development-stage utility)* — Verifies dumped output consistency.

**22_qc_grn.R** *(supports development-stage utility)* — QC of inferred GRNs: edge counts and weight distributions per type.

**23_export_edges.R** *(supports development-stage utility)* — Exports inferred GRNs as edge lists (predecessor of the ensemble exporter).

**24_diff_grn.R** *(supports development-stage utility)* — Differential-edge analysis between conditions on single runs (exploratory; superseded by the propagation framework).

**24b_diff_grn_ensemble.R** *(supports development-stage utility)* — Differential-edge analysis on the ensemble (exploratory).

**24c_freq_diff_ensemble.R** *(supports development-stage utility)* — Frequency-based differential-edge variant (exploratory).

**24d_regulator_summary.R** *(supports development-stage utility)* — Summarizes top regulators per differential network (exploratory).

**25_grn_stability.R** *(supports development-stage utility)* — Edge-level stability of NetID runs across bootstraps (groundwork for the published seed-stability analysis, 49a–49b).

**25b_grn_stability_ensemble.R** *(supports development-stage utility)* — Stability analysis on the ensemble (groundwork).

**26_selfconsistency.R** *(supports development-stage utility)* — Self-consistency of repeated NetID runs.

**27_noise_source.R** *(supports development-stage utility)* — Diagnoses sources of run-to-run variability.

**28_debug_skeleton.R** *(supports development-stage utility)* — Skeleton script for debugging NetID internals.

**_diag_intersection.R** *(supports development-stage utility)* — Diagnostic intersection of regulator sets across modules.

## D. Roux back-validation GRNs (Section 2.3)

**30_roux_prep.py** *(supports Section 2.3)* — Prepares cell-level per-label subsets for the Roux back-validation GRNs: each combination × age subset sampled up to 600 cells (fixed seed), gene prefiltering (≥3% detection, min_counts = 10), root set to the lowest proliferation-score cell; combinations with fewer than 60 cells (hard floor for palantir/pruneKnn) are skipped and logged.

**31_roux_fate_prep.R** *(supports Section 2.3)* — Prepares Roux fate/pseudotime inputs for NetID.

**32_roux_driver.ps1** *(supports Section 2.3)* — Process driver for the per-tissue NetID ensemble runs.

## E. SVZ modules, master regulators and dual-objective optimization (Sections 2.1–2.2)

**40_modules_svz.py** *(supports Section 2.1)* — Pseudobulk aging-driver and identity modules per type: aging-driver module as genes up in old control (log2fc > 0.5) and down under PR (log2fc < −0.25), identity module as type markers (type-vs-rest log2fc > 1.0).

**40b_module_tf_edges.py** *(supports Section 2.1)* — TF-to-module signed Spearman edges per type (|rho| >= 0.3, top 5 per module gene) computed on log1p expression within type. Self-pairs are excluded: a module gene that is itself a pool TF correlates with itself at ρ = 1 by construction, and the previous pipeline version's 1,048 such TF→itself edges (across the seven types) inflated both optimization objectives downstream (fixed in this revision round; manuscript 2.2 and Limitations 9; 493–2,043 edges per type after the fix).

**41_master_regulators.R** *(supports Section 2.1)* — Master-regulator scoring (summed module influence x PR-GRN eigenvector centrality); builds candidate pools: aging top-50 minus identity top-30, OSKM factors excluded.

**42_pareto_optimizer.py** *(supports Section 2.2, Table 2)* — Exhaustive 2–4-factor enumeration per type; three-step network propagation (W, W^2 damped, W^3); Pareto frontier on (rejuvenation, drift); OSK/EZH2 reference baselines; representative selection and controls. Runs on the self-loop-excluded 40b edge tables; rejuvenation/drift fractions use a 10^-12 floor guard on the per-type maxima, which are exactly zero in Microglia/Cycling (rejuvenation) and OPC/Microglia/Neuroblast/Cycling (drift) after the correction — flagged in the outputs. In v1.1.1 the Pareto routine was corrected: the previous version swept the objective plane in the wrong direction, retaining dominated combinations and discarding non-dominated ones; the archived frontiers are true non-dominated sets. In v1.1.2 the script also emits forward_orientation_sensitivity.csv — per-type forward-orientation (M[module, TF], influence delivered to the modules) pool maxima and OSK fractions. Under the forward reading all seven types carry nonzero pool rejuvenation scores (pool maxima 4.2-5.6 raw; the received-orientation rejuvenation degeneracy of Microglia/Cycling disappears, as expected for regulator-defined pools), the identity-drift degeneracy persists in OPC/Microglia/Neuroblast/Cycling under both readings, and the OSK-topology correlation remains null (rho = 0.10, exact permutation p = 0.95 over 120 label permutations on the five anchor-bearing types).

## F. Back-validation and SVZ validation analyses (Section 2.3)

**43_roux_validation.py** *(supports Section 2.3)* — Pre-specified back-validation: rank correlations between predicted and measured Pasta shift across the 15 OSKM subsets, with permutation nulls.

**43b_roux_validation_v2.py** *(supports Section 2.3, Fig 2a)* — Validation variant implementing the alternative tissue-specific expression-coupling prediction scheme.

**44_figures_tables.py** *(supports Table 2)* — Builds the candidate table (rejuvenation fractions, per-factor efficiency, per-factor functional classes, pool size) and control summaries; source of Table 2.

**45_roux_scnym.py** *(supports Section 2.3)* — End-to-end scNym confidence readout for every screen combination (third identity readout).

**45b_roux_scnym_summary.py** *(supports Section 2.3)* — Summarizes scNym readouts into the per-combination identity table.

**46_identity_evidence.py** *(supports Section 2.3, Fig 3)* — Identity-axis evidence assembly: per-readout Spearman correlations, Fisher combination, permutation joint-null calibration.

**47_svz_pasta.py** *(supports Section 2.5)* — Pasta per-cell ages on the SVZ; valid-type summary (span >= 1 year-equivalent) and pooled rejuvenation fractions.

## G. Out-of-sample validations: SOKM timecourses and myogenic Msx1 (Section 2.4, Fig 4)

**48_inspect_sokm_msx1.py** *(supports development-stage utility)* — Inspection of the deposited SOKM timecourse and myogenic Msx1 matrices before validation (no outputs used downstream).

**48b_inspect_obs_h5py.py** *(supports development-stage utility)* — Low-level h5py inspection of h5ad obs structures (development-stage).

**48c_inspect_layout.py** *(supports development-stage utility)* — Layout/orientation checks of the deposited timecourse files (development-stage).

**48d_sokm_validation.py** *(supports Section 2.4, Fig 4a–c)* — Out-of-sample SOKM validation: identity drift of every age x treatment group against its same-age transgene baseline; per-cell identity drift and Pasta age along pseudotime.

**49e_fig4_sokm.py** *(supports Fig 4a–d)* — Produces Figure 4 panels a–d.

**52_download_myo.py** *(supports Fig 4e)* — Downloads the myogenic Msx1 experiment datasets.

**53_myo_inspect.py** *(supports Fig 4e)* — QC and inspection of the myogenic matrices.

**54a_myo_prep.py** *(supports Fig 4e)* — Preprocesses the myogenic datasets per the pre-specified back-validation design (QC, normalization, source separation).

**54b_myofate_prep.R** *(supports Fig 4e)* — Prepares myogenic fate/pseudotime inputs for NetID.

**54c_myo_driver.ps1** *(supports Fig 4e)* — Process driver for the myogenic NetID ensemble runs.

**54d_myo_readouts.py** *(supports Fig 4e)* — Measured identity displacement of Msx1 in both myogenic sources.

**54e_myo_prediction.py** *(supports Fig 4e)* — Framework prediction for Msx1 against random single-TF nulls.

**54f_fig4e_myo.py** *(supports Fig 4e)* — Produces Figure 4 panel e.

## H. Robustness, second clock, translational annotation, post-hoc audit (Sections 2.3, 2.5, 2.7)

**49a_seed_edges.R** *(supports Section 2.7)* — Exports per-seed GENIE3 importance networks for the seed-stability analysis.

**49b_seed_stability.py** *(supports Section 2.7)* — Seed-stability of edges and propagation scores across the five seeds. After the self-loop correction, score correlations are reported only where variance exists (pool scores are exactly zero in Microglia/Cycling and pool drift in OPC/Microglia/Neuroblast/Cycling); top-candidate agreement is 1.0 in all seven types.

**49c_loocv.py** *(supports Section 2.7)* — Leave-one-out perturbation of network topology and its effect on predictions.

**49d_sensitivity.py** *(supports Section 2.7)* — Damping and threshold sensitivity of the propagation score: damping 0.25/0.5/0.75 variants and a top-30 pool trim; per type it reports damping frontier Jaccards, top-pick agreement, the damping-variant rejuvenation-score correlation (Pearson over the full combo space), the pool-30 top-pick agreement, and — from v1.1.2 — pool30_rej_rho, the full-pool versus trimmed-pool rejuvenation-score Pearson correlation over the shared combination space (combos entirely within the top-30).

**50_tage_svz.py** *(supports Section 2.7)* — tAge clock on 21 SVZ pseudobulk samples (young controls as reference); comparison with the pastamouse ordering.

**51_druggability.py** *(supports Discussion; Table 2 columns)* — Knowledge-based translational annotation of candidate factors: direct/pathway/protein-modulator precedents and AAV-packaging feasibility, in evidence tiers. Regenerated for the corrected representative set (v1.1.1; 6/22 unique representative factors with precedents).

**55_identity_axis_robustness.py** *(supports Section 2.3)* — Post-hoc audit of the identity axis: recomputation of predicted drift with the calibrated aging threshold, permutation joint null, size-stratified correlations, same-size SOKM control and young-GRN control.

**55b_adipo_cluster_local.py** *(supports Section 2.3)* — Local re-clustering of the adipo screen enabling the composition readout there; reproduced the msc recipe (13b) on adipo.

**56_m1_osk_table.py** *(supports Section 2.5)* — OSK-topology influence table per type: predicted OSK influence, selected-representative capacity and measured rejuvenation fractions.

**57_tf_status.py** *(supports Section 2.1)* — DNA-binding status classification of candidate factors (77% DNA-binding figure: 17 of the 22 representative factors after the pipeline corrections).

**58_fig3_audited.py** *(supports Fig 3)* — Regenerates Figure 3 from the audited identity-axis numbers.

**59_p0_round2_checks.py** *(supports Sections 2.3, 2.5)* — Post-hoc audit additions: size-only trivial-predictor control with its own permutation joint null, OSK-topology confidence interval (Fisher-z and exact permutation), frontier-vs-representative diagnostics, lane-stratified Pasta fractions.

**60_module_circularity.py** *(supports Section 2.7)* — Module-circularity sensitivity: aging-driver module redefined as old-vs-young up-regulation only (PR-down criterion dropped) with the full modules-edges-pools-optimization chain rerun into separate output directories. TF→module edges are rebuilt with self-pairs excluded (as 40b).

**61_partial_correlation_size.py** *(supports Section 2.3)* — Conditional (increment) test of the size claim: partial Spearman of predicted drift versus each identity readout controlling for combination size (rank-space partial correlation, permutation-calibrated over 10,000 draws) and a nested rank-regression comparison of a size-only model against size-plus-drift with Freedman–Lane permutation of the drift residuals; establishes that predicted drift adds no demonstrable information beyond factor count.

**62_osk_topology_ageup.py** *(supports Section 2.5)* — Recomputes the OSK-topology versus measured in-vivo rejuvenation correlation under the non-circular age-up-only modules (script 60 products), with the same propagation machinery, anchor logic, Fisher-z interval and exact permutation null as the primary analysis; the rank correlation is identical to the full-precision primary value (ρ = 0.600), verifying the comparison is not a module-circularity artifact.

## I. Factor-level back-validation on the single-TF Perturb-seq screen (Section 2.8)

**63_pdx_prep.py** *(supports Section 2.8)* — Parses the merged raw-count matrix of ref [16] (`exp3_merged_not_normalized.h5ad`; 36,514 cells × 36,601 genes) by streaming h5py blocks. Assigns per-cell guide identity from the 200 TF × 4 guide UMI columns plus six NT columns (top-1 guide UMI ≥ 2 and greater than the runner-up assigns the TF; CRA/CRI mode taken from the guide set with the larger UMI count): 22,838 assigned cells, 326 TF × direction groups with n ≥ 30 (192 TFs). Writes raw and log1p-CP10K pseudobulks per group and per control arm, and extracts the PD32 control arm (wild type 4,348 + NT 1,182 = 5,530 cells × 11,083 genes) as the NetID input h5ad.

**64_pdx_readouts.py** *(supports Section 2.8)* — Computes the measured readouts per perturbation group: R_rej = Pearson across cells between each cell's perturbation log2FC (log1p-CP10K) and the aging-axis log2FC (wild-type PD32 versus PD14 pseudobulk), with Spearman and age-up-restricted (19-gene module) variants; rejuvenation readout = −R_rej (ref-16 definition). Identity drift = 1 − Pearson(perturbed pseudobulk, NT pseudobulk) over all genes, with an HVG-restricted sensitivity. Outputs `readouts.csv` and the axis log2FC tables.

**65_pdx_ensemble.ps1 / 65b_pdx_prep.R / 65c_pdx_one_seed.R** *(supports Section 2.8)* — Control-arm GRN ensemble driver with the standard recipe: 65b runs palantir diffusion maps/pseudotime and pruneKnn metacell aggregation on the PD32 control arm (5,530 cells; 114 of the 200 perturbed TFs present in the gene set, written to `pdx_tfs.csv`); 65c runs RunNetID2 for five independent seeds (11, 101, 1001, 4242, 987654) in separate R processes; `29d_aggregate.R` (Section C) builds the five-seed consensus skeleton at edge frequency ≥ 3/5 with mean weights, yielding 5,737 TF–TF edges (`edges_signed.csv`).

**65d_pdx_modules.py** *(supports Section 2.8)* — Defines the Section-2.8 modules without circularity. Aging-driver module: the 19 genes with PD32-vs-PD14 wild-type pseudobulk log2FC > 0.5 (proliferation-stage axis; note that classical markers such as SERPINE1 and MKI67 decline with population doubling in these cultures, so the module is developmental rather than hallmark-derived — recorded in `cluster_diagnostics.txt`). Identity-maintenance module: the control arm's reference expression state (top 3,000 HVGs of wild-type/NT cells; no perturbation data used). Control-arm Leiden clustering is diagnosed (a proliferation gradient dominated by MKI67/CENPF cycling cells; no stable identity clusters), which is why the identity module uses the reference-state definition. Writes `modules.csv` and TF→module correlation edges (Spearman |ρ| ≥ 0.3, top-5 per gene; 40b recipe). Self-pairs are excluded from the top-5 candidate sets: a module gene that is itself a perturbed TF correlates with itself at ρ = 1 by construction, and 37 such TF→itself rows would otherwise enter the edge table and trivially top any downstream ranking (fixed in this revision round; 7,097 → 7,080 edges).

**66_pdx_factor_validation.py** *(supports Section 2.8, Fig 5)* — Factor-level tests: combined propagation graph (GRN TF–TF edges + TF→module edges; 1,634 nodes), column-normalized M = W + 0.5W² + 0.25W³; per-TF prediction = summed absolute forward influence |M[module rows, TF column]| (primary), with the reverse orientation M[TF, module] (influence received by the TF from the module; used by the SVZ candidate layer, manuscript 2.2) reported as a sensitivity (degenerate — identically zero for rejuvenation — because the aging module genes are non-TFs with no outgoing network edges). Coverage: 187 of the 326 n ≥ 30 groups (109 TFs) receive a prediction; the 139 groups whose perturbed TF is not a control-arm GRN regulator are excluded (no prediction possible — conservative for a null claim). A signal-selectivity check confirms the exclusion is not biased: the excluded TFs' measured readouts are statistically indistinguishable from the covered ones (mean rejuvenation 0.29 vs 0.28, sd 0.23 vs 0.25; identity drift 0.0055 vs 0.0058; 6.5% vs 10.2% of groups above the covered set's |rejuvenation| p90). Permutation validity: the 5,000 TF-label permutations reassign TF-level predictions across groups within each scope while leaving all readout values in place, so the null preserves both the measured-readout structure and the structural CRA/CRI reuse of the same TF-level prediction; the per-TF tests are tie-free and serve as the primary reference. Prediction degeneracy check: forward-influence predictions are strictly positive for all 187 groups but highly skewed (median 4.6 × 10⁻³ vs max 0.49); exact ties arise only from structural CRA/CRI reuse of the same TF-level prediction (109 unique values; per-TF tests are tie-free); the rank-based Spearman is invariant to this skew, and the Figure 5 prediction axes are log-scaled to show the full dynamic range. Tests: Spearman across groups (all / CRA / CRI / per-TF averaged) for both axes plus six readout and orientation sensitivities, calibrated against 5,000 TF-label permutations with Benjamini–Hochberg across the 14-test family. Self-loop edges are additionally filtered at graph assembly (0 present after the 65d fix, retained as a guard). Outputs `factor_validation.csv`, `predicted_scores.csv`, `validation_summary.md` and Figure 5. Result: all |ρ| ≤ 0.15 across the 14-test family (largest: CRA-only rejuvenation −0.154, p = 0.15), primary per-TF tests |ρ| ≤ 0.09 with p ≥ 0.34 (BH = 0.97) — no detectable factor-level ranking at size = 1 on either axis.


**67_size_normalized_audit.py** *(supports Section 2.3)* — Size-normalized re-audit of the additive identity-drift prediction on the Roux screens: starting from the audited per-combination table (identity_axis_combos.csv; n = 15 per tissue), the predicted drift is re-tested against the three identity readouts in two size-free variants — per-factor mean (drift divided by combination size) and size-regressed residual (linear regression of drift on size, residuals retained). Spearman correlations are calibrated against 5,000 readout-label permutations with fixed seed, and readout-level p-values are Fisher-combined per tissue. The raw prediction reproduces the audited joint association (msc Fisher p = 0.0024; adipo p = 0.26), while both size-free variants collapse to null in both tissues (msc per-factor p = 0.33, residual p = 0.92; adipo p = 0.91 / 0.95) — the identity-axis association is carried entirely by the additive size component. Output: size_normalized_audit.csv.


**68_power_and_strength_audit.py** *(supports Section 2.8)* — Post-hoc power and strength audit of the factor-level tests. Part A (power): Fisher-z 80%-power minimum detectable |rho| (alpha = 0.05, two-sided) per test scope — 0.266 at the primary TF level (n = 109), 0.204 all groups (n = 187), 0.293/0.280 for CRA/CRI (n = 89/98); simulation-based detection rates on the empirical prediction distribution (2,000 simulations per effect size, n = 109): 6.4% false-positive rate at rho = 0, 82% detection at rho = 0.27, 90% at rho = 0.30, 100% at rho >= 0.50; readout internal validity (CRA vs CRI mode effects, Mann-Whitney p = 5.3e-9 / 1.7e-9; variant concordance Spearman 0.956 / 0.974). Part B (strength): per-group perturbation strength (mean |log2FC|, n(|lfc| > 0.25), sd versus NT_PERT from log_pseudobulk.csv); Spearman against readouts and predictions (strength vs identity_drift_all +0.957, Pearson R2 = 0.905; strength vs predictions ~ 0); the prediction is re-tested against the strength-regressed residual of each readout (5,000 permutations): identity residual rho = +0.116 all groups (p = 0.113) / +0.164 per-TF (p = 0.090), rejuvenation residual rho = −0.041 / −0.062 (both null) — no detectable prediction signal once the strength component is removed. Output: power_strength_audit.csv.


**69_grn_goldstandard_audit.py** *(supports Section 2.8)* — Post-hoc instrument-level audit of the propagation-graph edge layers against the TRRUST v2 reference database of literature-curated human TF-target regulation (9,396 edges with Activation/Repression labels; manuscript ref 18; file archived under data/goldstandard/). Trivial self-regulation is removed on both sides: the 27 TF→itself entries of TRRUST itself are dropped (9,369 retained), and TF→itself rows are excluded from both inferred edge tables (the GRN ensemble contains none; the module layer's 37 self-pairs are already excluded at construction by script `65d`). Two edge families are evaluated on their own universes: (1) the NetID TF-TF ensemble edges (5,737 signed edges, 114 regulators): 68 gold pairs among inferred edges (135 in the 12,882-pair universe) - AUROC 0.473 (inferred-only) / 0.523 (full universe), early-precision ratio 0.93 / 1.06, permutation nulls p = 0.779 / 0.159 (1,000 and 200 shuffles, seed 42), sign concordance 20/38 = 0.526 (binomial p = 0.87), 0 gold edges within the top 50 - no TRRUST agreement. (2) The TF-to-module-gene correlation edges (7,080 edges, 31 TFs x 1,544 module targets): 16 gold pairs among inferred edges (456 in the 2.43M-pair universe) - AUROC 0.429, early-precision ratio 0.88, 0 gold edges within the top 500, permutation nulls p = 0.832 (AUROC) / 0.889 (EPR); full-universe AUROC 0.516 (permutation p = 0.005), EPR 1.45 (p = 0.010, at the 200-permutation resolution floor); sign concordance 4/10 (underpowered). Interpretation (revised from the first audit iteration, which contained an error we document openly): that iteration reported a 13-fold early-precision enrichment of the correlation layer with all 5 "recoverable" gold edges ranking in the top 50 of 7,097 edges; inspection showed every one of those top hits was a TF correlated with itself at ρ = 1 by construction (module gene = regulator), i.e. the apparent positive control was a self-pair artifact. With self-pairs excluded, neither edge layer recovers literature-curated TF-target regulation beyond a marginal full-universe tendency, so the propagation graph is not externally validated against TRRUST; the manuscript states this as an explicit boundary on the factor-level null (2.8). Output: goldstandard_audit.csv. A Kaggle-notebook port of this script is archived alongside (data/goldstandard/kaggle_69_grn_goldstandard_audit.py) for environments where the 2.43M-pair full-universe permutations exceed local capacity.
