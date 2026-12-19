# Supplementary Methods S1 — script-level procedures

This supplement lists every analysis script (`01`–`69`) cited in the manuscript, in pipeline order, with the procedure each implements and the manuscript section or figure it supports. Script numbers are repository identifiers (files `NNb`, `NNc`, … are variants of script `NN`); scripts `33`–`39` were not used and their numbers are skipped. Development-stage inspection and debugging utilities are retained in the archived repository for provenance and are marked as such; they are not steps of the analysis pipeline. Full source code, per-script parameters and outputs are archived on Zenodo (concept DOI: 10.5281/zenodo.24833640, which always resolves to the latest archived version; version records: 10.5281/zenodo.24833641 for v1.0.0, 10.5281/zenodo.25115531 for v1.0.1, 10.5281/zenodo.25391211 for v1.1.0, 10.5281/zenodo.25393050 for v1.1.1, and 10.5281/zenodo.25403979 for v1.1.2 — **v1.1.2 should be cited for reproduction**, as it contains the self-loop correction, the Pareto-frontier fix, the forward-orientation sensitivity and the rerun pipeline whose results the manuscript reports), mirroring the live repository (https://github.com/inewme/grn-rejuvenation-audit). No analysis step was modified after the pre-specified back-validation was run, except where the manuscript states the post-hoc provenance of the audit; scripts `61`–`62` are post-hoc audit additions, scripts `63`–`66` implement the factor-level back-validation of Results ("Factor-level back-validation at size = 1"), script `67` the size-normalized re-audit of Results ("Back-validation on the Roux screens and audit of the identity axis"), script `68` the power/strength audit of Results ("Factor-level back-validation at size = 1"), and script `69` the TRRUST gold-standard audit of Results ("Factor-level back-validation at size = 1") (Section I), all from the current revision round.

## A. Data acquisition and single-cell preprocessing (Methods, SVZ processing)

**01_qc_gse224438.py** *(supports Methods (SVZ processing))* — Downloads the six SVZ-targeted lanes of GSE224438, converts the deposited h5 matrices to h5ad, applies QC thresholds (500–60,000 counts, 200–7,000 genes, mitochondrial fraction < 10%; lane GSM7022375 retained under the same thresholds) and concatenates the two lanes per condition.

**01b_inspect_features.py** *(supports development-stage utility)* — Inspects raw feature files of each lane for gene naming and the absence of antibody/hashtag features before preprocessing (development-stage inspection).

**02_install_r_deps.R** *(supports environment setup)* — Installs the R dependency stack required to run NetID into the local library.

**03_netID_smoke_test.R** *(supports environment check)* — Runs NetID on a toy matrix to validate the installation.

**03b_test_parallel.R** *(supports environment check)* — Verifies parallel-worker settings for NetID on the analysis machine.

**04_preprocess_svz.py** *(supports Methods (SVZ processing))* — Normalizes counts, selects highly variable genes and prepares PCA inputs for the SVZ object.

**05_cluster_svz.py** *(supports Methods (SVZ processing))* — PCA, Leiden clustering (resolution sweep) and UMAP embedding of the SVZ data.

**06_annotate_age.py** *(supports Methods (SVZ processing))* — Cell-type and condition annotation; produces the 14-cluster annotation (11 lineages, cycling state, PR-appearing neuron cluster, low-quality cluster) and the annotated object.

**07_pseudobulk_age.py** *(supports Methods (Transcriptomic-age); Results ("In vivo SVZ rejuvenation and OSK topology"))* — Pasta transcriptomic-age scoring of SVZ cells (pastamouse through pyaging); writes per-cell Pasta ages used for all downstream rejuvenation fractions.

**08_scnym_identity.py** *(supports Methods (Identity mapping); Results ("Pareto optimisation and the candidate layer"))* — scNym reference mapping of young cells onto old controls per type; produces identity-confidence statistics (median, q05).

**08b_scnym_predict.py** *(supports Results ("Pareto optimisation and the candidate layer"))* — scNym confidence prediction for the PR groups with the trained transfer; per-type confidence summaries.

**fate_dynamic_robust.py** *(supports Methods (fate dynamics))* — Diffusion maps, velocity pseudotime and palantir fate probabilities on PR cells; root-cell selection by lowest proliferation score.

## B. Screen datasets (Roux): identity, composition and Pasta (Results ("Back-validation on the Roux screens and audit of the identity axis"))

**09_roux_pasta.py** *(supports Results ("Back-validation on the Roux screens and audit of the identity axis"), Fig 2a)* — Pasta scoring of the Roux msc/adipo screens; computes the measured Pasta shift per OSKM subset used as the rejuvenation-ranking target.

**10_roux_identity.py** *(supports Results ("Back-validation on the Roux screens and audit of the identity axis"))* — Expression-correlation identity drift between each induced subset and its non-induced baseline in both tissues.

**13_roux_composition.py** *(supports Results ("Back-validation on the Roux screens and audit of the identity axis"))* — Cluster-composition L2 displacement readout per combination (second identity readout).

**13b_msc_cluster_local.py** *(supports Results ("Back-validation on the Roux screens and audit of the identity axis"))* — Local re-clustering of the msc screen to stabilize the composition readout.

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

## D. Roux back-validation GRNs (Results ("Back-validation on the Roux screens and audit of the identity axis"))

**30_roux_prep.py** *(supports Results ("Back-validation on the Roux screens and audit of the identity axis"))* — Prepares cell-level per-label subsets for the Roux back-validation GRNs: each combination × age subset sampled up to 600 cells (fixed seed), gene prefiltering (≥3% detection, min_counts = 10), root set to the lowest proliferation-score cell; combinations with fewer than 60 cells (hard floor for palantir/pruneKnn) are skipped and logged.

**31_roux_fate_prep.R** *(supports Results ("Back-validation on the Roux screens and audit of the identity axis"))* — Prepares Roux fate/pseudotime inputs for NetID.

**32_roux_driver.ps1** *(supports Results ("Back-validation on the Roux screens and audit of the identity axis"))* — Process driver for the per-tissue NetID ensemble runs.

## E. SVZ modules, master regulators and dual-objective optimization (Sections 2.1–2.2)

**40_modules_svz.py** *(supports Results ("A dual-objective framework on lineage-resolved directional GRNs"))* — Pseudobulk aging-driver and identity modules per type: aging-driver module as genes up in old control (log2fc > 0.5) and down under PR (log2fc < −0.25), identity module as type markers (type-vs-rest log2fc > 1.0).

**40b_module_tf_edges.py** *(supports Results ("A dual-objective framework on lineage-resolved directional GRNs"))* — TF-to-module signed Spearman edges per type (|rho| >= 0.3, top 5 per module gene) computed on log1p expression within type. Self-pairs are excluded: a module gene that is itself a pool TF correlates with itself at ρ = 1 by construction, and the previous pipeline version's 1,048 such TF→itself edges (across the seven types) inflated both optimization objectives downstream (fixed in this revision round; manuscript 2.2 and Limitations 9; 493–2,043 edges per type after the fix).

**41_master_regulators.R** *(supports Results ("A dual-objective framework on lineage-resolved directional GRNs"))* — Master-regulator scoring (summed module influence x PR-GRN eigenvector centrality); builds candidate pools: aging top-50 minus identity top-30, OSKM factors excluded.

**42_pareto_optimizer.py** *(supports Results ("Pareto optimisation and the candidate layer"), Table 2)* — Exhaustive 2–4-factor enumeration per type; three-step network propagation (W, W^2 damped, W^3); Pareto frontier on (rejuvenation, drift); OSK/EZH2 reference baselines; representative selection and controls. Runs on the self-loop-excluded 40b edge tables; rejuvenation/drift fractions use a 10^-12 floor guard on the per-type maxima, which are exactly zero in Microglia/Cycling (rejuvenation) and OPC/Microglia/Neuroblast/Cycling (drift) after the correction — flagged in the outputs. In v1.1.1 the Pareto routine was corrected: the previous version swept the objective plane in the wrong direction, retaining dominated combinations and discarding non-dominated ones; the archived frontiers are true non-dominated sets. In v1.1.2 the script also emits forward_orientation_sensitivity.csv — per-type forward-orientation (M[module, TF], influence delivered to the modules) pool maxima and OSK fractions. Under the forward reading all seven types carry nonzero pool rejuvenation scores (pool maxima 4.2-5.6 raw; the received-orientation rejuvenation degeneracy of Microglia/Cycling disappears, as expected for regulator-defined pools), the identity-drift degeneracy persists in OPC/Microglia/Neuroblast/Cycling under both readings, and the OSK-topology correlation remains null (rho = 0.10, exact permutation p = 0.95 over 120 label permutations on the five anchor-bearing types).

## F. Back-validation and SVZ validation analyses (Results ("Back-validation on the Roux screens and audit of the identity axis"))

**43_roux_validation.py** *(supports Results ("Back-validation on the Roux screens and audit of the identity axis"))* — Pre-specified back-validation: rank correlations between predicted and measured Pasta shift across the 15 OSKM subsets, with permutation nulls.

**43b_roux_validation_v2.py** *(supports Results ("Back-validation on the Roux screens and audit of the identity axis"), Fig 2a)* — Validation variant implementing the alternative tissue-specific expression-coupling prediction scheme.

**44_figures_tables.py** *(supports Table 2)* — Builds the candidate table (rejuvenation fractions, per-factor efficiency, per-factor functional classes, pool size) and control summaries; source of Table 2.

**45_roux_scnym.py** *(supports Results ("Back-validation on the Roux screens and audit of the identity axis"))* — End-to-end scNym confidence readout for every screen combination (third identity readout).

**45b_roux_scnym_summary.py** *(supports Results ("Back-validation on the Roux screens and audit of the identity axis"))* — Summarizes scNym readouts into the per-combination identity table.

**46_identity_evidence.py** *(supports Results ("Back-validation on the Roux screens and audit of the identity axis"), Fig 3)* — Identity-axis evidence assembly: per-readout Spearman correlations, Fisher combination, permutation joint-null calibration.

**47_svz_pasta.py** *(supports Results ("In vivo SVZ rejuvenation and OSK topology"))* — Pasta per-cell ages on the SVZ; valid-type summary (span >= 1 year-equivalent) and pooled rejuvenation fractions.

## G. Out-of-sample validations: SOKM timecourses and myogenic Msx1 (Results ("Out-of-sample SOKM timecourses and Msx1"), Fig 4)

**48_inspect_sokm_msx1.py** *(supports development-stage utility)* — Inspection of the deposited SOKM timecourse and myogenic Msx1 matrices before validation (no outputs used downstream).

**48b_inspect_obs_h5py.py** *(supports development-stage utility)* — Low-level h5py inspection of h5ad obs structures (development-stage).

**48c_inspect_layout.py** *(supports development-stage utility)* — Layout/orientation checks of the deposited timecourse files (development-stage).

**48d_sokm_validation.py** *(supports Results ("Out-of-sample SOKM timecourses and Msx1"), Fig 4a–c)* — Out-of-sample SOKM validation: identity drift of every age x treatment group against its same-age transgene baseline; per-cell identity drift and Pasta age along pseudotime.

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

**49a_seed_edges.R** *(supports Results ("Robustness"))* — Exports per-seed GENIE3 importance networks for the seed-stability analysis.

**49b_seed_stability.py** *(supports Results ("Robustness"))* — Seed-stability of edges and propagation scores across the five seeds. After the self-loop correction, score correlations are reported only where variance exists (pool scores are exactly zero in Microglia/Cycling and pool drift in OPC/Microglia/Neuroblast/Cycling); top-candidate agreement is 1.0 in all seven types.

**49c_loocv.py** *(supports Results ("Robustness"))* — Leave-one-out perturbation of network topology and its effect on predictions.

**49d_sensitivity.py** *(supports Results ("Robustness"))* — Damping and threshold sensitivity of the propagation score: damping 0.25/0.5/0.75 variants and a top-30 pool trim; per type it reports damping frontier Jaccards, top-pick agreement, the damping-variant rejuvenation-score correlation (Pearson over the full combo space), the pool-30 top-pick agreement, and — from v1.1.2 — pool30_rej_rho, the full-pool versus trimmed-pool rejuvenation-score Pearson correlation over the shared combination space (combos entirely within the top-30).

**50_tage_svz.py** *(supports Results ("Robustness"))* — tAge clock on 21 SVZ pseudobulk samples (young controls as reference); comparison with the pastamouse ordering.

**51_druggability.py** *(supports Discussion; Table 2 columns)* — Knowledge-based translational annotation of candidate factors: direct/pathway/protein-modulator precedents and AAV-packaging feasibility, in evidence tiers. Regenerated for the corrected representative set (v1.1.1; 6/19 unique representative factors with precedents across the five interpretable types; the archived table retains the two degenerate types' pool-order placeholders, flagged).

**55_identity_axis_robustness.py** *(supports Results ("Back-validation on the Roux screens and audit of the identity axis"))* — Post-hoc audit of the identity axis: recomputation of predicted drift with the calibrated aging threshold, permutation joint null, size-stratified correlations, same-size SOKM control and young-GRN control.

**55b_adipo_cluster_local.py** *(supports Results ("Back-validation on the Roux screens and audit of the identity axis"))* — Local re-clustering of the adipo screen enabling the composition readout there; reproduced the msc recipe (13b) on adipo.

**56_m1_osk_table.py** *(supports Results ("In vivo SVZ rejuvenation and OSK topology"))* — OSK-topology influence table per type: predicted OSK influence, selected-representative capacity and measured rejuvenation fractions.

**57_tf_status.py** *(supports Results ("A dual-objective framework on lineage-resolved directional GRNs"))* — DNA-binding status classification of candidate factors (77% DNA-binding figure: 17 of the 22 representative factors after the pipeline corrections).

**58_fig3_audited.py** *(supports Fig 3)* — Regenerates Figure 3 from the audited identity-axis numbers.

**59_p0_round2_checks.py** *(supports Sections 2.3, 2.5)* — Post-hoc audit additions: size-only trivial-predictor control with its own permutation joint null, OSK-topology confidence interval (Fisher-z and exact permutation), frontier-vs-representative diagnostics, lane-stratified Pasta fractions.

**60_module_circularity.py** *(supports Results ("Robustness"))* — Module-circularity sensitivity: aging-driver module redefined as old-vs-young up-regulation only (PR-down criterion dropped) with the full modules-edges-pools-optimization chain rerun into separate output directories. TF→module edges are rebuilt with self-pairs excluded (as 40b).

**61_partial_correlation_size.py** *(supports Results ("Back-validation on the Roux screens and audit of the identity axis"))* — Conditional (increment) test of the size claim: partial Spearman of predicted drift versus each identity readout controlling for combination size (rank-space partial correlation, permutation-calibrated over 10,000 draws) and a nested rank-regression comparison of a size-only model against size-plus-drift with Freedman–Lane permutation of the drift residuals; establishes that predicted drift adds no demonstrable information beyond factor count.

**62_osk_topology_ageup.py** *(supports Results ("In vivo SVZ rejuvenation and OSK topology"))* — Recomputes the OSK-topology versus measured in-vivo rejuvenation correlation under the non-circular age-up-only modules (script 60 products), with the same propagation machinery, anchor logic, Fisher-z interval and exact permutation null as the primary analysis; the rank correlation is identical to the full-precision primary value (ρ = 0.600), verifying the comparison is not a module-circularity artifact.

## I. Factor-level back-validation on the single-TF Perturb-seq screen (Results ("Factor-level back-validation at size = 1"))

**63_pdx_prep.py** *(supports Results ("Factor-level back-validation at size = 1"))* — Parses the merged raw-count matrix of ref [7] (`exp3_merged_not_normalized.h5ad`; 36,514 cells × 36,601 genes) by streaming h5py blocks. Assigns per-cell guide identity from the 200 TF × 4 guide UMI columns plus six NT columns (top-1 guide UMI ≥ 2 and greater than the runner-up assigns the TF; CRA/CRI mode taken from the guide set with the larger UMI count): 22,838 assigned cells, 326 TF × direction groups with n ≥ 30 (192 TFs). Writes raw and log1p-CP10K pseudobulks per group and per control arm, and extracts the PD32 control arm (wild type 4,348 + NT 1,182 = 5,530 cells × 11,083 genes) as the NetID input h5ad.

**64_pdx_readouts.py** *(supports Results ("Factor-level back-validation at size = 1"))* — Computes the measured readouts per perturbation group: R_rej = Pearson across cells between each cell's perturbation log2FC (log1p-CP10K) and the aging-axis log2FC (wild-type PD32 versus PD14 pseudobulk), with Spearman and age-up-restricted (19-gene module) variants; rejuvenation readout = −R_rej (ref-16 definition). Identity drift = 1 − Pearson(perturbed pseudobulk, NT pseudobulk) over all genes, with an HVG-restricted sensitivity. Outputs `readouts.csv` and the axis log2FC tables.

**65_pdx_ensemble.ps1 / 65b_pdx_prep.R / 65c_pdx_one_seed.R** *(supports Results ("Factor-level back-validation at size = 1"))* — Control-arm GRN ensemble driver with the standard recipe: 65b runs palantir diffusion maps/pseudotime and pruneKnn metacell aggregation on the PD32 control arm (5,530 cells; 114 of the 200 perturbed TFs present in the gene set, written to `pdx_tfs.csv`); 65c runs RunNetID2 for five independent seeds (11, 101, 1001, 4242, 987654) in separate R processes; `29d_aggregate.R` (Section C) builds the five-seed consensus skeleton at edge frequency ≥ 3/5 with mean weights, yielding 5,737 TF–TF edges (`edges_signed.csv`).

**65d_pdx_modules.py** *(supports Results ("Factor-level back-validation at size = 1"))* — Defines the Section-2.8 modules without circularity. Aging-driver module: the 19 genes with PD32-vs-PD14 wild-type pseudobulk log2FC > 0.5 (proliferation-stage axis; note that classical markers such as SERPINE1 and MKI67 decline with population doubling in these cultures, so the module is developmental rather than hallmark-derived — recorded in `cluster_diagnostics.txt`). Identity-maintenance module: the control arm's reference expression state (top 3,000 HVGs of wild-type/NT cells; no perturbation data used). Control-arm Leiden clustering is diagnosed (a proliferation gradient dominated by MKI67/CENPF cycling cells; no stable identity clusters), which is why the identity module uses the reference-state definition. Writes `modules.csv` and TF→module correlation edges (Spearman |ρ| ≥ 0.3, top-5 per gene; 40b recipe). Self-pairs are excluded from the top-5 candidate sets: a module gene that is itself a perturbed TF correlates with itself at ρ = 1 by construction, and 37 such TF→itself rows would otherwise enter the edge table and trivially top any downstream ranking (fixed in this revision round; 7,097 → 7,080 edges).

**66_pdx_factor_validation.py** *(supports Results ("Factor-level back-validation at size = 1"), Fig 5)* — Factor-level tests: combined propagation graph (GRN TF–TF edges + TF→module edges; 1,634 nodes), column-normalized M = W + 0.5W² + 0.25W³; per-TF prediction = summed absolute forward influence |M[module rows, TF column]| (primary), with the reverse orientation M[TF, module] (influence received by the TF from the module; used by the SVZ candidate layer, manuscript 2.2) reported as a sensitivity (degenerate — identically zero for rejuvenation — because the aging module genes are non-TFs with no outgoing network edges). Coverage: 187 of the 326 n ≥ 30 groups (109 TFs) receive a prediction; the 139 groups whose perturbed TF is not a control-arm GRN regulator are excluded (no prediction possible — conservative for a null claim). A signal-selectivity check confirms the exclusion is not biased: the excluded TFs' measured readouts are statistically indistinguishable from the covered ones (mean rejuvenation 0.29 vs 0.28, sd 0.23 vs 0.25; identity drift 0.0055 vs 0.0058; 6.5% vs 10.2% of groups above the covered set's |rejuvenation| p90). Permutation validity: the 5,000 TF-label permutations reassign TF-level predictions across groups within each scope while leaving all readout values in place, so the null preserves both the measured-readout structure and the structural CRA/CRI reuse of the same TF-level prediction; the per-TF tests are tie-free and serve as the primary reference. Prediction degeneracy check: forward-influence predictions are strictly positive for all 187 groups but highly skewed (median 4.6 × 10⁻³ vs max 0.49); exact ties arise only from structural CRA/CRI reuse of the same TF-level prediction (109 unique values; per-TF tests are tie-free); the rank-based Spearman is invariant to this skew, and the Figure 5 prediction axes are log-scaled to show the full dynamic range. Tests: Spearman across groups (all / CRA / CRI / per-TF averaged) for both axes plus six readout and orientation sensitivities, calibrated against 5,000 TF-label permutations with Benjamini–Hochberg across the 14-test family. Self-loop edges are additionally filtered at graph assembly (0 present after the 65d fix, retained as a guard). Outputs `factor_validation.csv`, `predicted_scores.csv`, `validation_summary.md` and Figure 5. Result: all |ρ| ≤ 0.15 across the 14-test family (largest: CRA-only rejuvenation −0.154, p = 0.15), primary per-TF tests |ρ| ≤ 0.09 with p ≥ 0.34 (BH = 0.97) — no detectable factor-level ranking at size = 1 on either axis.


**67_size_normalized_audit.py** *(supports Results ("Back-validation on the Roux screens and audit of the identity axis"))* — Size-normalized re-audit of the additive identity-drift prediction on the Roux screens: starting from the audited per-combination table (identity_axis_combos.csv; n = 15 per tissue), the predicted drift is re-tested against the three identity readouts in two size-free variants — per-factor mean (drift divided by combination size) and size-regressed residual (linear regression of drift on size, residuals retained). Spearman correlations are calibrated against 5,000 readout-label permutations with fixed seed, and readout-level p-values are Fisher-combined per tissue. The raw prediction reproduces the audited joint association (msc Fisher p = 0.0024; adipo p = 0.26), while both size-free variants collapse to null in both tissues (msc per-factor p = 0.33, residual p = 0.92; adipo p = 0.91 / 0.95) — the identity-axis association is carried entirely by the additive size component. Output: size_normalized_audit.csv.


**68_power_and_strength_audit.py** *(supports Results ("Factor-level back-validation at size = 1"))* — Post-hoc power and strength audit of the factor-level tests. Part A (power): Fisher-z 80%-power minimum detectable |rho| (alpha = 0.05, two-sided) per test scope — 0.266 at the primary TF level (n = 109), 0.204 all groups (n = 187), 0.293/0.280 for CRA/CRI (n = 89/98); simulation-based detection rates on the empirical prediction distribution (2,000 simulations per effect size, n = 109): 6.4% false-positive rate at rho = 0, 82% detection at rho = 0.27, 90% at rho = 0.30, 100% at rho >= 0.50; readout internal validity (CRA vs CRI mode effects, Mann-Whitney p = 5.3e-9 / 1.7e-9; variant concordance Spearman 0.956 / 0.974). Part B (strength): per-group perturbation strength (mean |log2FC|, n(|lfc| > 0.25), sd versus NT_PERT from log_pseudobulk.csv); Spearman against readouts and predictions (strength vs identity_drift_all +0.957, Pearson R2 = 0.905; strength vs predictions ~ 0); the prediction is re-tested against the strength-regressed residual of each readout (5,000 permutations): identity residual rho = +0.116 all groups (p = 0.113) / +0.164 per-TF (p = 0.090), rejuvenation residual rho = −0.041 / −0.062 (both null) — no detectable prediction signal once the strength component is removed. Output: power_strength_audit.csv.


**69_grn_goldstandard_audit.py** *(supports Results ("Factor-level back-validation at size = 1"))* — Post-hoc instrument-level audit of the propagation-graph edge layers against the TRRUST v2 reference database of literature-curated human TF-target regulation (9,396 edges with Activation/Repression labels; manuscript ref 18; file archived under data/goldstandard/). Trivial self-regulation is removed on both sides: the 27 TF→itself entries of TRRUST itself are dropped (9,369 retained), and TF→itself rows are excluded from both inferred edge tables (the GRN ensemble contains none; the module layer's 37 self-pairs are already excluded at construction by script `65d`). Two edge families are evaluated on their own universes: (1) the NetID TF-TF ensemble edges (5,737 signed edges, 114 regulators): 68 gold pairs among inferred edges (135 in the 12,882-pair universe) - AUROC 0.473 (inferred-only) / 0.523 (full universe), early-precision ratio 0.93 / 1.06, permutation nulls p = 0.779 / 0.159 (1,000 and 200 shuffles, seed 42), sign concordance 20/38 = 0.526 (binomial p = 0.87), 0 gold edges within the top 50 - no TRRUST agreement. (2) The TF-to-module-gene correlation edges (7,080 edges, 31 TFs x 1,544 module targets): 16 gold pairs among inferred edges (456 in the 2.43M-pair universe) - AUROC 0.429, early-precision ratio 0.88, 0 gold edges within the top 500, permutation nulls p = 0.832 (AUROC) / 0.889 (EPR); full-universe AUROC 0.516 (permutation p = 0.005), EPR 1.45 (p = 0.010, at the 200-permutation resolution floor); sign concordance 4/10 (underpowered). Interpretation (revised from the first audit iteration, which contained an error we document openly): that iteration reported a 13-fold early-precision enrichment of the correlation layer with all 5 "recoverable" gold edges ranking in the top 50 of 7,097 edges; inspection showed every one of those top hits was a TF correlated with itself at ρ = 1 by construction (module gene = regulator), i.e. the apparent positive control was a self-pair artifact. With self-pairs excluded, neither edge layer recovers literature-curated TF-target regulation beyond a marginal full-universe tendency, so the propagation graph is not externally validated against TRRUST; the manuscript states this as an explicit boundary on the factor-level null (2.8). Output: goldstandard_audit.csv. A Kaggle-notebook port of this script is archived alongside (data/goldstandard/kaggle_69_grn_goldstandard_audit.py) for environments where the 2.43M-pair full-universe permutations exceed local capacity.

---

## J. Appendix: audit summary and details moved from the compressed main text

**Table S2. Audit summary of the identity axis, OSK topology and factor-level tests.** p-values are permutation-calibrated unless stated; "null" means the statistic lies inside the permutation null.

| Test (scope) | Statistic | p | Verdict |
|---|---|---|---|
| Roux main rejuvenation ranking, signed (msc, n = 15) | ρ = 0.03; null \|ρ\| p95 = 0.46 | ≈0.91 | null |
| Roux main rejuvenation ranking, signed (adipo, n = 15) | ρ = −0.004; null p95 = 0.49 | ≈0.99 | null |
| V1 expression coupling (adipo) | ρ = 0.67; null p95 = 0.52 | 0.0085 (Holm 0.068) | exploratory |
| V2 dose-weighted (msc) | ρ = 0.48 | 0.06 | borderline/null |
| V3/V4 GRN-normalised signed/magnitude | — | > 0.05 | null |
| Identity joint null (msc) | empirical joint p | 0.008 (nominal 0.0026) | positive |
| Identity joint null (adipo) | empirical joint p | 0.25 | null |
| Size-only trivial predictor (msc) | 0.75 / 0.65 / 0.65 vs 0.56 / 0.63 / 0.43 | <0.002 (0/500) | matched/exceeded |
| Size-only trivial predictor (adipo) | 0.36 / 0.26 / 0.42 vs 0.27 / 0.23 / 0.39 | 0.14 | matched/exceeded |
| Conditional partial correlation (both) | \|partial ρ\| ≤ 0.37 | ≥0.26 (10,000 perms) | null |
| Nested rank-regression increment (both) | Freedman–Lane | ≥0.26 | null |
| Size-normalised re-audit (msc / adipo) | Fisher p per-factor / residual | 0.33 / 0.92; 0.91 / 0.95 | null |
| SOKM same-size control | percentile | 0.77 msc / 0.32 adipo | not extreme |
| Young-GRN circularity control (msc) | 0.66 / 0.64 / 0.70 | — | reproduces/exceeds |
| OSK topology vs in-vivo rejuvenation (n = 5) | ρ = 0.60; null p95 = 0.90; 120 perms | exact 0.35 | null |
| Non-circular age-up-only modules (n = 5) | ρ = 0.600 | — | unchanged |
| Forward orientation M[module, TF] (n = 5) | ρ = 0.10; pool maxima 4.2–5.6 | exact 0.95 | null |
| Perturb-seq rejuvenation, primary TF level (n = 109) | ρ = −0.093 | 0.34 | null |
| Perturb-seq rejuvenation, all groups (n = 187) | ρ = −0.051 | 0.48 (BH 0.97) | null |
| Perturb-seq rejuvenation, CRA / CRI | −0.154 / +0.018 | 0.15 / 0.85 | null |
| Perturb-seq identity, primary / all | +0.016 / +0.003 | 0.87 / 0.97 | null |
| Strength-regressed identity / rejuvenation residual | +0.16 / −0.06 | 0.09 / 0.53 | null |
| TRRUST module–TF–gene layer | AUROC 0.43; EPR 0.88; 16 gold in 7,080 edges; 0 top-500 | — | no enrichment |
| TRRUST full universe | AUROC 0.52; EPR 1.45; 456 gold in 2.4M pairs | 0.005 / 0.01 (200-perm floor, uncorrected) | marginal |
| TRRUST NetID TF–TF layer | AUROC 0.47–0.52 | — | no agreement |

**Moved details.** Module and pool sizes: aging-driver 228–3,762 genes, identity 49–118 (48–118 in the scored file after assigning overlap genes to aging_driver), overlap 0–3, TF–gene edges 493–2,043 per type, pools 36–50 factors, 692–977 regulators per NetID run, cross-seed consensus weight correlations 0.44–0.76 versus ≈0 for single runs; single-run fixed-sketch rerun Jaccard 0.485 versus 0.091 free rerun.

Robustness numbers: seed stability — top candidate reproduced across all five seeds in every type; combo-level rejuvenation score correlation ≥0.98 (minimum 0.94, Endothelial); drift score correlations 0.996 (Astrocyte_qNSC), 0.991 (Oligodendrocyte), 1.0 (Endothelial) where drift varies; frontier Jaccard 0.85 (minimum 0.75) Astrocyte_qNSC, 0.10 (minimum 0.02) Oligodendrocyte; capacity ordering ≥0.99. Damping 0.25/0.75 — top candidate unchanged in six of seven types; Oligodendrocyte Jaccard 0.54/0.52, score correlation 0.998. Pool-30 — top pick unchanged in four of seven types; flips Oligodendrocyte, Neuroblast and Endothelial; shared-combination rejuvenation correlation 1.00. LOOCV — identity correlations positive throughout (msc 0.43–0.60 / 0.51–0.68 / 0.16–0.46; adipo 0.32–0.54 / 0.40–0.58); Fisher-combined evidence 0.007–0.10 (boundary 0.06–0.10 when the weakest readout is dropped). Second clock — tAge transferred unstably (17.9% of Entrez features missing; 4 of 7 types interpretable) and agreed in direction with Pasta in all three comparable types.

SVZ lane-level ranges (two 10x lanes per condition; animal identity not recoverable — pseudoreplication): Endothelial −0.31 to 1.08; Neuroblast −1.84 to 1.66; Oligodendrocyte −1.18 to 1.04.

Pipeline corrections: 1,048 TF→itself self-edges excluded; Pareto routine direction bug fixed and frontiers/representatives/Fig. 1 regenerated; OSK-topology correlation recomputed at full precision (ρ 0.667 → 0.600); per-type rejuvenation scales degenerate to exactly zero in Microglia and Cycling, and pool-wide drift is exactly zero in OPC, Microglia, Neuroblast and Cycling (reverse module→pool-TF edges are rare and absent in Microglia/Cycling, whose earlier nonzero scores were almost entirely self-edge artefacts).

SOKM timecourses: msc_sokm 20,272 and adipo_sokm 31,869 QC-passing cells; pseudobulk drift 0.204/0.202 (young/aged msc) and 0.200/0.176 (adipo); per-cell drift medians 0.32–0.42; composition L2 0.44–0.46 (adipo); doxycycline-only controls 0.026–0.054 (3–4× smaller); per-cell drift across pseudotime quintiles 0.48 → 0.11 (msc) and 0.55 → 0.16 (adipo); Pasta age dips to −23.3 (adipo quintile 2) then rebounds. Msx1: 1,052 QC-passing aged cells; AdipoA n = 510, LungMyo n = 247 baselines; predicted identity-influence 0.206 (null mean 0.117, p95 0.318, p = 0.094) and 0.061 (null mean 0.091, p = 0.496); measured drift 0.178 versus 0.101 (AdipoA), 0.090 versus 0.083 (LungMyo); Pasta AdipoA Tg+ −7.3 versus Tg− −11.9.

Factor-level Perturb-seq: 36,514 cells × 36,601 genes; 200 TF arms plus six non-targeting controls; 22,838 assigned cells; 326 TF × direction groups (192 TFs, n ≥ 30); PD32 control arm 5,530 cells (wild type 4,348 + non-targeting 1,182) × 11,083 genes; 5,737 consensus TF–TF edges covering 114 perturbed TFs; 187 groups (109 TFs) covered, 139 groups (83 TFs) excluded; excluded versus covered readouts: rejuvenation 0.29 versus 0.28 (sd 0.23 versus 0.25), identity drift 0.0055 versus 0.0058, 6.5% versus 10.2% above the 90th percentile. Aging module 19 genes; identity module top 3,000 HVGs; guide-positive global shift mean +0.16 (CRA) and +0.38 (CRI). 14-test family: primary TF-level, all-groups, CRA-only, CRI-only, Spearman-flavoured, age-up-restricted, direction-centred, HVG-identity, reverse-drift and related sensitivity tests. Power: 80% power excludes |ρ| ≥ 0.27 (n = 109), ≥ 0.20 (n = 187), ≥ 0.28–0.29 (n = 89–98); simulation 82% at ρ = 0.27, 90% at ρ = 0.30, 6.4% false-positive rate at ρ = 0 (95% interval 5.4–7.6%; 2,000 simulations). Strength: identity drift versus mean |log2FC| ρ = +0.96 (R² = 0.905); rejuvenation −0.54 to −0.61; identity versus rejuvenation −0.62; residuals +0.16 (p = 0.09) and −0.06 (p = 0.53); all-groups residual p = 0.11 / 0.57. Verified factors: EZH2 107th, E2F3 76th, STAT3 96th, ZFX 90th over the 114 GRN-covered TFs (102nd, 73rd, 92nd, 87th within the 109 tested TFs). TRRUST audit: 1,000 inferred-only and 200 full-universe permutations; self-pairs excluded at edge construction and in the audit (27 TRRUST self-regulation entries dropped); 456 gold pairs over 2.4 million directed node pairs; 16 recoverable gold edges among 7,080 TF–gene correlation edges.


**Table S3. Full candidate table (all representative combinations per type; values as fractions of the per-type maxima).** Rows for Microglia and Cycling are the degenerate types' pool-order placeholders retained in the archived table and are not candidates; Table 2 in the main text lists the flagship representative(s) only. Per-factor efficiency = raw rejuvenation score per factor.

| Type | Combination | Size | Rejuvenation (frac) | Drift (frac) | Per-factor efficiency | Note |
|---|---|---|---|---|---|---|
| Astrocyte_qNSC | Pcbd1 + Bcl6b | 2 | 1.000 | 1.000 | 0.042 | candidate |
| Astrocyte_qNSC | Sox10 + Bcl6b | 2 | 0.995 | 0.000 | 0.042 | candidate |
| OPC | Ahr + Cebpe | 2 | 1.000 | 0.000 | 0.024 | candidate |
| Oligodendrocyte | Rfx4 + Dab2 + Maf | 3 | 0.728 | 0.184 | 0.073 | candidate |
| Oligodendrocyte | Dab2 + Sox21 + Hlf | 3 | 0.685 | 0.182 | 0.068 | candidate |
| Oligodendrocyte | Dab2 + Maf | 2 | 0.657 | 0.179 | 0.098 | candidate |
| Oligodendrocyte | Myt1 + Maf | 2 | 0.078 | 0.004 | 0.012 | candidate |
| Oligodendrocyte | Sox21 + Hlf | 2 | 0.044 | 0.003 | 0.007 | candidate |
| Neuroblast | Ar + Egr4 + Gli1 + Isl1 | 4 | 1.000 | 0.000 | 0.114 | candidate |
| Endothelial | Msx1 + Ctf1 + Ehf + Eya2 | 4 | 1.000 | 1.000 | 0.073 | candidate |
| Endothelial | Ctf1 + Ehf + Eya2 | 3 | 0.921 | 0.000 | 0.089 | candidate |
| Microglia | Alx3 + Alx4 | 2 | 0.000 | 0.000 | 0.000 | pool-order placeholder (degenerate, not a candidate) |
| Cycling | Ahr + Ankrd7 | 2 | 0.000 | 0.000 | 0.000 | pool-order placeholder (degenerate, not a candidate) |

---

## K. Appendix: scripts 61–69 and factor-level processing detail

**Script map (61–69; scripts 01–60 are listed in the main Supplementary Methods).**

| Script | Purpose |
|---|---|
| 60_module_circularity.py | Non-circular age-up-only aging-driver modules (drops the PR-down criterion); full optimisation-chain re-run and OSK-topology recomputation under those modules |
| 61_partial_correlation_size.py | Conditional partial Spearman (predicted drift versus each readout controlling for size) and nested rank-regression comparison of a size-only model against size-plus-drift, with Freedman–Lane permutation (10,000 draws) |
| 62_osk_topology_ageup.py | OSK-topology comparison under age-up modules; forward-orientation sensitivity (M[module, TF]; pool maxima 4.2–5.6; ρ = 0.10, exact p = 0.95) |
| 63_pdx_prep.py | Single-TF Perturb-seq preprocessing: guide-level assignment and group construction |
| 64_pdx_readouts.py | Measured readouts: R_rej (and Spearman / age-up-restricted variants), identity drift (all-gene and HVG-restricted), pseudobulk construction |
| 65_pdx_ensemble.ps1 | Five-seed NetID ensemble on the PD32 control arm |
| 66_pdx_factor_validation.py | The 14-test factor-level validation family with TF-label permutations and Benjamini–Hochberg correction |
| 67_size_normalized_audit.py | Size-normalised re-audit (per-factor and residual variants; 5,000 permutations) |
| 68_power_and_strength_audit.py | Fisher-z 80%-power thresholds, simulation calibration (2,000 simulations per effect size), perturbation-strength correlations and strength-regressed residuals |
| 69_grn_goldstandard_audit.py | TRRUST gold-standard audit of both edge families |

**Perturb-seq processing detail (moved from the main text).** The merged raw-count matrix (36,514 cells × 36,601 genes; figshare doi:10.6084/m9.figshare.30898748) was processed without normalisation-mediated gene filtering beyond the screen’s own set. Per-cell guide assignment uses the four guide UMI columns per perturbed TF plus six non-targeting (NT) columns: a cell is assigned when its top guide has UMI ≥ 2 and exceeds the runner-up; the activation/interference mode is the CRA/CRI guide set carrying the larger UMI count. Pseudobulks (raw counts and log1p CPM-per-10k) are computed per group and per control arm. The reverse received orientation M[TF, module] — influence received by the TF from the module, the orientation used by the SVZ candidate layer — is degenerate in the Perturb-seq setting because the aging-module genes carry no edges in the TF–TF backbone; it is reported as a sensitivity (reverse-drift p = 0.82).

**TRRUST audit construction detail (moved from the main text).** The audit evaluates the NetID TF–TF ensemble edges and the TF→module-gene correlation edges. Self-correlation pairs are excluded from the inferred edges at construction, from the merged propagation graph, and from both the inferred edge tables and the TRRUST gold sets, dropping 27 self-regulation entries of TRRUST itself; a module gene that is itself a perturbed TF correlates with itself at ρ = 1 by construction and such pairs would trivially top any ranking. Metrics: AUROC, AUPRC, early-precision ratio with permutation nulls (1,000 permutations inferred-only, 200 full-universe, seed 42), sign concordance, and top-K enrichment. 456 gold pairs over 2.4 million directed node pairs; 16 recoverable gold edges among 7,080 TF–gene correlation edges.
