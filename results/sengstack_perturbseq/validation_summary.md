# Sengstack Perturb-seq factor-level back-validation (scripts 63-66)

- Perturbation groups analysed: 187 ({'CRI': 98, 'CRA': 89}), TFs with prediction: 109
- GRN: NetID 5-seed ensemble on PD32 WT+NT control arm (5530 cells); combined graph nodes 1634
- Modules: aging_driver = 19 age-up genes (PD32 vs PD14, lfc>0.5); identity = HVG3000 control-arm reference-profile genes
- Readouts: rejuvenation = -R_rej (Pearson, ref16 definition); identity drift = 1 - Pearson vs NT pseudobulk (all genes)
- Prediction orientation: primary = forward influence M[module_row, TF_col] (TF -> module); sensitivity 'bwd' = 42-literal M[TF_row, module_col], which is degenerate (identically 0 for rejuvenation) because the aging module genes are non-TF genes without outgoing GRN edges, unlike SVZ where module genes are TF master regulators.
- Global shift note: R_rej has a shared negative component across all guide+ groups (CRA mean 0.162, CRI mean 0.379); cross-TF rank variation is the validation target (Spearman is shift-invariant).
- Coverage/ties: 139 of 326 groups excluded (perturbed TF not a control-arm GRN regulator; 83 TFs) - no prediction possible there, conservative for a null claim. Forward-influence predictions are strictly positive for all 187 groups but highly skewed (median 1.89e-03 vs max 4.89e-01); exact ties only from structural CRA/CRI reuse of the same TF-level prediction (109 unique values; per-TF tests are tie-free); Spearman is rank-based and invariant to this scale skew.

## Main tests (all groups)

test,n,rho,null_p95,p_emp,p_bh
rej_vs_Rrej_all,187,-0.0165,0.1399,0.8274,0.9264666666666665
drift_vs_identity_all,187,-0.0139,0.1476,0.8552,0.9264666666666665
rej_bwd_vs_Rrej_all,187,,,,
drift_bwd_vs_identity_all,187,0.0173,0.1431,0.8136,0.9264666666666665
rej_vs_Rrej_spearmanReadout_all,187,0.0594,0.1448,0.4284,0.9264666666666665
rej_vs_Rrej_ageup_all,187,0.0043,0.1465,0.9516,0.9516
rej_vs_Rrej_centered_all,187,-0.0171,0.1446,0.8172,0.9264666666666665
drift_vs_identity_hvg_all,187,0.0164,0.1389,0.8194,0.9264666666666665

## All tests incl. sensitivity

test,prediction,readout,scope,n,rho,null_mean,null_p95,p_emp,p_bh
rej_vs_Rrej_all,pred_rej_fwd,rejuvenation_readout,all,187,-0.0165,0.0016,0.1399,0.8274,0.9264666666666665
rej_vs_Rrej_CRA,pred_rej_fwd,rejuvenation_readout,CRA,89,-0.089,-0.0009,0.2102,0.41,0.9264666666666665
rej_vs_Rrej_CRI,pred_rej_fwd,rejuvenation_readout,CRI,98,0.0524,-0.0011,0.1955,0.6042,0.9264666666666665
rej_vs_Rrej_pertTF,pred_rej_fwd,rejuvenation_readout,pertTF,109,-0.0457,-0.001,0.1862,0.6394,0.9264666666666665
drift_vs_identity_all,pred_drift_fwd,identity_drift_all,all,187,-0.0139,-0.0017,0.1476,0.8552,0.9264666666666665
drift_vs_identity_CRA,pred_drift_fwd,identity_drift_all,CRA,89,0.0757,-0.0003,0.2062,0.4898,0.9264666666666665
drift_vs_identity_CRI,pred_drift_fwd,identity_drift_all,CRI,98,-0.0805,0.0007,0.1973,0.4196,0.9264666666666665
drift_vs_identity_pertTF,pred_drift_fwd,identity_drift_all,pertTF,109,-0.0347,-0.0007,0.1905,0.7276,0.9264666666666665
rej_bwd_vs_Rrej_all,pred_rej,rejuvenation_readout,all,187,,,,,
drift_bwd_vs_identity_all,pred_drift,identity_drift_all,all,187,0.0173,-0.0003,0.1431,0.8136,0.9264666666666665
rej_vs_Rrej_spearmanReadout_all,pred_rej_fwd,r_rej_spearman,all,187,0.0594,0.002,0.1448,0.4284,0.9264666666666665
rej_vs_Rrej_ageup_all,pred_rej_fwd,r_rej_ageup,all,187,0.0043,-0.0001,0.1465,0.9516,0.9516
rej_vs_Rrej_centered_all,pred_rej_fwd,rejuvenation_readout_centered,all,187,-0.0171,0.0003,0.1446,0.8172,0.9264666666666665
drift_vs_identity_hvg_all,pred_drift_fwd,identity_drift_hvg,all,187,0.0164,0.0002,0.1389,0.8194,0.9264666666666665