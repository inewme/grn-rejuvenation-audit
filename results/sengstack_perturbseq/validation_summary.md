# Sengstack Perturb-seq factor-level back-validation (scripts 63-66)

- Perturbation groups analysed: 187 ({'CRI': 98, 'CRA': 89}), TFs with prediction: 109
- GRN: NetID 5-seed ensemble on PD32 WT+NT control arm (5530 cells); combined graph nodes 1634
- Modules: aging_driver = 19 age-up genes (PD32 vs PD14, lfc>0.5); identity = HVG3000 control-arm reference-profile genes
- Readouts: rejuvenation = -R_rej (Pearson, ref16 definition); identity drift = 1 - Pearson vs NT pseudobulk (all genes)
- Prediction orientation: primary = forward influence M[module_row, TF_col] (TF -> module); sensitivity 'bwd' = 42-literal M[TF_row, module_col], which is degenerate (identically 0 for rejuvenation) because the aging module genes are non-TF genes without outgoing GRN edges, unlike SVZ where module genes are TF master regulators.
- Global shift note: R_rej has a shared negative component across all guide+ groups (CRA mean 0.162, CRI mean 0.379); cross-TF rank variation is the validation target (Spearman is shift-invariant).
- Coverage/ties: 139 of 326 groups excluded (perturbed TF not a control-arm GRN regulator; 83 TFs) - no prediction possible there, conservative for a null claim. Forward-influence predictions are strictly positive for all 187 groups but highly skewed (median 4.57e-03 vs max 4.89e-01); exact ties only from structural CRA/CRI reuse of the same TF-level prediction (109 unique values; per-TF tests are tie-free); Spearman is rank-based and invariant to this scale skew.

## Main tests (all groups)

test,n,rho,null_p95,p_emp,p_bh
rej_vs_Rrej_all,187,-0.0512,0.1416,0.484,0.9738
drift_vs_identity_all,187,0.0025,0.146,0.9738,0.9738
rej_bwd_vs_Rrej_all,187,,,,
drift_bwd_vs_identity_all,187,0.0162,0.1424,0.8234,0.9738
rej_vs_Rrej_spearmanReadout_all,187,0.0937,0.1459,0.2112,0.9738
rej_vs_Rrej_ageup_all,187,-0.0051,0.1453,0.9486,0.9738
rej_vs_Rrej_centered_all,187,-0.0701,0.1457,0.343,0.9738
drift_vs_identity_hvg_all,187,0.0164,0.144,0.8108,0.9738

## All tests incl. sensitivity

test,prediction,readout,scope,n,rho,null_mean,null_p95,p_emp,p_bh
rej_vs_Rrej_all,pred_rej_fwd,rejuvenation_readout,all,187,-0.0512,0.0014,0.1416,0.484,0.9738
rej_vs_Rrej_CRA,pred_rej_fwd,rejuvenation_readout,CRA,89,-0.1537,-0.0021,0.2114,0.1498,0.9738
rej_vs_Rrej_CRI,pred_rej_fwd,rejuvenation_readout,CRI,98,0.0181,-0.002,0.1983,0.8538,0.9738
rej_vs_Rrej_pertTF,pred_rej_fwd,rejuvenation_readout,pertTF,109,-0.0927,-0.0016,0.1876,0.3422,0.9738
drift_vs_identity_all,pred_drift_fwd,identity_drift_all,all,187,0.0025,-0.0005,0.146,0.9738,0.9738
drift_vs_identity_CRA,pred_drift_fwd,identity_drift_all,CRA,89,0.079,-0.0024,0.2074,0.446,0.9738
drift_vs_identity_CRI,pred_drift_fwd,identity_drift_all,CRI,98,-0.0456,0.0033,0.1999,0.6524,0.9738
drift_vs_identity_pertTF,pred_drift_fwd,identity_drift_all,pertTF,109,0.0163,-0.0,0.1877,0.865,0.9738
rej_bwd_vs_Rrej_all,pred_rej,rejuvenation_readout,all,187,,,,,
drift_bwd_vs_identity_all,pred_drift,identity_drift_all,all,187,0.0162,-0.0003,0.1424,0.8234,0.9738
rej_vs_Rrej_spearmanReadout_all,pred_rej_fwd,r_rej_spearman,all,187,0.0937,0.0027,0.1459,0.2112,0.9738
rej_vs_Rrej_ageup_all,pred_rej_fwd,r_rej_ageup,all,187,-0.0051,-0.0003,0.1453,0.9486,0.9738
rej_vs_Rrej_centered_all,pred_rej_fwd,rejuvenation_readout_centered,all,187,-0.0701,0.0,0.1457,0.343,0.9738
drift_vs_identity_hvg_all,pred_drift_fwd,identity_drift_hvg,all,187,0.0164,0.0009,0.144,0.8108,0.9738