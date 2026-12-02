# Cover Letter — Cell Systems submission (draft)

Dear Editors,

We are pleased to submit our manuscript, "Identity-constrained combinatorial optimization of partial reprogramming on causal gene regulatory networks," for consideration as an Article at *Cell Systems*.

**The problem.** Partial reprogramming can make aged cells molecularly younger, but its utility is bounded by identity loss. Roux et al. (*Cell Systems*, 2022) showed in a pooled factor screen that rejuvenation and identity suppression are mechanistically separable — yet no framework has treated identity preservation as an explicit constraint inside a search over factor combinations, rather than a post-hoc readout.

**What we did.** We built causal, lineage-resolved GRNs (NetID, five-seed ensembles) for seven cell types of the aged mouse subventricular niche under in-vivo OSKM reprogramming (Xu et al., *Nature Aging*, 2024), partitioned each network into aging-driver and identity-maintenance modules, and solved a dual-objective Pareto problem over all 2–4-factor non-OSK combinations, with identity drift constrained against the scNym confidence distribution of young reference cells. Critically, we registered the framework against the Roux screens — the only public dataset where predicted combinations have measured single-cell outcomes — before making any new prediction.

**The two-sided finding we believe will interest your readers.**
1. **Rejuvenation magnitude cannot be ranked from network topology.** GRN-propagation proxies fail to predict the measured outcome ranking of the Roux factor subsets (ρ ≈ 0, within permutation nulls), independently reproducing the recent convergence negative result of Asiabani et al. (2025) with a different pipeline, dataset partition, and scoring scheme — converting a single-team result into a convergent field-level conclusion. In-vivo Pasta scoring extends this: measured rejuvenation fraction spans ≈0 to 0.65 across SVZ lineages and is ≈0 exactly where OSK is topologically unreachable in the GRN.
2. **Identity cost can be predicted.** The same framework's identity-drift predictions correlate with three mechanistically independent readouts — expression correlation, cluster composition, and end-to-end scNym mapping — in two tissues (Fisher-combined p = 0.010 and 0.038). The expensive, high-risk axis of a reprogramming experiment is thus computationally de-riskable, while the axis everyone wants to optimize a priori must currently be measured.
3. **Tissue context dominates.** The flagship in-vitro master regulators of Yücel et al. (EZH2, PARP1) are absent from the aging modules of all seven SVZ cell types, supporting tissue-resolved candidate generation over universal rankings. The manuscript ships with per-type, falsifiable candidate combinations (e.g., Bmp6+Ar+Bbc3+Bcl6b in aged astrocyte/qNSC) and pre-registered checkable statements.

**Why *Cell Systems*.** This work is quantitative by construction — an optimization problem, a registered back-validation, permutation nulls, and a falsifiable deliverable — and it engages directly with prior *Cell Systems* work (Roux et al., 2022) by formalizing the separability they observed into a searchable objective. The dual-use verdict — what computation can and cannot predict about reprogramming — is, we believe, exactly the kind of systems-level statement the journal is for.

The work is purely computational; all data are public, all code is released, and limitations (additivity of propagation, magnitude-vs-direction proxies, clock comparability across types, no experimental validation) are stated explicitly in the manuscript.

This manuscript is not under consideration elsewhere. All authors have approved the submission.

Sincerely,
[Corresponding author]

---
附：给用户的中文要点（不随稿提交）
- 结构：问题→做法→三点核心发现→为什么投 Cell Systems→声明
- 投稿前需填：通讯作者/单位、作者列表、数据与代码 DOI（建议先建 GitHub repo + Zenodo DOI）
- 若被 Cell Systems 拒稿，瀑布：Advanced Science → Aging Cell → GeroScience → iScience/CSBJ
