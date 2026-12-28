# Changelog

Reconciles version-to-version number changes in the manuscript so that every
reported figure has a single, traceable source in `results/`. The manuscript
reports **only the numbers marked FINAL** below.

## v3.25 (2026-12-28) — Submitted to GeroScience

- GeroScience (Springer, Editorial Manager jaaa) submission approved on
  28 Dec 2026; Manuscript Number **JAAA-D-26-04518** (Original Article).
- Files submitted: manuscript_geroscience.docx (5 embedded figures, 2 tables),
  Fig1–Fig5.png, Supplementary_Methods_S1_geroscience.docx,
  cover_letter_geroscience.docx; affiliation "Independent Researcher,
  Changzhi, China"; preprint v2 cited (10.21203/rs.3.rs-12030436/v2).

## v3.24 (2026-12-28) — Affiliation city: Zhenjiang -> Changzhi

- Manuscript and cover letter: "Independent Researcher, Changzhi, China".
- docx rebuilt (manuscript 5 figures / 2 tables; cover letter).

## v3.23 (2026-12-28) — Preprint v2 posted; cover-letter facts corrected

- Research Square: revision v2 posted (doi:10.21203/rs.3.rs-12030436/v2).
- Manuscript Preprint statement now cites both v1 (pre-audit) and v2 (post-audit).
- Cover letter: v2 wording updated to "posted as v2 at doi:.../v2"; abstract word
  count corrected 228 -> 247; non-journal references corrected Two -> Three
  (ref. 3 Yücel bioRxiv, ref. 4 Asiabani Zenodo, ref. 18 Kriukov bioRxiv).
- docx rebuilt (manuscript 5 figures / 2 tables; cover letter).

## v3.22 (2026-12-19) — Reference list completed (Springer Vancouver)

- Author lists expanded to the first six authors + "et al." (or all authors when
  ≤6) for refs 1, 2, 5, 7, 10, 12, 14, 16, 17; ref 14 (Setty et al., 6 authors)
  now lists all six and drops "et al.".
- Ref 2 corrected: Roux AE, Zhang C, Paw J, Zavala-Solorio J, Malahias E,
  Vijay T, et al. (Kimmel is the senior/last author, not second).
- Ref 10 verified online: Adv Sci 2026;13(57):e76740 (Wiley: Volume 13,
  Issue 57, e76740; 7 authors: Salignon, Tsiokou, Marqués, Rodríguez-Diaz,
  Ang, Pietrocola, Riedel).
- Ref 12 verified online: Nature 2026;654(8117):173–188 (DOI
  10.1038/s41586-026-10542-3; first six authors Tyshkovskiy, Kholdina,
  Davitadze, Molière, Moldakozhayev, Tongu).
- Unchanged (already correct): refs 3 (4 authors), 6, 8, 9, 11 (single
  author), 13, 15, 18 (5 authors; order confirmed against Kriukov thesis
  publication list).
- Ref 4 (Asiabani, Zenodo) could not be re-verified online from here; left as
  "Asiabani A, et al." pending an author check against the Zenodo record.
- docx rebuilt (5 figures, 2 tables); no text/statistic change.

## v3.21 (2026-12-19) — Fifth review pass (post-fix re-read)

- Methods Translational annotation: functional-class list aligned with the
  archived schema (DNA-binding TF, TF cofactor, signalling ligand/receptor,
  enzyme, poorly characterised) — "cell-cycle regulator" removed (no archived
  factor carries that class).
- Table 2 note: "13 combinations" corrected to "11 candidates across the five
  interpretable types … plus the two flagged degenerate placeholders; 13 rows".
- Methods: "flagged as non-candidates" in the archive reworded to "both
  objectives exactly zero; not candidates" (the archive rows are not
  explicitly flagged; S1 Table S3 flags them).
- Methods SOKM paragraph: group labels defined (Tg+/Dox− baseline, Tg+/Dox+
  induced, Tg−/Dox+ doxycycline-only control, NegCtrl negative control).
- Abstract 247 words; docx rebuilt (5 figures, 2 tables); no statistic changed.

## v3.20 (2026-12-19) — Fourth external review pass (pre-submission consistency)

- Fig 1 legend corrected for OPC/Neuroblast: only their drift is zero (pool
  combinations lie on the zero-drift axis); only Microglia/Cycling collapse to
  the origin (both objectives zero).
- 22 → 19 unique representative factors (five interpretable types; 15 (79%)
  DNA-binding TFs; 6/19 modulator precedents); Methods + Results (2 places) +
  S1 51_druggability note; archived candidate table noted to retain the two
  degenerate types' pool-order placeholders.
- SOKM fold-changes and controls reconciled with the archive: 3–8× (pseudobulk)
  and 2.5–4× (per-cell) vs doxycycline-only (Tg−/Dox+; 0.026–0.030) and
  negative-control (NegCtrl; 0.033–0.054) groups; Tg+/Dox− is the baseline
  (drift 0 by definition). Text (2 places) + Fig 4 legend aligned.
- Abbreviations defined at first mention: SOKM (SOX2–OCT4–KLF4–MYC) in abstract
  and Introduction; SVZ in abstract; BH in Methods.
- "Induced cells are displaced far beyond any control" scoped to the drift
  readouts (msc composition L2 is not discriminative).
- "Candidate capacity shows no cleaner correspondence": cross-type Spearman
  ρ = 0.14 (n = 7, n.s.) now reported.
- Reverse-support quantification added (aging-module genes acting as regulators:
  29/189/41/6/20/62/8 per type); OSK-anchored threshold stated (≥2 of 3 OSK
  factors present in the merged graph).
- Node-class asymmetry justified (rejuvenation on aging-module genes; drift on
  identity-module regulators, because type-marker genes are almost never
  regulators: 2–15 per type).
- BH wording fixed (BH across the 14-test family = 0.97 for all tests); Fig 5
  legend notes values shown are all-groups (primary per-TF in text).
- Supplementary Table S3 added (full candidate table, 13 rows, 3 decimals,
  placeholders flagged); Table 2 note points to it.
- Abstract adds the SOKM transient identity-erosion finding; now 247 words
  (≤250).
- Limitations (ii) notes the Perturb-seq identity readout is global
  transcriptomic displacement dominated by strength (R² = 0.90).
- Not changed: reference "et al." style (full author lists not in repo; check
  at proof) and the Pasta/Nature volume-issue details (verify online); preprint
  line awaits the v2 DOI.
- No statistic changed; docx + S1 docx rebuilt; all key-string checks pass.

## v3.19 (2026-12-19) — Third external review pass (figure–legend consistency)

- Fig 1 regenerated (script 44): Microglia and Cycling insets now read
  "no interpretable candidate layer (pool-wide scores exactly zero)" instead
  of the deleted placeholder combinations (Alx3+Alx4 / Ahr+Ankrd7); Fig 1
  legend last sentence simplified to match; Fig 2 unchanged (identical hash).
- Fig 3 legend aligned with the actual figure: removed the non-existent
  "size-stratified panels" and "OSKM labelled" claims; describes the six
  scatter panels, panel-level ρ/p, the Fisher-combined permutation-calibrated
  joint null (msc nominal 0.0026 / empirical 0.008; adipo 0.2585 / 0.250) and
  SOKM label; size-stratified results pointed to Results and Table S2.
- Cover letter: "is being updated (v2)" → "will be updated (v2)".
- Figure folder deduplicated: only Fig1–Fig5.png remain; build_docx.py updated
  to map to them; docx rebuilt (5 images, new Fig1 verified embedded).
- No statistic changed; main text 10,140 words, abstract 228 words.

## v3.18 (2026-12-19) — Second external review pass on the GeroScience manuscript

- Orientation mechanism corrected (3 places: Methods orientation paragraph,
  Methods Perturb-seq, Results factor-level; + S1 Appendix K): the received
  orientation is degenerate in the Perturb-seq setting because the aging-module
  genes carry no edges in the TF–TF backbone — NOT because "non-TF genes
  cannot receive propagation" (the SVZ merged graph makes module genes
  reachable via TF→module correlation edges).
- S1 cross-references fixed: 50 "Section 2.x" strings → quoted Results section
  titles; the single stale ref renumbered ([16]→[7], Sengstack).
- Abstract scope qualifier aligned with Table 2: "(dual-objective in three SVZ
  types, capacity-only in two, absent in Microglia and Cycling)".
- "pre-specified" defined once at the Methods status sentence ("archived in the
  repository before the corresponding outputs were produced").
- Cover letter de-factualised: abstract word count corrected to 228
  (whitespace-split); v2 preprint statement softened to "being updated" until
  the v2 is actually posted.
- Fig 3 verified against its legend by pixel inspection: all displayed values
  (0.559/0.625/0.432; 0.272/0.229/0.386; empirical p 0.008/0.250) match the
  audited legend — no regeneration needed despite the 12/05 timestamp.
- Deliverables: S1 and cover letter converted to docx (pandoc gfm).
- Abstract 228 words; docx rebuilt; no statistic changed.

## v3.17 (2026-12-19) — External review pass on the GeroScience manuscript (M1–M4, m1–m8)

- M1 candidate-layer scope: Table 2 placeholder rows (Microglia/Cycling §) removed,
  caption explains omission; abstract and Discussion "Implications for geroscience"
  narrowed to the interpretable scope (three SVZ types; Neuroblast capacity-only,
  OPC via Cebpe; none in Microglia/Cycling); Fig. 1 legend insets sentence adjusted.
- M2 orientation: new Methods paragraph "Orientation of the propagation readout"
  (forward = TF output onto module; received = TF input from module regulators);
  states the choice is structural (each setting uses the only non-degenerate
  orientation) and cites the forward-orientation SVZ sensitivity (ρ = 0.10) and
  reverse-drift factor-level sensitivity (p = 0.82).
- M3: Limitation (xiii) added — scoring substrate not externally validated, so the
  size = 1 null is pipeline/regime-specific.
- M4: pre-specification wording strengthened with the verified commit timeline —
  plan in initial release commit 26cd68b (2026-12-02), first archived validation
  outputs in commit 929c199 (2026-12-04, scripts 63–66); "archived-before-analysis
  rather than formally registered".
- m1: "Supplementary Table S2" wording; m2: S1 Appendix K added (scripts 61–69 map
  + Perturb-seq/TRRUST processing detail moved from Methods); m3: figshare DOIs for
  the Sengstack data added (paper deposits on figshare, not GEO;
  10.6084/m9.figshare.30898748); DOI 10.1073/pnas.2515183123 verified resolving.
- m4: Sengstack reference renumbered to [7] (cited at first Intro mention);
  references 7–15 shifted; strict first-appearance order 1–18 verified programmatically.
- m5: figures are the audited post-correction set (same files embedded in the
  validated v1.1.2 docx build); Fig. 4d rank-1-of-15 claim from audited results.
- m6: Methods Perturb-seq/TRRUST subsection trimmed (procedural detail moved to S1
  Appendix K); m7: abstract OSKM expansion simplified; abstract now 247 words.
- m8: cover letter rewritten — three deliverables foregrounded, positioning vs
  Yücel/Asiabani, refs 4/18 status note, preprint v1→v2 audit relationship.
- Main text 10,140 words; docx rebuilt; no statistic changed.

## v3.16 (2026-12-19) — Submission folder layout: docs/geroscience

- `docs/GeroScience_submission/` renamed to `docs/geroscience/` (parallel to
  `docs/SCLS_submission/`); contents unchanged: manuscript (md/docx),
  Supplementary Methods S1, cover letter, build_docx.py, figures
  (Fig1–Fig5.png plus descriptive-named originals). No content changes.

## v3.15 (2026-12-19) — Second GeroScience reviewer pass (GLM): figure citations, abbreviation definitions, style

- Fixed missing in-text citations: Fig. 4 (a–e) now cited in the SOKM/Msx1
  Results section, Fig. 5 in the factor-level section, Fig. 2b and Fig. 3 in
  the identity-axis section (Springer requires every figure cited in text).
- Abstract: OSK now defined (OCT4–SOX2–KLF4); "either Roux tissue" reworded to
  "either screened tissue (mesenchymal and adipocyte)" for readers outside the
  subfield; abstract now 240 words (limit 250).
- Introduction: "non-OSK" defined at first use (OCT4, SOX2, KLF4).
- Style: remaining "In-vivo" occurrences normalised to "In vivo" (section
  heading, Table 1, cover letter).
- Main text 10,183 words; docx rebuilt; no statistic changed.

## v3.14 (2026-12-19) — GeroScience reviewer pass on the GeroScience manuscript (no number changes)

- Abstract (now 234 words, within 150–250): abbreviations defined (OSKM,
  SOKM, OSK), tissue specified for the identity joint p (mesenchymal p = 0.008;
  adipocyte p = 0.25), "nominally significant" wording, n = 15 noted.
- Introduction: added geroscience framing sentence (safety of partial
  reprogramming as an aging intervention).
- Discussion: added "Implications for geroscience" paragraph (size/identity
  axes for regimen design, intermittent schedules from SOKM dynamics,
  candidate table as hypothesis generation).
- Limitations expanded and renumbered: identity defined operationally
  (transcriptomic readouts, no functional assays, mouse only); no family-wise
  correction across all audit tests (pre-specified tests carry inferential
  weight); Pasta/OSK etc. renumbered (i)–(xii).
- Statistics: Monte-Carlo resolution note (1/500 = 0.002; 1/5,000; 1/200).
- Style: "in-vivo"/"in-vitro" normalised to "in vivo"/"in vitro".
- Main text now 9,945 words; docx rebuilt; no statistic changed.

## v3.13 (2026-12-19) — GeroScience version (target journal switched from BIB/Bioinformatics)

- The Bioinformatics-format version was removed (`git rm -r docs/Bioinformatics_submission`);
  the full original remains preserved untouched in `docs/archive/full_scls_20261219/`
  and `docs/SCLS_submission/`.
- New `docs/GeroScience_submission/` prepared from the preserved full text per
  GeroScience (Springer) guidelines: Research Article; unstructured abstract
  (213 words, 150–250 allowed); 4–6 keywords; numbered references in order of
  first citation with DOIs (Springer style, 18 refs); Methods before Results;
  Statements and Declarations (funding, competing interests, author
  contributions, data/code availability, ethics, preprint); 5 figures embedded
  + separate Fig1–Fig5 files; 2 tables.
- Length: main text 9,789 words (Intro 634 + Methods ~3,100 + Results ~4,300 +
  Discussion ~1,200); total ~12.6k including references/legends/tables —
  GeroScience has no formal word limit for Research Articles (recent published
  research articles: median ~6.7k, upper edge ~10.6k body words in a PMC sample).
- No numbers changed relative to the audited v3.11 full text.
- `Supplementary_Methods_S1_geroscience.md` = S1 + Appendix J (audit summary
  Table S2 and moved details); `cover_letter_geroscience.md` added.

## v3.12 (2026-12-19) — Bioinformatics version: compressed Original Paper + preserved full snapshot

- The full current manuscript (main text 15,468 words, commit 3e6cf59) was
  snapshotted to `docs/archive/full_scls_20261219/` (md, docx, pdf) before any
  compression; `docs/SCLS_submission/` is untouched.
- New Bioinformatics-format manuscript in `docs/Bioinformatics_submission/`:
  main text ~6,900 words, total ~7,900 excluding references (upper end of
  recently published Bioinformatics research articles; PMC sample max 8,659),
  structured abstract (Motivation / Results / Availability and Implementation /
  Contact / Supplementary Information), author–year (Oxford SCIMED) references,
  embedded 5 figures + 2 tables, availability and data-availability statements.
- No numbers changed: every statistic in the compressed text is carried over
  from the v3.11 full text and the same archived result files.
- `Supplementary_Methods_S1_bioinformatics.md` = S1 + Appendix J (audit summary
  Table S2 and details moved from the compressed main text).
- Cover letter for Bioinformatics added.

## v3.11 (2026-12-19) — Sixth review round: statistical wording precision, no number changes

All changes are wording/calibration statements; every numeric value remains
traceable to the same archived files (no result files regenerated).

- Abstract/2.3 power phrasing: "powered only to exclude |ρ| ≳ 0.5" (which
  conflated the permutation-null p95 with power) replaced by "observed |ρ| ≲ 0.5
  sit inside the permutation null and the 80%-power detection threshold is
  |ρ| ≈ 0.67 (Fisher-z, n = 15)"; abstract states the null band reaches |ρ| ≈ 0.5
  with 80% power only at |ρ| ≳ 0.67. The n = 5 OSK "|ρ| ≳ 0.9" statement is
  unchanged (that one is exact-permutation-correct).
- Abstract/Introduction factor-level claim now scoped: "all |ρ| ≤ 0.10" →
  "primary-level |ρ| ≤ 0.10, mode strata ≤ 0.15, all permutation-calibrated
  non-significant" (the CRISPRa-only rejuvenation stratum is −0.154).
- Abstract candidate-layer sentence aligned with 2.2/Limitations 9: replaces
  "interpretable full-capacity frontiers in four lineages" (which wrongly counted
  OPC among the dual-axis-interpretable types) with the per-type enumeration
  (astro/qNSC + endothelial both-objectives interpretable, neuroblast
  capacity-only, OPC scale resting on Cebpe); the abstract's bare "(§)" pointer
  replaced by "flagged as degenerate".
- 2.8 descriptive check: the verified-factor ranking basis made explicit
  (forward predicted-rejuvenation influence, descending, over the 114
  GRN-covered TFs) and the 109-tested-TF ranks added (EZH2 102, E2F3 73,
  STAT3 92, ZFX 87 — computed from archived predicted_scores.csv).
- 2.8 caveat (iv): rejuvenation-axis strength residual now reported alongside
  the identity-axis residual (per-TF ρ = −0.06, p = 0.53; all-groups p = 0.57;
  from archived power_strength_audit.csv).
- TRRUST audit sentence: "uncorrected for multiplicity across the reported
  metrics and layers" added; AUROC 0.52 flagged as near-uninformative at the
  2.4M-pair scale.
- 2.2: "Random combinations never dominated" reworded to the draw-scope claim
  with its Monte-Carlo one-sided 95% upper bound (0 of 5,000 draws, ≈ 6×10⁻⁴
  per type, rule of three).
- 2.2 first mention of the selection rule now notes that "most-negative"
  selects the smallest positive mean (signed couplings are positive throughout
  these types; full clarification remains in Methods).
- Table 2: OPC and Neuroblast drift cells now carry the "†" degeneracy marker
  (previously only implied by the note text); table note prefixed accordingly.
- "Two published resources" → "Two publicly available resources" ([17] is a
  preprint); the two remaining review-status clauses for ref 16 ("published
  while this work was under review" / "published during review") dropped to
  match the established preprint-anchored phrasing (the timing facts stay in
  2.8's "executed for the present submission").
- Abstract recompressed to 351 words after the additions.

## v3.10 (2026-12-19) — Fifth review round: stale 169-351 count fixed, gladyshev_crossref regenerated

- `results/modules_svz/gladyshev_crossref.csv` was still the commit-929c199
  pre-self-loop-correction snapshot: its note fields embedded regulator counts
  169-351 (pre-fix values, and not even the pre-fix min-max; true pre-fix range
  was 55-351) and pre-fix ranks (Foxo1 OPC rank 37, in_pool yes). Regenerated
  from the current archives: aging-module regulators per type are now 168/184/
  213/57/96/157/55 (range 55-213); Batf3 OPC master-reg rank 12 / pool rank 11,
  oligodendrocyte rank 45 / pool rank 31; Foxo1 is no longer among the OPC
  aging-module regulators after the correction (in_pool no). The known_MR list
  (Foxo1, Batf3, Ezh2, Parp1 per type) is unchanged.
- Manuscript 2.6 updated accordingly ("55-213 aging-module regulators per type",
  Ezh2 "as a module gene" only in the Cycling identity module, Batf3 "pool rank",
  Foxo1 dropped-from-pool clause). Also: P(random dominates baseline) now stated
  as 0 of 5,000 draws (resolution 2e-4); "literal 42-recipe orientation" renamed
  to "reverse (received) orientation"; FPR Monte-Carlo interval 5.4-7.4% ->
  5.4-7.6% (Wilson); the six remaining "during revision" phrasings reworded to
  preprint-anchored language ("after the preprint").

## v3.9 (2026-12-19) — Second review round: forward-orientation sensitivity, pool-30 correlation, consistency fixes (Zenodo v1.1.2)

- Forward-orientation sensitivity (script 42 v1.1.2): emits
  `forward_orientation_sensitivity.csv` (M[module, TF] per-type pool maxima and
  OSK fractions). Forward reading removes the received-orientation rejuvenation
  degeneracy (nonzero pool scores in all 7 types, maxima 4.2–5.6 raw) and the
  OSK-topology correlation remains null (rho = 0.10, exact permutation p = 0.95,
  n = 5); drift degeneracy persists in OPC/Microglia/Neuroblast/Cycling under
  both readings. Received-orientation outputs unchanged (predictions/frontiers
  identical to v1.1.1).
- Script 49d v1.1.2: adds `pool30_rej_rho` (full-pool vs trimmed-pool
  rejuvenation-score Pearson correlation over the shared combination space) =
  1.0 in the five score-bearing types; the manuscript's pool-30 claim is now
  archive-backed (previously unsupported wording removed).
- Manuscript consistency fixes: 2.2 objective definitions now carry explicit
  received-direction index notation plus a conceptual justification; 2.8
  corrected "each assayed in both modes" -> 78 both / 31 single of 109 TFs;
  top-candidate conventions of 49b/49d vs Table 2 flagship defined in Methods;
  abstract "no informative proposal" vs Table 2 placeholder contradiction
  resolved; interpretability enumeration unified (neuroblast capacity-
  interpretable added); seed "rho >= 0.98" -> mean >= 0.98 (min 0.94);
  P(random dominates) scoped; OPC 12.6x unit fixed; FPR 6.4% given a
  Monte-Carlo sampling interval; "peer review of an earlier version" tied to
  the preprint DOI; Fig 1 legend wording synced.

## v3.8 (2026-12-19) — Pareto-frontier fix, full-precision OSK topology, chain rerun (Zenodo v1.1.1)

- Pareto fix: `list_pareto` in scripts 42/49b/49d/60 swept the objective plane
  in the wrong direction (drift descending), retaining dominated combinations
  and discarding non-dominated ones (48 archived frontier rows: 40 dominated).
  Corrected to sweep drift ascending keeping strictly increasing rejuvenation
  records; frontiers, representative sets, candidate table and Figure 1
  regenerated (FINAL: `results/pareto_svz/*_pareto_frontier.csv`,
  `candidate_table.csv`, `predictions.csv`; frontier_n = 2/1/134/1/1/2/1).
- New representative sets (v1.1.1): astrocyte Pcbd1+Bcl6b (1.00/1.00) and
  Sox10+Bcl6b (0.995/0.00); OPC Ahr+Cebpe (1.00/0.00); oligodendrocyte
  Rfx4+Dab2+Maf (0.73/0.18) etc.; microglia Alx3+Alx4 (degenerate, pool-order
  determined); neuroblast Ar+Egr4+Gli1+Isl1 (1.00/0.00); endothelial
  Msx1+Ctf1+Ehf+Eya2 (1.00/1.00) and Ctf1+Ehf+Eya2 (0.921/0.00); cycling
  Ahr+Ankrd7 (degenerate). 22 unique factors, 17 (77%) DNA-binding; 6/22 with
  direct/pathway/protein precedents.
- Full-precision OSK-topology correlation: script 56 now reads OSK fractions
  from controls_summary.csv instead of statement-rounded strings (the rounding
  created a spurious Oligodendrocyte/Neuroblast tie); script 62 stores
  unrounded ageup fractions. ρ = 0.600, nominal p = 0.285, exact permutation
  p = 0.35 (120 perms), Fisher-z CI −0.60 to 0.97, null |ρ| p95 = 0.90;
  identical under age-up modules (FINAL: `m1_osk_topology_table.csv`,
  `osk_topology_ci.csv`, `pareto_svz_ageup/osk_topology_ageup_corr.csv`).
- Degeneracy mechanism documented (reachability audit, temp scripts): pool TFs
  are module master regulators, so received-orientation scores require module
  genes to regulate pool TFs in return; reverse edges exist in astrocyte/
  oligodendrocyte/endothelial and (via Cebpe) OPC, absent in Microglia/Cycling.
- Seed stability / damping / pool-30 updated to the corrected frontiers:
  top-candidate agreement 1.0 in all seven types; frontier Jaccard 0.85
  (astro, near-tied top members) and 0.10 (oligo, 134-member flat front);
  damping and pool-30 flips confined to oligodendrocyte (+ neuroblast,
  endothelial under pool-30). Age-up frontier overlap: flagship on the ageup
  frontier in 4/7 types (FINAL: `seed_stability.csv`, `sensitivity_summary.csv`,
  `circularity_comparison.csv`).
- Manuscript 2.1/2.2/2.5/2.6/2.7/Table 2/Limitations 9 + correction paragraph,
  S1 entries, cover letter and ASCII variants updated; "42-literal" renamed to
  the explicit reverse-orientation description; CRA/CRI mode-averaging note
  added to 2.8; "this revision" phrasing made self-contained.

## v3.7 (2026-12-18/19) — SVZ self-loop correction and full pipeline rerun (Zenodo v1.1.0)

- Self-loop fix: the TF→module edge tables contained 1,048 TF→itself edges
  (Spearman ρ = 1.0 by construction); excluded in scripts 40b/60 and the full
  chain rerun (41, 42, 44, 49b, 49d, 51, 56, 57, 59, 60, 62; 49e for Fig 4).
  All Section 2.1/2.2/2.5/2.6/2.7, Table 2, figure-legend and Limitations
  numbers derive from the corrected outputs (FINAL):
  `results/modules_svz/*_module_tf_edges.csv` (493–2,043 edges per type),
  `results/pareto_svz/candidate_table.csv`, `controls_summary.csv`,
  `seed_stability.csv`, `sensitivity_summary.csv`, `m1_osk_topology_table.csv`,
  `osk_topology_ci.csv`, `results/pareto_svz_ageup/*`,
  `results/myo_validation/myo_identity_prediction.csv`,
  `results/pareto_svz/druggability_annotation.csv`.
- New representative sets: astrocyte Pcbd1+Bcl6b, OPC Ahr+Cebpe,
  oligodendrocyte Ascl1+Dab2+Sox3+Ebf1, microglia Alx3+Alx4, neuroblast
  Gli1+Klf5, endothelial Msx1+Ctf1+Ehf, cycling Ahr+Ankrd7 (21 unique
  factors, 15 = 71% DNA-binding).
- Degenerate scales disclosed: pool-wide predicted rejuvenation exactly zero
  in Microglia/Cycling; pool-wide predicted identity drift exactly zero in
  OPC/Microglia/Neuroblast/Cycling (2.2 correction paragraph, Limitations 9).
- OSK-topology comparison: ρ = 0.667, exact permutation p = 0.27 (120 perms),
  Fisher-z CI −0.52 to 0.98, null |ρ| p95 = 0.87; identical under age-up-only
  modules (`osk_topology_ageup_corr.csv`).
- Msx1 Fig 4e: AdipoA 0.2061 (null mean 0.1172, p = 0.094); LungMyo 0.0613
  (null mean 0.0912, p = 0.496).
- Audit script added: `scripts/check_svz_selfloop_impact.py`.

## v3.6 (2026-12-04) — round-3 review fixes (finishing items R1–R4 + N5 + S1/S2 hardening)

- R1 Fig1 legend/inset collision: per-panel legends replaced by one
  deduplicated figure-level legend (top); inset boxes raised to zorder 10;
  all seven insets fully readable; fig1 regenerated and synced to the
  submission directory.
- R2 Supplementary section letter duplication resolved: Section 2.8 scripts
  entry renamed to "## I." (A–I now unique).
- R3 title page internal revision-tracking note removed (submission draft
  header only).
- R4 duplicate fig4e_myo_msx1.png removed from the submission figures
  directory (fig4 already contains panel e; source file retained in
  results/figures).
- N5 abstract trimmed to 240 words (limit 250; "designated next step" clause
  removed).
- S1 hardening: signal-selectivity check of the Section 2.8 exclusion added —
  the 83 uncovered TFs' measured readouts are statistically indistinguishable
  from the covered 109 (mean rejuvenation 0.29 vs 0.28, sd 0.23 vs 0.25;
  identity drift 0.0055 vs 0.0058; 6.5% vs 10.2% above the covered p90),
  so the exclusion did not systematically remove high-signal groups
  (2.8, Methods, S1).
- S2 hardening: permutation validity statement added — TF-label permutations
  reassign predictions across groups while leaving readouts in place, so the
  null preserves the readout structure and the structural CRA/CRI prediction
  reuse; per-TF tie-free tests are the primary reference (Methods, S1).

## v3.5 (2026-12-04) — round-2 review fixes (submission blockers B1–B5 + N1–N6)

Blocking fixes:
- B1 Fig1 insets: now lead with the Table-2 flagship per type (astrocyte
  Bmp6+Ar+Bbc3+Bcl6b 0.98, neuroblast Ahr+Npm2 0.20, cycling Ahr+Mecom 0.34)
  followed by the next coupling-ranked selected representatives; script 44
  inset logic updated, Fig1 regenerated; Fig 1 legend and Table 2 caption
  state the flagship-selection wording so figure/table/text agree.
- B2 submission figures refreshed from results/figures (12/3–12/4 versions);
  fig_pdx_validation.png copied as figures/fig5_pdx_validation.png.
- B3 ref [11] corrected: Wang W, Wang Y, Lyu R, Grün D, Genome Biol.
  2024;25(1):275, doi:10.1186/s13059-024-03418-0 (was "Deb S" bioRxiv).
- B4 cover letter: internal Chinese notes removed; point 2 updated to the
  executed Section 2.8 result (187 groups, both axes |ρ| ≤ 0.09).
- B5 live-repo URL: bracketed placeholder added in manuscript Data
  availability and cover letter; author/ORCID/email remain to be filled
  (user action).

Should-fix items:
- N1/N6 coverage & degeneracy now reported: 187 of 326 groups (109 TFs) have
  GRN coverage; 139 groups (83 TFs) excluded (no prediction possible —
  conservative for a null claim). Forward-influence predictions strictly
  positive for all 187 groups (no degenerate zeros); exact ties only from
  structural CRA/CRI reuse of TF-level predictions (109 unique; per-TF tests
  tie-free); skew median 2e-3 vs max 0.49 stated; added as caveat (v) in 2.8.
- N2 Fig5 axes: log-scaled prediction axis, human-readable measured-readout
  labels (script 66 rerun; outputs FINAL, primary numbers unchanged).
- N3 2.5 truncated clause completed ("lane-pair ranges ... archived table").
- N4 Msx1 baselines split per source (AdipoA 0.101, LungMyo 0.083).
- N5 Abstract label corrected (~250 words, actual 247; within the 250 limit).

## v3.4 (2026-12-04) — round-6 designated next step executed: factor-level back-validation (Section 2.8)

New dataset and pipeline (new scripts, no prior output modified):
- Data: Sengstack et al. PNAS 2026 single-TF Perturb-seq rejuvenation screen
  (ref16), merged raw counts `exp3_merged_not_normalized.h5ad`
  (36,514 cells × 36,601 genes); user-downloaded deposit file.
- `63_pdx_prep.py`: guide-UMI assignment (top-1 UMI ≥ 2 and > runner-up; CRA/CRI
  by UMI majority) → 22,838 cells, 326 TF×direction groups n ≥ 30 (192 TFs);
  raw/log1p-CP10K pseudobulks; PD32 control arm (WT 4,348 + NT 1,182 = 5,530
  cells × 11,083 genes) → NetID input h5ad.
  Outputs: `results/sengstack_perturbseq/` (FINAL).
- `64_pdx_readouts.py`: R_rej (Pearson per group; Spearman + age-up variants),
  rejuvenation = −R_rej; identity drift = 1 − Pearson vs NT pseudobulk
  (all-gene + HVG). NOTE: all guide+ groups share a global negative R_rej
  shift (guide-load/stress component); cross-TF rank variation is the target
  (Spearman shift-invariant). Output: `readouts.csv` (FINAL).
- `65_pdx_ensemble.ps1` + `65b/65c/65d`: PD32 control-arm GRN, standard
  palantir + NetID five-seed ensemble (seeds 11/101/1001/4242/987654),
  consensus ≥ 3/5 → 5,737 edges, 114 perturbed TFs covered
  (`results/netID_grn_pdx/PD32_control/edges_signed.csv`, FINAL);
  modules: aging = 19 PD-up genes (developmental axis, not canonical
  senescence — SERPINE1/MKI67 decline with PD), identity = control-arm HVG3000
  reference state (no perturbation data; control-arm Leiden = proliferation
  gradient, documented in `cluster_diagnostics.txt`); TF→module edges
  (|ρ| ≥ 0.3 top-5, 7,097 edges).
- `66_pdx_factor_validation.py`: 42-recipe propagation on the combined graph
  (1,634 nodes); primary orientation = forward influence M[module, TF]
  (42-literal M[TF, module] degenerate here: aging module genes are non-TFs,
  identically-zero prediction); 14 tests (all/CRA/CRI/per-TF × both axes +
  sensitivities), 5,000 TF-label permutations + BH.
  Result: ALL NULL — rejuvenation ρ = −0.017 (p = 0.83, BH = 0.93; CRA −0.089,
  CRI +0.052, per-TF −0.046); identity ρ = −0.014 (p = 0.86; CRA +0.076,
  CRI −0.081, per-TF −0.035); every sensitivity inside its null
  (|ρ| ≤ 0.06). The size-1 design excludes factor-level |ρ| ≳ 0.2–0.4.
  Outputs: `results/sengstack_perturbseq/factor_validation.csv`,
  `predicted_scores.csv`, `validation_summary.md`,
  `results/figures/fig_pdx_validation.png` (FINAL).

Manuscript v0.3 changes:
- New Results Section 2.8 "Factor-level back-validation on a single-TF
  Perturb-seq screen (size = 1)" + Figure 5 legend; Abstract sentence added;
  Introduction, Discussion ("Testable predictions") and Limitations 5
  "designated next step" statements fulfilled with the actual null results;
  Methods paragraph +
  Statistical analysis note; Data availability updated (scripts 01–66,
  ref16 matrix).
- Supplementary_Methods_S1: new Section F (scripts 63–66); header updated.

## v3.3 (2026-12-03) — review round 6 (SCLS simulation) fixes

Computational additions (new scripts, no prior output modified):
- `61_partial_correlation_size.py` (M7/S2): conditional test of the size claim —
  partial Spearman of predicted drift vs each readout controlling for size and
  nested size-only vs size+drift rank regression (Freedman–Lane, 10,000 perms).
  All six dataset×readout combos null (|partial ρ| ≤ 0.37, p ≥ 0.26; ΔR² p ≥ 0.26)
  → "no information beyond size" is now formally supported.
  Output: `results/roux_scnym/partial_correlation_size.csv` (FINAL).
- `62_osk_topology_ageup.py` (M5/S3): OSK-topology vs measured in-vivo
  rejuvenation recomputed under the non-circular age-up-only modules:
  ρ = 0.447, Fisher-z CI −0.72 to 0.95 (vs 0.45 primary) → 2.5 negative robust
  to module circularity.
  Output: `results/pareto_svz_ageup/osk_topology_ageup_corr.csv` (FINAL).
- Constraint-binding quantification (M3, from frontier files): the scNym
  feasibility filter excludes 0 frontier members in every anchored type and
  never changes the capacity-optimal candidate — stated in 2.2/Discussion.

Figure fixes (regenerated):
- Fig1 (script 44): x-axis relabeled to RAW propagated identity drift (symlog);
  previous "frac of max" label was wrong (per-type denominators inconsistent:
  pool max where nonzero, 1e-12 fallback where identity module unreachable —
  pseudo-axes up to 1e12). EZH2/EZH2ref duplicates removed; OPC
  "OSK_partial(Pou5f1+Sox2+Klf4+Myc)" merged into OSKM; legend "random envelope"
  corrected to "random same-size control (one draw)"; top-candidate insets added.
- Fig2 (script 44): panel (a) now includes the pre-specified main prediction
  (ρ = 0.03 / −0.004); panel (b) regenerated from the audited table
  (identity_axis_combos.csv): msc ρ = 0.559 (p = 0.030), adipo ρ = 0.272
  (p = 0.326), SOKM highlighted (replaces stale 0.51/0.44 annotations).
- Fig3 (script 58): repository script number removed from suptitle; per-panel
  statistics moved inside axes (right-edge truncation fixed).
- Fig4 (scripts 49e + 54f): panel (e) merged into fig4_sokm_validation.png;
  "identity-safe" overclaim removed ("within null = no topological flag; not
  evidence of safety"); rank table "of 15" now consistent with text.

Manuscript text (docs/SCLS_submission/manuscript_scls.md, v0.2):
- Title/abstract downgraded per M2: "no detectable ranking"; V1 adipo
  expression-coupling marked exploratory (Holm-adjusted p = 0.068); 0–0.65
  abstract headline removed (M8); "seven cell types" → "seven lineage/state
  categories" throughout (C6).
- M3: magnitude-proxy selection acknowledged as outcome-informed with a priori
  capacity rationale; identity constraint reported as non-binding (0 exclusions);
  dual-objective framing softened accordingly (2.2, Discussion, Table 1).
- M4: representative-selection rule flagged as unvalidated heuristic; non-TF
  pool members' propagation-model mismatch flagged (2.2, Limitations 6).
- M5/S3 and M7/S2 results written into 2.3/2.5/2.7 and Methods audit description.
- M6/S1: single-TF Perturb-seq rejuvenation screen cited (ref 16, PNAS 2026;
  PubMed 41512022) + Kriukov et al. decoupling (ref 17); designated next step
  in Discussion/Limitations 5.
- M8: activation confound discussed and engaged with Asiabani activation-axis;
  pseudoreplication stated explicitly (Limitations 3, 2.3, 2.5).
- M9: Roux scNym self-clustered reference acknowledged (Methods, Limitations 7).
- M10: "Granger-causal" removed; "velocity/pseudotime-oriented" (Intro, Table 1).
- M12: Table 2 OPC drift marked seed-unstable (†).
- C1: Supplementary Methods script 40 threshold corrected (PR-down < −0.25;
  identity = type-vs-rest log2fc > 1.0) — matches Methods/2.1.
- C2: n unified to 15 per tissue everywhere (data confirm all 15 subsets have
  measured outcomes in both tissues; "fourteen"/"14–15" removed).
- C3: all inline (scripts/NN) and results-path citations removed from the
  main text; procedures point to Supplementary Methods S1 (updated to 01–62).
- C4: restructured to SCLS order (Introduction → Results → Discussion →
  Materials and methods → ...); Cell-Press headings removed ("Resource
  availability"/"Method details"/"Quantification and statistical analysis").
- C5: ref 4 year 2026, "stromal" added, GitHub repo noted; "manuscript only"
  sentence replaced.
- C8: Pasta citation completed (Adv Sci 2026;13(57):e76740); tAge citation
  verified correct (Nature 2026;654(8117):173–188).
- M11: Zenodo language aligned ("will be deposited upon acceptance"); cover
  letter aligned to the same wording; author/ORCID/email/DOI remain user-side
  placeholders.

Supplementary Methods S1: script 40 description corrected; scripts 61–62 added;
header updated to `01`–`62` with post-hoc provenance note.

Cover letter: title/numbers synchronized with v0.2; single-author voice ("my"/"I").

## v3.2 (2026-12-02) — review round 5 fixes

- Supplementary Methods script 11 description corrected: metacell aggregation
  (25 units) marked as attempted-and-abandoned (development-stage); retained
  role = gene prefiltering (≥3% detection, min_counts = 10) + run manifest for
  the cell-level NetID runs — now consistent with the Methods statement.
- Supplementary Methods script 30 description corrected: Roux GRN inputs are
  cell-level subsets (≤600 cells, fixed seed), not metacell matrices —
  consistent with the manuscript-wide "cell-level data" framing.
- Manuscript text unchanged (already correct); no numbering or data changes.

## v3.1 (2026-12-02) — review round 4 fixes

- Supplementary Methods S1 rewritten in English as procedural descriptions
  (script-header compilation replaced); removed duplicated 49a–49e entries,
  neutralized development-log wording, removed infrastructure notes, marked
  development-stage utilities explicitly, noted skipped script numbers 33–39,
  and annotated every script with the manuscript section/figure it supports.
- Xu et al. reference DOI prefix corrected (Nat Aging s43587, verified resolvable).
- Representative-selection clarification completed with real signed examples
  (Microglia Alx3 +0.58, Nr1i2 +0.32; combination means +0.54 vs +0.68); removed
  the contradictory "strongly negative" phrasing.
- Table 2 Neuroblast row unified to 0.20 (Ahr + Npm2, the top-capacity selected
  representative), consistent with the footnote and Sections 2.2/2.5.
- Citation [1] removed from the abstract (SCLS style); references renumbered
  (Ocampo=1, Roux=2; Setty/palantir=12 after first-mention citation added in the
  GRN methods paragraph); reference list reordered to match.

## v3 (2026-12-02) — submission packaging and review round 3

- In-vivo rejuvenation-fraction narrative downgraded throughout (Abstract,
  Introduction, Section 2.5, Discussion, cover letter): pooled estimates are
  descriptive; lane-level ranges overlap broadly; the high-vs-zero distinction
  is provisional at two lanes per condition. Animal pairing is not recoverable
  from GEO metadata (MULTI-seq hashtags, 2–6 mice per lane) and would require
  re-analysis of raw hashtag data.
- Representative-selection rule clarified (coupling sign convention; rejuvenation
  threshold non-discriminating in EZH2-referenced types; per-size minima are
  within-frontier minima).
- Palantir reference corrected (Nat Biotechnol 37(4):451–460, 2019).
- Citations converted to SCLS numbered style ([n] by first appearance; references
  reordered). Table 1 headers updated accordingly.
- Abstract trimmed and labeled with actual word count (149 words).
- Lane GSM7022375 disambiguated ("GEO series 3, lane 5"); Pasta scoring chain
  (13 scored labels → 11 valid → 7 GRN types) stated explicitly.
- Neuroblast selected-representative maximum unified to 0.20.
- SCLS submission package generated in `docs/SCLS_submission/` (manuscript docx,
  cover letter docx, Supplementary Methods S1 docx built from script headers
  `01`–`60`, figures as separate files).

## v2 (2026-12-02) — reviewer round 2 fixes

- **Identity-axis correlations and Fisher joint evidence — FINAL source:**
  `scripts/55_identity_axis_robustness.py` →
  `results/roux_scnym/identity_axis_combos.csv` / `identity_axis_robustness.csv`
  (msc ρ = 0.559 expr / 0.625 composition / 0.432 scNym; Fisher nominal p = 0.0026,
  permutation empirical p = 0.008. adipo ρ = 0.272 / 0.229 / 0.386; nominal 0.259,
  empirical 0.250).
- **Why these differ from earlier drafts** (msc 0.506/0.604/0.318, Fisher 0.0103;
  adipo 0.442/0.489, Fisher 0.0384): earlier values came from `scripts/46`, which
  used (a) the predicted drift exported by the back-validation script `43`
  (`results/roux_validation/all_predictions.csv`) rather than the drift recomputed
  inside the audit (the two drift implementations differ slightly in the aging-module
  gene-expression mean; script-55 vs script-43 drift correlate ρ = 0.89–0.91), and
  (b) for adipo, only two readouts — the adipo composition readout did not exist
  until `scripts/55b` reproduced the msc recipe (13b) locally. The script-55
  recomputation supersedes both.
- **Round-2 additions (2026-12-02):**
  - `scripts/59_p0_round2_checks.py`: size-only trivial-predictor control
    (`size_only_control.csv`, `size_only_fisher.csv`), OSK-topology ρ confidence
    interval (`results/pareto_svz/osk_topology_ci.csv`), frontier-vs-representative
    diagnostics (`results/pareto_svz/frontier_max_check.csv`), lane-stratified Pasta
    (`results/svz_lane_stratified_pasta.csv`).
  - `scripts/60_module_circularity.py`: aging-module circularity sensitivity
    (old-up-only module, full 40→40b→41→42 rerun) → `results/modules_svz_ageup/`,
    `results/pareto_svz_ageup/`.
  - `scripts/44_figures_tables.py`: candidate table now carries `pool_size`,
    `rejuvenation_raw`, `rej_per_factor`.
  - `scripts/56_m1_osk_table.py`: column `frontier_max_capacity` renamed to
    `selected_max_capacity` — it is the maximum over *selected representatives*
    (direction-coupling-prioritized), not the Pareto-frontier maximum, which is
    1.00 by construction in every type.
- No changes to GRNs, modules, Pasta per-cell ages, scNym outputs, or optimization
  outputs between v1 and v2 except the adipo composition readout added by 55b and
  the drift recomputation inside 55; all other result files are unchanged and
  remain the single source of truth.

## v1 (2026-12-01) — superseded

First submission draft. Identity-axis values as described above; all other
sections identical to v2 except wording changes documented in the manuscript.
