# IBD target ranking: a seven-question system

**Approach.** One generic pipeline asks seven questions of every gene. Only the atlas and disease IDs are IBD-specific; no IBD gene or drug list is coded. Known targets serve only as cross-fitted labels or evaluation, never for tuning.

**Q1 Where?** Healthy vs Crohn's mirrors sample series (Cramér's V 0.94) and donors vary ~14× more than condition, so every result is also tested within Crohn's (inflamed vs uninflamed). A rule (donor-level share up in both contrasts) selects five states: F2, F3, F12 inflammatory fibroblasts; M6 monocyte-derived, M13 neutrophil-like.

**Q2 What changes?** Donor-level pseudobulk DESeq2, signed, both contrasts, both cohorts; CollecTRI/PROGENy regulators; ligand–receptor pairs. Stress, ambient and cell-mix genes get no credit.

**Q3 What drives it?** Helical Geneformer fine-tuned on within-Crohn's labels, so the confound cannot leak: donor AUC 0.68 on 21 unseen donors (zero-shot 0.62), healthy donors on the uninflamed side. In-silico knockout of 219 rule-selected genes: in fibroblasts 41/118 shift inflamed cells toward uninflamed (z > 2) vs 0/15 matched nulls.

**Q4 Targetable, safe?** Clinical credit counts only for drugs in ATC classes of approved IBD drugs: 81 co-medication links (caffeine, laxatives, PPIs, NSAIDs) drop without a list. Complex-level mechanisms get half credit (thalidomide→CUL4A); artefacts get none. One hand-coded flag remains: IL-17 blockade worsened Crohn's.

**Q5 How to rank?** H = human evidence (clinical 0.9, genetics 0.8, animal and literature 0.2). A = target-likeness from a cross-fitted logistic model on 93 clinical genes, from atlas and model features only: out-of-fold AUROC 0.84 (DE alone 0.72). Score = H·(0.8 + 0.4A) + 0.3·A·(1 − H): data reorders by ±20% but cannot evict strong human evidence. Ten capped swaps from submission 1 added Phase 3 targets IMPDH1, NCBP2 and high-A genetic hits (SH2B3, IRF5…), removing CXCL1 (no human evidence) and PTPN2 (A 0.02).

**Q6 Complete?** Every IBD theme has ≥ 5 genes (barrier 7, autophagy 6, fibrosis 5).

**Q7 Shown?** Versus submission 1: approved 18 vs 17, Phase 3+ 38 vs 37, genetics-only 50 vs 50, KEGG 16 vs 18, approved NDCG 0.81 vs 0.73. Perturbing all eight constants ±50% keeps a median 83 of the unconstrained top 100. Knockout strength gets a small negative weight in A.

**Example target: OSMR (rank 29), picked by a fixed rule** (best non-approved gene passing Q1–Q4).
- **Q1:** marks inflammatory F2 fibroblasts (82% of cells vs 37% elsewhere).
- **Q2:** up in inflamed fibroblasts (log2FC 0.96, padj 1e-13, also within Crohn's) while its ligand OSM rises in macrophages (log2FC 3.1): a macrophage→fibroblast axis linking both focus cell types.
- **Q3:** knockout moves inflamed fibroblasts toward uninflamed (z 6.7, 4th of 215; zero-shot 6.5); genetics 0.73.
- **Q4:** cell-surface receptor; the antibody vixarelimab is in a Phase 2 IBD trial.
- **Why:** high mucosal OSM predicts anti-TNF failure (West et al., Nat Med 2017).
