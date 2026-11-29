# IBD target ranking: a seven-question system

**Approach.** One generic pipeline asks seven questions of every gene: where the disease is, what changes, what drives it, whether it is targetable and safe, how to rank it, whether the list is complete, and whether we can justify it. Only the atlas and the disease name are disease-specific. Known targets serve as cross-fitted training labels or for evaluation, never to tune weights.

**Data use.** The EDA found three traps:
- Healthy vs Crohn's mirrors sample series (Cramér's V = 0.94).
- Donor variation is about 14× the condition effect.
- Inflamed fibroblasts carry ambient myeloid RNA.

So we use donor-level pseudobulk DESeq2 (fibroblasts and four macrophage groups), replicated in both cohorts and confirmed in the confound-free inflamed-vs-uninflamed Crohn's contrast. A rule selects the disease cell states (F2, F3, F12 fibroblasts; M6, M13 myeloid). Regulators (CollecTRI, PROGENy) and ligand-receptor pairs (OmniPath) add mechanism. Stress, ambient and cell-mix signals get no credit.

**Model use.**
- Geneformer fine-tuned on Helical with **within-Crohn's** labels, so the series confound cannot leak. Honest result: on 21 held-out donors, its embedding did not separate inflamed from uninflamed cells (AUC 0.51 in fibroblasts).
- In-silico knockout of 219 rule-selected genes: in fibroblasts, 41 of 118 genes moved inflamed cells toward the uninflamed state with z > 2, against 0 of 15 matched null genes. Zero-shot Geneformer agrees (Spearman 0.64). In macrophages only 4 of 119 did. The knockout is one feature of A, and the model gave it a slightly negative weight: knockout strength does not predict clinical success.
- A cross-fitted logistic model learns target-likeness from 93 clinically validated genes. Out-of-fold AUROC is 0.84, and 0.86 on KEGG IBD genes never used as labels. LightGBM overfit (0.57) and was dropped.

**Ranking logic.** `score = H·(0.8 + 0.4·A) + 0.3·A·(1 − H)`.
- `H` is human evidence: clinical 0.9, genetics 0.8, animal and literature 0.2.
- `A` is atlas target-likeness. It shifts a gene by up to 20% and is the only way in without human evidence; it brought in 12 genes (TNFAIP3, TNFRSF1A, IRF1, CD28…).
- Approved and Phase 3 targets keep a slot. Atlas-only genes need two independent lines.
- With the constants perturbed by ±50%, the median overlap is 98 of 100 genes.

**Avoiding genes, by rules.**
- Clinical credit counts only for drugs in the therapeutic classes of approved IBD drugs (ATC). This automatically drops caffeine→adenosine receptors, laxatives→GUCY2C, PPIs, statins, vitamin D and NSAIDs (81 genes).
- Complex-level mechanisms get half credit (thalidomide→CUL4A/DDB1).
- Genes undetected anywhere in the atlas and without genetics are dropped (MC2R).
- Artefacts are excluded. IL17A/IL17RA are penalised, because blocking IL-17 worsened Crohn's.

**Example: OSMR (rank 90).**
- Inflammatory monocytes and macrophages make OSM (*r* +0.65; +0.53 within Crohn's).
- OSMR rises in fibroblasts from 31% to 51% of cells (*r* +0.60; +0.41 within Crohn's) and marks the inflammatory F2 state.
- Genetics 0.73. Deleting OSMR moves inflamed fibroblasts toward the uninflamed state: z = 6.7, the 4th strongest of 118 genes.
- An anti-OSMR antibody is in trials, and high OSM predicts anti-TNF non-response.

**Limits.** Sparse cytokines rely on human evidence. Knockout signals are modest. One outcome flag (IL-17) is hand-coded.
