Data use:
- Crohn's inflammation is sustained by a loop between macrophages and fibroblasts, so we looked for genes switched on in these two cell types in inflamed tissue.
- Donor-level pseudobulk DESeq2 on 343 donors: 1,490 genes are up in inflamed tissue in both cohorts, and 36 of our 100 are among them.
- Healthy and Crohn's donors come from different sample series, so every result was repeated within Crohn's (inflamed vs uninflamed).
- Ligand-receptor: of 4,567 known pairs, 27 are strong between macrophages and fibroblasts (permutation p < 0.05).

Model use:
- Geneformer was fine-tuned on within-Crohn's labels only, so the series confound cannot leak (donor-level AUC 0.68 on 21 unseen donors, 0.62 zero-shot).
- Knocking out 219 rule-selected genes: 41 of 118 in fibroblasts moved inflamed cells toward uninflamed (z > 2), against 0 of 15 matched random genes.
- Two classifiers trained on atlas features only score each gene without seeing its label (AUC 0.83 and 0.80 for clinical-stage targets; DESeq2 alone 0.58).

Ranking logic:
- Score = H x (0.8 + 0.4 x A*) + 0.3 x A* x (1 - H). H is human genetic and clinical evidence, counted once. It leads because genetics is the only evidence of cause.
- A* is the agreement of six atlas and model lines. It moves a well-supported gene by at most 20% and is the only way up for a weak one.
- Its weights are measured, not chosen: how much better than chance each line recovers 93 clinical-stage targets it never saw. ML score 0.41, logistic model 0.37, DESeq2 0.10, composite list 0.09, ligand-receptor 0.02, zero-shot knockout list 0.003.
- Agreement moves genes: ICAM1, supported by four lines, gains 54 places; DHFR, supported by none, loses 38.
- Against submission 1: the same 17 approved and 37 Phase 3+ targets, ranked higher (NDCG 0.92 against 0.90). Changing every weight by up to 50% keeps 99 of 100 genes (median).

Genes avoided:
- Every gene is detected in at least 1% of the cells of one atlas cell type. PDE4C (0.9%) and IL13 (0.1%) are out.
- Mitochondrial, ribosomal, immunoglobulin and dissociation-stress genes get no credit.
- Clinical credit counts only for drug classes of approved IBD drugs, which removes 81 co-medication links (caffeine, statins).

Example target: OSMR (#20):
- OSMR is the fibroblast receptor for oncostatin M (OSM), which macrophages make: it links our two focus cell types.
- Genetics: 0.73. Expression: 31% of healthy fibroblasts and 51% of inflamed; up in both cohorts (log2FC 0.86, padj 2 x 10^-11) and within Crohn's.
- Ligand-receptor: OSM -> OSMR is 3rd of 4,567 pairs (p = 0.002).
- Knockout: deleting it moves inflamed fibroblasts toward uninflamed (z = 6.7, 4th of 215 genes).
- Targetable: a cell-surface receptor; the antibody vixarelimab is in a Phase 2 trial.
- High gut OSM predicts anti-TNF failure (West et al., Nat Med 2017), so OSMR could help patients the TNF drugs do not.
