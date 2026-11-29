# Example target

Automatic pick: the highest-ranked anchored gene with clinical < 0.5 that passes Q1 (`q1_pass`), is up in both contrasts (Q2), has knockout z > 2 (Q3; z = 0 means not screened or low power) and passes Q4 (`q4_pass`). Genes meeting the rule, in anchored order: OSMR, NFKBIA.

## Automatic pick: OSMR

**OSMR.** Rank 29 in the anchored list (rank 5 in submission 1); v2 score 0.998. Human evidence H = 0.79 (clinical 0.45, VIXARELIMAB (PHASE2); genetics 0.73; animal 0.00; literature 0.74). Atlas/model block A = 0.97 (cross-fitted, clinical excluded).
- Q1 where [pass]: highest detection in Mesenchymal (42.2% of cells); marks the disease-enriched state F2 inflammatory VCAM1+ NNMT+ CCL2+ (log2FC 1.89; 82% of its cells vs 37% of other cells).
- Q2 what [pass]: donor pseudobulk DE inflamed vs healthy: Fibroblasts log2FC 0.96 (padj 1.0e-13, replicated yes); inflamed vs uninflamed within Crohn's: Fibroblasts log2FC 0.65 (padj 6.6e-03); up in both contrasts: yes. Ligand-receptor score as receptor 0.55, as ligand 0.00.
- Q3 drives [pass]: in-silico knockout z = 6.74 in the within-CD fine-tuned Geneformer screen (rank 4 of 215 screened genes; percentile 0.986); Open Targets genetics 0.73.
- Q4 targetable and safe [pass]: clinical=0.45 (raw 0.45); VIXARELIMAB PHASE2; tractability proxy=any drug.
- Q5: contributions to the cross-fitted logistic score (logit units) Q1 +1.52, Q2 +2.21, Q3 -1.61, Q4 +3.97; largest |contribution| Q4.
  The model learned these weights for the knockout features (ko_screened +0.365, ko_pct -0.288), so the knockout lowers A here: it is reported as evidence, it does not push the gene up.
- Q6 themes (GO regex): JAK-STAT / cytokine. Q7 evaluation sets: none. Mechanism beyond these numbers is [unverified].
- Our knockout, `reports/helical/ko_scores_finetuned.csv`: OSMR deleted in fibro, z 6.74 (56 cells, 11 donors).
- Our knockout, `reports/helical/ko_scores_zeroshot.csv`: OSMR deleted in fibro, z 6.52 (56 cells, 11 donors).
- J's earlier Geneformer knockout screen: OSMR was among its candidates (`candidates.csv`) and is not in its top 100 (`top 100s/model_top100.csv`).
- The ligand OSM, inflamed vs healthy: Macrophages_all log2FC 3.13 (padj 1.2e-07, replicated yes); Macrophages_ITGA4 log2FC 1.86 (padj 1.5e-02, replicated yes).
- OSMR in every DE table, inflamed vs healthy: Fibroblasts log2FC 0.96 (padj 1.0e-13, replicated yes); Macrophages_all log2FC -0.18 (padj 6.2e-01, replicated no).
- Why the earlier screen missed it [unverified]: the ligand OSM comes from macrophages, another cell, so OSMR matters through a macrophage-to-fibroblast axis; our screen deletes OSMR inside fibroblasts with a Geneformer fine-tuned on the within-Crohn's inflamed vs uninflamed axis, and recovers it.

## Runner-up (the automatic pick is OSMR itself): NFKBIA

**NFKBIA.** Rank 38 in the anchored list (rank 54 in submission 1); v2 score 0.976. Human evidence H = 0.76 (clinical 0.00; genetics 0.88; animal 0.27; literature 0.83). Atlas/model block A = 0.97 (cross-fitted, clinical excluded).
- Q1 where [pass]: highest detection in focus (88.9% of cells); marks the disease-enriched state F2 inflammatory VCAM1+ NNMT+ CCL2+ (log2FC 2.25; 88% of its cells vs 44% of other cells).
- Q2 what [pass]: donor pseudobulk DE inflamed vs healthy: Fibroblasts log2FC 0.94 (padj 1.8e-08, replicated yes); Macrophages_all log2FC 0.60 (padj 6.4e-05, replicated yes); inflamed vs uninflamed within Crohn's: Fibroblasts log2FC 0.72 (padj 2.5e-02); Macrophages_all log2FC 0.85 (padj 6.7e-04); up in both contrasts: yes. Ligand-receptor score as receptor 0.00, as ligand 0.00.
- Q3 drives [pass]: in-silico knockout z = 2.84 in the within-CD fine-tuned Geneformer screen (rank 29 of 215 screened genes; percentile 0.870); Open Targets genetics 0.88.
- Q4 targetable and safe [pass]: clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none).
- Q5: contributions to the cross-fitted logistic score (logit units) Q1 +0.18, Q2 +3.92, Q3 -0.87, Q4 +0.68; largest |contribution| Q2.
  The model learned these weights for the knockout features (ko_screened +0.365, ko_pct -0.288), so the knockout lowers A here: it is reported as evidence, it does not push the gene up.
- Q6 themes (GO regex): TNF / NF-kB; JAK-STAT / cytokine. Q7 evaluation sets: genetics_only. Mechanism beyond these numbers is [unverified].
