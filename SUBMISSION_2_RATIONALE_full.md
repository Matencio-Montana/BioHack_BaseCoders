Exploratory analysis:
- Before any ranking we checked the atlas at donor level: 69,005 fibroblasts, macrophages and monocytes from 343 donors. Each donor gives one value per cell type, so a donor with many cells cannot drive a result.
- Quality is usable. A light filter (at least 200 genes, at most 25% mitochondrial reads) removes 6.4% of cells. Crohn's monocytes look worse cell by cell, but two donors make 58% of the failing cells; per donor the gap disappears.
- The main trap is a confound: 228 of 232 healthy donors come from one sample series and 100 of 111 Crohn's donors from another, so a healthy vs Crohn's difference could be a processing artefact. We repeated every result within Crohn's (inflamed vs uninflamed, same series): the effects agree (Spearman 0.73-1.0) and 60 of 62 known-target hits keep their direction.
- Inflamed tissue changes its cells: recruited neutrophil-like monocytes rise from 0.8% to 14% of myeloid cells, resident CD163-hi macrophages fall from 30% to 13%, and fibroblasts switch to an inflammatory VCAM1+ CCL2+ state (0.7% to 13.5%).
- TNF/NF-kB and JAK-STAT are the most activated pathways in both fibroblasts and macrophages, the same pathways that anti-TNF drugs and JAK inhibitors block.
- Known drug targets light up where expected: OSM in inflammatory myeloid cells, its receptor OSMR in fibroblasts (31% of cells in healthy, 51% in inflamed), and JAK2, IL1B and TREM1 in macrophages. The data carries real target biology.
- Gene filter: 14,077 of 33,538 genes are kept (detected in at least 2% of cells of one cell type in one condition, in at least 5 donors), and all 20 control targets survive. Neutrophil RNA leaks into inflamed fibroblast droplets (ambient RNA), so myeloid genes measured in fibroblasts are treated as suspect.

Data use:
- Crohn's inflammation is sustained by a loop between macrophages and fibroblasts: macrophages release cytokines, and fibroblasts answer with chemokines that recruit more immune cells. We looked for genes that are switched on in these two cell types in inflamed tissue.
- We ran donor-level pseudobulk DESeq2 on 343 donors (232 healthy, 111 Crohn's) in fibroblasts and four macrophage subtypes, adjusting for sex, age and cohort.
- A gene counts as DE-supported only if it is significantly up in inflamed tissue (padj < 0.05) in both the discovery and replication cohorts. 1,490 genes pass; 36 of our 100 are among them.
- Ligand-receptor: a signal needs a sender and a receiver. We joined 4,567 known ligand-receptor pairs to the DESeq2 results, in both directions between macrophages and fibroblasts. A pair is strong if the ligand is up and replicated, the receptor is also up, and the score beats a permutation null (p < 0.05). 27 pairs are strong.
- The analysis recovers known biology without being told: OSM -> OSMR ranks 3rd of 4,567 pairs (p = 0.002). Macrophage OSM acting on fibroblast OSMR is the pathway linked to anti-TNF non-response. CCL2 -> CCR2, the signal fibroblasts use to recruit monocytes, is also strong.
- The atlas gives six separate evidence lines for each gene: DESeq2, ligand-receptor pairs, two classifiers trained on atlas features, a composite list and a Geneformer knockout list. 92 of our 100 genes are supported by at least one line and 68 by two or more.

Model use:
- Geneformer knockout, zero-shot: we deleted each gene in inflamed cells and measured movement toward the healthy state, against 100 random genes (250 genes in fibroblasts, 496 in CD163-hi macrophages).
- The model separated healthy from inflamed cells only weakly (AUC 0.635 and 0.578). Of our 100 genes, 26 were tested and none beat the random genes. The one clear hit of the screen, CXCL1 (z = 4.10, p = 0.029), has no human evidence and is not in the list.
- Because healthy vs Crohn's carries the series confound, we fine-tuned Geneformer on within-Crohn's labels only (inflamed vs uninflamed). It separates the two states on 21 unseen donors (donor-level AUC 0.68, against 0.62 zero-shot) and places healthy donors on the uninflamed side.
- With this model we knocked out 219 rule-selected genes: 41 of 118 tested in fibroblasts moved inflamed cells toward uninflamed (z > 2), against 0 of 15 matched random genes.
- An earlier fine-tune on healthy vs inflamed cells separated the states better (0.77 fibroblasts, 0.63 macrophages), but that contrast is the confounded one. Its knockout score enters only the composite list, at 10% weight, and can only raise a gene.
- ML score: classifiers trained on atlas features only (DE statistics, expression in 57 cell types, specificity) learn what known IBD targets look like in tissue. Each gene is scored by models that never saw its label. AUC for known drug targets is 0.74, against 0.66 for hand-set weights.
- The models reorder genes and bring in genes at the bottom of the list. They do not set the top of the list.

Ranking logic:
- Each gene gets one score from two blocks that are kept apart. H is human genetic and clinical evidence (Open Targets and Amass trials), counted once. A* is the agreement of the six atlas and model lines.
- Score = H x (0.8 + 0.4 x A*) + 0.3 x A* x (1 - H). Human evidence leads because genetics is the only evidence of cause; expression shows where and when the gene acts. Atlas evidence moves a well-supported gene by at most 20% and is the only way up for a weakly supported one.
- A* is a weighted mean of the six lines. The weights are measured, not chosen: a line's weight is how much better than chance it recovers 93 clinical-stage targets it never saw (AUC minus 0.5). Result: ML score 0.41, cross-validated logistic model 0.37, DESeq2 0.10, composite list 0.09 (discounted because 45% of it is Open Targets), ligand-receptor 0.02, zero-shot knockout list 0.003.
- A line that does not beat chance gets no say. This is why the zero-shot knockout list has almost no weight.
- Agreement between lines moves genes. ICAM1 (DESeq2, ML score, composite and ligand-receptor) rises from 81 to 27 and PLAU from 85 to 43. MST1, supported by one model only, falls from 36 to 95. DHFR, the methotrexate target, has no atlas line and falls from 21 to 59.
- The list starts from the seven-question pipeline's top 100 (below). A gene is swapped only if the score gain is above 0.05, at most 10 swaps, and never an approved or Phase 3 target. Five genes entered: TNFRSF1A (cytokine signalling into fibroblasts), CCR5 (leukocyte recruitment, with ligand-receptor support), TAGAP, SYK and PTPN2.
- The list covers the main axes of IBD biology: leukocyte trafficking (16 genes), JAK-STAT and cytokine receptors (16), IL-12/IL-23 and T-cell differentiation (13), established immunomodulator drug targets (13), innate sensing and IL-1 (12), TNF and NF-kB (10), IL-10 and TGF-beta (6), epithelial barrier (6), co-stimulation and antigen presentation (5).
- Evidence labels: all 100 genes have human evidence (H of 0.5 or more). 92 also have atlas support, and 8 rest on human evidence alone (PPAT, TLR9, DHFR, DLD, ELANE, NCBP2, NCBP1, S1PR5).
- Most genes without DE support act in other cells, as expected: of 64, 43 are detected most outside fibroblasts and macrophages (CD3E in 93.5% of tissue-resident CD8+ T cells, IL23R in 86.0% of ILCs). Their drugs work on T cells or endothelium, so a fibroblast and macrophage contrast cannot confirm them.
- Against submission 1: the same number of approved (17) and Phase 3+ (37) targets, ranked higher (NDCG 0.92 against 0.90, and 0.70 against 0.69), and 51 against 50 genetics-only genes. Changing all six weights by up to 50% keeps a median of 99 of the 100 genes.

Genes avoided:
- Mitochondrial, ribosomal, immunoglobulin, haemoglobin and non-coding RNA genes are excluded: they mark cell quality or ambient RNA, not disease. Dissociation-stress genes (FOS, JUN, SOCS3) get no expression credit, because tissue handling switches them on.
- Clinical credit counts only for drugs in the therapeutic classes of approved IBD drugs. This removes 81 co-medication links (caffeine, laxatives, statins, NSAIDs) without a hand-written list. These drugs appear in IBD trials but do not treat inflammation.
- Every gene in the list is in the atlas and detected in at least 1% of the cells of one cell type. PDE4C (0.9% at most) and IL13 (0.1%) fail and are out.
- Approved targets made by rare cells are kept: IL12A (3.0% of enterochromaffin cells) and S1PR5 (5.1% of GZMK+ CD8+ T cells).
- IL17A and IL17RA are penalised: IL-17 blockade worsened Crohn's.

Batch effect:
- Two technical batches could mimic a disease signal: V3 bead chemistry (18 donors, 13 of them inflamed Crohn's and only 2 healthy) and one enzyme lot, SLBZ4589 (41 donors, which include all the V3 donors).
- We re-ran DESeq2 in all five cell groups without those donors and judged genes by direction and effect size, since fewer donors means less power.
- All 3,429 original hits stayed up in inflamed tissue, at least 99.5% kept half or more of their effect, and fold changes kept their order (Spearman 0.96-0.98).
- None of the DE-supported genes we checked one by one flipped sign or lost half its effect; the weakest, NFKBIA, kept 51%.

Seven-question pipeline:
- The list is built on one generic pipeline that asks the same seven questions of all 35,121 genes. No IBD gene list is coded in; known targets are used only as held-out labels or for evaluation.
- Q1, where is the disease: a rule (donor-level share up in both contrasts) picks five disease states: inflammatory fibroblasts F2, F3 and F12, monocyte-derived M6 and neutrophil-like M13.
- Q2, what changes: DESeq2 in both contrasts, active transcription factors and pathways (CollecTRI, PROGENy), and ligand-receptor pairs.
- Q3, what drives it: the within-Crohn's Geneformer knockout screen (Model use) and human genetics.
- Q4, is it targetable and safe: the drug-class rule and the IL-17 penalty (Genes avoided).
- Q5, how to rank: human evidence plus an atlas score from a cross-validated logistic model on 36 atlas and model features, with no Open Targets input (AUC 0.84 for clinical-stage targets, 0.72 with DE alone). In the final list this model is one of the six lines of A*.
- Q6, is the list complete: genes are counted per IBD theme (Ranking logic).
- Q7, can we show it: lists are compared by a decision rule fixed before the run (lose at most one approved, Phase 3+ or genetics-only target, and do not lower NDCG). The final list passes it against submission 1.

Example target: OSMR (#20):
- OSMR is the receptor for oncostatin M (OSM) on fibroblasts. Macrophages make OSM; fibroblasts that receive it switch to the inflammatory state and release chemokines that recruit more immune cells. It links our two focus cell types.
- It is the highest-ranked gene without an approved or Phase 3 drug that passes all four evidence questions (where, what changes, what drives it, targetable). Four of the six atlas lines support it.
- Genetics: Open Targets genetic score 0.73.
- Expression: the share of fibroblasts expressing it rises from 31% (healthy) to 51% (inflamed). It marks the inflammatory F2 fibroblast state (82% of its cells, 37% of other fibroblasts).
- DESeq2 confirms it is up in inflamed fibroblasts (log2FC 0.86, padj 2 x 10^-11) in both cohorts, and within Crohn's (log2FC 0.65, padj 0.007). It is 44th of the 1,490 DE genes. Its ligand OSM is up in macrophages (log2FC 3.2, both cohorts).
- Ligand-receptor: OSM -> OSMR is the 3rd strongest of 4,567 pairs (p = 0.002).
- Knockout: in the within-Crohn's screen, deleting OSMR in fibroblasts moves inflamed cells toward uninflamed (z = 6.7, 4th of 215 genes; z = 6.5 with the zero-shot model). Our first zero-shot screen, scored against healthy cells, did not single it out.
- The ML score is less convinced (top 18% of 15,121 genes).
- Targetable: OSMR is a cell-surface receptor, and the antibody vixarelimab is in a Phase 2 trial.
- Why it matters: high OSM in the gut wall predicts failure of anti-TNF drugs (West et al., Nat Med 2017), so OSMR is a target for the patients our top-ranked TNF drugs do not help.
- Genetics, expression, the ligand-receptor analysis and the knockout agree, and a drug already exists to test it.
