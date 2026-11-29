# IBD target ranking: rationale (submission-1 list, rewritten)

**Approach.** We combined four independent lines of evidence about each gene:
1. human genetic and clinical evidence (Open Targets and IBD trials);
2. donor-level differential expression in the atlas;
3. a composite atlas ranking with its own DE, cell-type specificity and a fine-tuned foundation model;
4. an in-silico knockout screen.

They were fused by weighted reciprocal-rank fusion. Each weight reflects how much **new, independent** information a line adds (measured by rank correlation between lines), not how well it recovers known targets.

**Data use.** Our EDA found three traps:
- Healthy vs Crohn's is confounded with sample series (Cramér's V = 0.94).
- Donor variation is about 14× the condition effect.
- Inflamed fibroblasts carry ambient myeloid RNA.

So expression evidence is donor-level pseudobulk DESeq2 (fibroblasts and four macrophage groups; sex, age, cohort), replicated in both cohorts. The main results were checked in the confound-free inflamed-vs-uninflamed Crohn's contrast: 60 of 62 known-target effects keep their sign. Pooled-macrophage hits count only when a macrophage subtype confirms them, because cell-mix shifts are not induction.

**Model use.**
- **Benchmark:** we compared three Helical foundation-model set-ups on held-out donors: Geneformer zero-shot, scGPT zero-shot, and Geneformer fine-tuned on fibroblast/macrophage × healthy/inflamed.
  - Fine-tuning raised healthy-vs-inflamed separation from 0.66 to 0.77 in fibroblasts.
  - It raised the knockout score of positive-control targets from z = −0.44 to +1.53.
- **Knockout screen:** two screens covered 389 candidate genes. Deleting each gene in inflamed cells measures whether the cells move toward the healthy state, against 15 expression-matched null genes.
- **Honest result:** knockout scores recover known targets only modestly (AUC 0.55 clinical, 0.58 genetic). So the screen gets a small fusion weight and acts mainly as a tie-breaker.

**Ranking logic.**
- One strong human-evidence line is enough to rank a gene, so validated targets that scRNA-seq barely detects stay in (TNF, ITGB7, IL23A).
- A gene supported only by the atlas needs two independent atlas analyses. This kept downstream inflammation markers out (NAMPT, GBP1, HIF1A).
- The fused list is stable under ±50% weight perturbations.

**Avoiding genes.**
- Co-medication and symptom-relief targets: proton-pump inhibitors, statins, xanthine oxidase, angiotensin receptor, vitamin D receptor, NSAID/COX.
- Drug-target links with no IBD biology: caffeine to adenosine receptors, laxatives to GUCY2C, thalidomide to E3-ligase scaffold proteins.
- Dissociation-stress genes (SOCS3, JUNB, FOS) get no expression credit.
- Mitochondrial, ribosomal, immunoglobulin, haemoglobin and non-coding genes are excluded.
- IL17A/IL17RA are excluded because blocking IL-17 worsened Crohn's disease.

**Example target: OSMR ([TBD rank]).**
- **Mechanism:** inflammatory monocytes and macrophages make OSM (*r* = +0.65 vs healthy donors, +0.53 within Crohn's). Its receptor OSMR is induced in fibroblasts: from 31% to 51% of cells, *r* = +0.60, and +0.41 within Crohn's.
- **Disease state:** OSMR marks the inflammatory VCAM1+/CCL2+ fibroblast state that appears in inflamed tissue. It replicates in both cohorts and links the two focus compartments.
- **Human evidence:** genetic evidence, and an anti-OSMR antibody (vixarelimab) in trials.
- **Clinical relevance:** high OSM predicts non-response to anti-TNF, which defines a patient group that needs it.

**Limitations.** Sparse cytokines are near-invisible in scRNA-seq, knockout signals are modest, and the co-medication exclusions are curated classes rather than a learned rule.
