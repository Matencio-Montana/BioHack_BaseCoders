# IBD target ranking, submission 2: a seven-question target-discovery system

**Approach.** We built one generic pipeline that asks, for every gene, the seven questions a drug-discovery team asks: where is the disease, what changes, what drives it, is it targetable and safe, how to rank, is the list complete, and can we justify it. The only disease-specific inputs are the atlas and the disease name used to fetch public evidence. Known drug targets serve only as training labels (cross-fitted) or for evaluation, never to tune a weight.

**Data use.** Our EDA found three traps:
- Healthy vs Crohn's is confounded with sample series (Cramér's V = 0.94).
- Donor-to-donor variation is about 14× the condition effect.
- Inflamed fibroblasts carry ambient myeloid RNA.

So all statistics are donor-level pseudobulk DESeq2 (fibroblasts and four macrophage groups; sex, age and cohort as covariates), replicated across the two cohorts, and confirmed in the confound-free inflamed-vs-uninflamed Crohn's contrast. A rule, not a hand-picked list, selects the disease-enriched cell states: F2, F3 and F12 fibroblasts, and M6 and M13 myeloid cells. Regulator activity (CollecTRI, PROGENy) and curated ligand-receptor pairs (OmniPath) add mechanism. Stress, ambient and composition-only signals get no expression credit.

**Model use.**
- *Helical:* Geneformer fine-tuned on **within-Crohn's** labels (uninflamed vs inflamed, same sample series), so the confound cannot leak into the model; [TBD held-out separation]. In-silico knockout of [TBD] genes chosen by a generic rule, scored against expression-matched null genes; [TBD result].
- *Target-likeness model:* a cross-fitted logistic model learns what a validated target looks like in the atlas from 93 clinically validated genes, then scores all 35,121 genes. Out-of-fold AUROC is 0.85, and 0.86 on KEGG IBD-pathway genes never used as labels. LightGBM overfit (AUROC 0.57) and was dropped.

**Ranking logic.** `score = H·(0.8 + 0.4·A) + 0.3·A·(1 − H)`.
- `H` is human evidence, combined as a probabilistic OR: clinical 0.9, genetics 0.8, animal 0.2, literature 0.2.
- `A` is atlas target-likeness. It moves a gene up or down by up to 20%, and it is the only route in for genes without human evidence.
- Approved and Phase 3 targets keep a top-100 slot. A gene without human evidence needs two independent atlas lines.
- Compared with ranking on human evidence alone, the atlas brings in 11 genes (e.g. TNFAIP3, TNFRSF1A, IRF1, GATA3, CCR5) and reorders the rest.
- The list is stable: with all four constants perturbed by ±50%, the median overlap is 98 of 100 genes.

**Avoiding genes (generic rules, not lists).**
- Clinical credit counts only for drugs in the therapeutic classes of approved IBD drugs (ATC L, A07). This automatically removed credit from 81 genes: caffeine to adenosine receptors, laxatives to GUCY2C, proton-pump inhibitors, statins, vitamin D, NSAIDs.
- Multi-subunit complexes get half credit (thalidomide to CUL4A/DDB1).
- Genes undetected in every atlas compartment and without genetic support are dropped (e.g. the ACTH receptor MC2R).
- Artefact classes are excluded (mitochondrial, ribosomal, Ig, haemoglobin, ncRNA, epithelial ambient).
- IL17A/IL17RA are flagged negative, because blocking them worsened Crohn's disease.
- Of the DE baseline's top 100, 44 genes lacked any second line of evidence, and stress genes such as SOCS3 and JUNB were neutralised.

**Example target: OSMR (rank 29).**
- **Mechanism:** inflammatory monocytes and macrophages make OSM (donor-level *r* = +0.65 vs healthy, +0.53 within Crohn's). Its receptor OSMR is induced in fibroblasts: from 31% to 51% of cells, *r* = +0.60, and +0.41 within Crohn's.
- **Disease state:** OSMR marks the inflammatory F2 state (log2FC 1.9). It is up in both contrasts and in both cohorts, and it scores as a ligand-receptor link between the two focus compartments.
- **Human evidence:** genetic evidence (0.73), and an anti-OSMR antibody (vixarelimab) in trials.
- **Knockout:** [TBD].
- **Clinical relevance:** high OSM predicts non-response to anti-TNF, which points to a patient group that needs it.

**Limitations.** The atlas cannot see sparse cytokines, so human evidence carries targets such as IL23A. Knockout signals are modest. One negative-outcome flag (IL-17) is still coded by hand.
