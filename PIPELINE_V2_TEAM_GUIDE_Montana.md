# Base Coders: IBD target ranking, the complete guide to pipeline v2 (seven questions)

Imperial BioHack x Helical, IBD track, Sunday 29 Nov 2026. Branch `montana/pipeline-7-questions`.

This one file gathers everything that was spread over small notes: `reports/pipeline_7q/METHODS.md`, `rationale.md`, `example_target.md` and `cards.md`, `out/pipeline/report.md` and `CHANGELOG.md`, `MORNING.md`, and `reports/helical/ASSETS.md` and `runs.md`. The small files are still in the repo, but you only need this one.

Every number comes from `out/pipeline/` (runs of `src/pipeline/run_7q.py` and `report_7q.py`) and `reports/helical/`.

> **Warning: `out/` and `submissions/` are git-ignored.** They exist only on Montana's PC. This is why the anchored top 100 is copied in Appendix A and the evaluation report in section 9. The full 35,121-gene table for mixing (`out/pipeline/v2_gene_scores_for_mixing.csv`, 6.4 MB) must be sent separately.

## Contents

1. [In one minute](#1-in-one-minute)
2. [Where we stand](#2-where-we-stand)
3. [What we submit, and why](#3-what-we-submit-and-why)
4. [Files](#4-files)
5. [How to mix it with your model](#5-how-to-mix-it-with-your-model)
6. [Inputs](#6-inputs)
7. [The seven questions, as built](#7-the-seven-questions-as-built)
8. [Helical: fine-tuned Geneformer and the knockout screen](#8-helical-fine-tuned-geneformer-and-the-knockout-screen)
9. [Results and evaluation](#9-results-and-evaluation)
10. [Example target: OSMR (runner-up NFKBIA)](#10-example-target-osmr-runner-up-nfkbia)
11. [The submitted rationale, verbatim](#11-the-submitted-rationale-verbatim)
12. [Limits, and what was not built](#12-limits-and-what-was-not-built)
13. [Changelog: choices made during the run](#13-changelog-choices-made-during-the-run)
14. [Reproduce](#14-reproduce)
- [Appendix A. The anchored top 100](#appendix-a-the-anchored-top-100)
- [Appendix B. Evidence cards (Q1–Q7) for every gene](#appendix-b-evidence-cards-q1q7-for-every-gene)

## 1. In one minute

- **Goal.** Rank the 100 genes most likely to succeed as IBD drug targets. We use a terminal-ileum single-cell atlas (focus cell types: fibroblasts and macrophages) and Helical's foundation models.
- **Approach.** One generic pipeline asks seven questions of each of the 35,121 genes:
  - Q1, where is the disease?
  - Q2, what changes?
  - Q3, what drives it?
  - Q4, is it targetable and safe?
  - Q5, how to rank?
  - Q6, is the list complete?
  - Q7, can we show it?

  Only the atlas and the disease IDs are IBD-specific. No IBD gene or drug list is coded in, and known targets are used only as cross-fitted labels or for evaluation.
- **The trap we avoided.** Healthy vs Crohn's mirrors the sample series (Cramér's V 0.94). So every result is also tested within Crohn's (inflamed vs uninflamed), and Geneformer is fine-tuned on within-Crohn's labels only.
- **The score has two blocks:**
  - `H` is human evidence (Open Targets + Amass trials).
  - `A` is what the atlas and the model add: a cross-fitted logistic model with out-of-fold AUROC 0.84, against 0.72 with DE alone.

  `score = H·(0.8 + 0.4·A) + 0.3·A·(1 − H)`. The data can reorder a well-evidenced gene by ±20% but cannot evict it, and it is the only way into the list for weakly evidenced genes.
- **Submission 2 is the anchored list.** It keeps submission 1's 100 genes, makes at most 10 capped swaps, and reorders by the v2 score. Against submission 1: approved targets 18 vs 17, Phase 3+ 38 vs 37, approved NDCG 0.81 vs 0.73.
- **Example target: OSMR**, chosen by a fixed rule.
  - The ligand OSM rises in macrophages and its receptor OSMR rises in inflammatory fibroblasts.
  - In-silico knockout z = 6.7 (4th of 215).
  - The antibody vixarelimab is in a Phase 2 trial.

## 2. Where we stand

From `BioHack IBD track leaderboard - Leaderboard.csv` (repo root): **Base Coders is 1st of 14 with 61.22 / 100.** The 2nd team has 56.96 and the DE baseline 11.72.

| Block | Ours | Max |
|---|---|---|
| Overlap | 19.60 | 35 |
| Ranking quality | 10.19 | 15 |
| **Hit recovery** | **29.79** | **50** |
| **Functional** | **21.43** | **25** |
| Data use | 3 | 5 |
| Model use | 2 | 5 |
| Ranking logic | 1 | 5 |
| Expression filter | 3 | 5 |
| Example target | 1 | 5 |
| **Biological rationale** | **10** | **25** |

We lead on hit recovery and functional coverage, and we lose most points on the rationale. Three sub-scores are weak, and each has an answer in this guide (use it when presenting):

- Ranking logic, 1/5 → section 7, Q5.
- Model use, 2/5 → section 8.
- Example target, 1/5 → section 10.

## 3. What we submit, and why

**Verdict:** submit the **anchored** list. This follows the decision rule fixed before the run (`prompts/ranking_v2_pipeline.md`, Q7).

| Submit | File |
|---|---|
| Ranked list (100 rows, `rank,gene`) | `submissions/submission_v2_anchored.csv` (git-ignored; copied in Appendix A) |
| Rationale (445 words, seven questions, example target OSMR) | `reports/pipeline_7q/rationale.md` (copied in section 11) |

| List | Overlap with sub. 1 | Approved | Phase 3+ | Genetics-only | KEGG | Approved NDCG |
|---|---|---|---|---|---|---|
| Submission 1 | 100 | 17 | 37 | 50 | 18 | 0.732 |
| **Anchored** | 90 | **18** | **38** | 50 | 16 | **0.813** |
| Free | 78 | 18 | 37 | 51 | 16 | 0.813 |
| Sub. 1 reordered | 100 | 17 | 37 | 50 | 18 | 0.792 |

**The decision rule** (`src/ranking_v2/compare.py`, fixed before the run):
- Submit the anchored list if it loses at most 1 gene on approved, Phase 3+ and genetics-only, and does not lower NDCG.
- Submit the free list instead only if it beats the anchored list on two of these and loses on none.

**How the rule applied:**
- **Anchored passes the default rule.** It loses nothing on approved, Phase 3+ or genetics-only, and its NDCG is higher.
- **Free is not chosen.** It is one Phase 3+ target worse than anchored, so it does not beat anchored on two recalls without losing one.

**The 10 swaps** (`out/pipeline/swaps.csv`; details in section 9.5):
- In: IMPDH1, NCBP2, EGFR, SH2B3, IRF5, IRF8, ALOX5AP, IFNG, CIITA, PDGFB.
- Out: CXCL1, STAT1, IL13, PTPN2, TNFSF11, IL1B, IL27, RIPK2, CUL1, IL7R.

**Known risks (the team decides):**
- **KEGG drops from 18 to 16.** IL13, IL1B and STAT1 leave and IFNG comes in. KEGG is not one of the decision-rule proxies.
- **Some outgoing genes are plausible hidden hits.** PTPN2 has genetics 0.86 but A 0.02, and RIPK2, IL27 and IL1B also leave. This is the blind risk of the 10 swaps.
- **There is a zero-risk alternative:** `submissions/submission_v2_sub1_reordered.csv`. It has submission 1's exact 100 genes, reordered by the v2 score (NDCG 0.792 vs 0.732), and the same rationale applies. If you choose it, change the Q5 sentence about the swaps.

## 4. Files

| File | In git? | What it is |
|---|---|---|
| `out/pipeline/v2_gene_scores_for_mixing.csv` | no | **Use this one to mix.** All 35,121 genes, one row each: the score, its two blocks H and A, the evidence, the filters and the per-question flags (columns in section 5) |
| `submissions/submission_v2_anchored.csv` | no | Our recommended top 100 (`rank,gene`), copied in Appendix A |
| `submissions/submission_v2_free.csv`, `submission_v2_sub1_reordered.csv` | no | The two other lists from section 3 |
| `reports/pipeline_7q/rationale.md` | yes | The half-page rationale (section 11) |
| `out/pipeline/report.md` | no | The full evaluation (section 9) |
| `reports/pipeline_7q/cards.md` / `cards.csv` | yes | One Q1–Q7 evidence card per top-100 gene (Appendix B) |
| `reports/pipeline_7q/example_target.md` | yes | OSMR and NFKBIA, numbers only (section 10) |
| `out/pipeline/CHANGELOG.md` | no | Choices made during the run (section 13) |
| `reports/helical/` | yes | Helical assets, runs, knockout score tables (section 8) |
| `out/pipeline/*.csv` | no | Per-question tables (`q1_gene.csv` … `q7_*.csv`), `model_coefficients.csv`, `model_cv.csv`, `q5_ablation.csv`, `swaps.csv`, `exclusions.csv` |
| `src/pipeline/run_7q.py`, `report_7q.py`, `export_for_mixing.py` | yes | The code (section 14) |

## 5. How to mix it with your model

Read this first.

1. **Fuse full rankings, not top-100 lists.** In rank fusion, a gene outside a top 100 carries no information. Use `rank_score` or `rank_A` from the full table.
2. **Do not count Open Targets twice.** Our `score` is built from two blocks:
   - `H` = human evidence from Open Targets + Amass trials: clinical, genetics, animal, literature.
   - `A` = what the atlas and the foundation model add.

   If your model already uses Open Targets, fuse your prediction with our **`A`** (or `rank_A`), then add the human evidence once. Fusing our `score` with an Open Targets-based score counts Open Targets twice.
3. **Scales:**
   - `A`: a percentile in [0, 1] of the out-of-fold logistic probability, over all genes.
   - `p_logistic`: not calibrated, because the classes were balanced.
   - `H`: in [0, 1].
   - `score`: not a probability; its range is about −0.2 to 1.2.
4. **Filters worth applying to any mix:**
   - `hard_exclude`: artefact patterns (mitochondrial, ribosomal, immunoglobulin, haemoglobin, unannotated/ncRNA, epithelial ambient).
   - `not_expressed`: < 0.25% of cells in every compartment and genetics < 0.5 (9,274 genes).

   `fails_corroboration` is our stricter rule, so apply it only if you agree with it. Only 608 genes are `eligible`, i.e. pass all three filters.
5. **Circularity:**
   - `label` marks our 93 training genes (clinical ≥ Phase 2 after the class rule). Their `A` is cross-fitted: each was scored by a model that never saw its label.
   - Any recall measured on clinical targets is still partly circular through `H`.
6. **IDs.** `gene` is the atlas symbol. `ensembl_id` comes from Open Targets, and 12,087 genes have one.

**Columns:**
- Ranks and scores: `rank_score, rank_A, score, H, A, A_spread, p_logistic, label`.
- Human evidence: `c_clinical, c_genetics, c_animal, c_literature, clinical_negative, drug, stage`.
- Knockout: `ko_z, ko_pct, ko_screened`.
- Per question: `contrib_q1..q4` (logit units), `q1_pass..q4_pass`.
- Filters and lists: `hard_exclude, not_expressed, fails_corroboration, eligible, in_submission1, rank_anchored`.

**Genes passing each question,** out of 35,121:

| Flag | Q1 | Q2 | Q3 | Q4 | `eligible` |
|---|---|---|---|---|---|
| Genes | 222 | 1,328 | 375 | 17,655 | 608 |

## 6. Inputs

**Atlas.** The IBDverse terminal-ileum atlas: 300k cells from 343 donors (232 healthy, 64 Crohn's-inflamed, 47 Crohn's-uninflamed), opened read-only. The focus cell types are fibroblasts and macrophages. Each donor gave one biopsy, so the unit of replication is the donor, not the cell.

**Expression (DE).**
- Method: donor-level pseudobulk DESeq2 (`src/ranking/10_pseudobulk_de.py`), run on fibroblasts and three macrophage subtypes.
- Contrast 1: Crohn's-inflamed vs healthy, padj < 0.05.
- Contrast 2: Crohn's-inflamed vs Crohn's-uninflamed, padj < 0.1. Monocyte groups are tested in this contrast only.
- Masked genes get no DE credit: stress genes, flagged exclusions, and fibroblast genes suspected to be ambient RNA.

**Other atlas tables.** EDA substate tables, PROGENy pathways and CollecTRI regulators (`out/DataAnalysis/`). Ligand–receptor pairs from OmniPath (`out/RankingV2/cache/`).

**Human evidence.**
- Open Targets 26.09 plus Amass IBD trials (`results/prior_evidence/v2/prior_targets_v2.csv`).
- The ChEMBL ATC classes of each drug.

**Helical.** Geneformer fine-tuned within Crohn's, and an in-silico knockout screen (section 8).

**Upstream scripts** (`src/ranking_v2/`):
- `05_annotations.py`;
- `10_features.py`, which writes `features.csv` (36 atlas/model features);
- `15_human_evidence.py`, which builds `H` and applies the class and complex rules;
- `helical/`.

## 7. The seven questions, as built

**Q1. Where is the disease?**
- **The confound comes first.** Healthy vs Crohn's mirrors the sample series (Cramér's V 0.94), and donors vary about 14× more than condition. So every result is also tested within Crohn's, inflamed vs uninflamed.
- **Disease states, chosen by rule.** A substate is disease-enriched if its donor-level share rises in both contrasts: Healthy vs CD-inflamed, and CD-uninflamed vs CD-inflamed. The rule selects five states:
  - fibroblasts F2 (VCAM1+ CCL2+), F3 (MMP1/3+) and F12 (C3+);
  - myeloid M6 (FCN1+ monocyte-derived) and M13 (neutrophil-like).
- **Features:** the disease-state log2FC and specificity against the atlas compartments.
- **Pass:** state log2FC > 0 and expressed.

**Q2. What changes?**
- **Features:**
  - signed DE in both contrasts (the direction is kept, not filtered);
  - TF activity (CollecTRI) and active-pathway footprints (PROGENy);
  - ligand and receptor scores (OmniPath pairs crossed with DE).
- **Pass, any of:**
  - up in both contrasts;
  - up in at least 2 groups;
  - an active TF;
  - a ligand–receptor score.

**Q3. What drives it?**
- **Knockout score:** the knockout z from the within-CD fine-tuned Geneformer (section 8).
  - Screen: 219 rule-selected genes, scored against 15 expression-matched nulls, averaged per donor.
  - Only (gene, cell type) pairs from the DE/PROGENy rules are used, never positive controls.
  - Low-power and artefact genes get 0.
- **Bounding:** the score is used as `ko_pct`, the percentile among the 215 genes with a usable score; unscreened genes get 0.
- **Genetics:** Open Targets genetics, `c_genetics`.
- **Pass:** knockout z > 2 or genetics ≥ 0.5.

**Q4. Is it targetable and safe?**
- **Therapeutic-class rule.** Clinical credit counts only for drugs in the ATC classes of approved IBD drugs. This removes 81 co-medication links (caffeine, laxatives, PPIs, statins, NSAIDs, …) without any hand-written list.
- **Complex rule.** Drugs acting on multi-subunit complexes give half credit (thalidomide → CRBN, CUL4A, DDB1, RBX1).
- **Negative evidence.** `clinical_negative` is set for IL17A and IL17RA. This is the one hand-coded flag: IL-17 blockade worsened Crohn's.
- **Artefacts and expression.** Artefact patterns and `not_expressed` remove genes.
- **Tractability.** No tractability data is available, so "has any drug at any stage" is used as a stated proxy.
- **Pass:** not an artefact, expressed, and no negative evidence.

The `q1_score`…`q4_score` columns are descriptive. Only `H` and `A` enter the final score.

**Q5. How to rank?** (This is the answer to "ranking logic".)
- **Labels:** `c_clinical` ≥ 0.45 (Phase 2 or later after the class rule), which gives 93 genes.
- **Features:** the 36 atlas/model columns, with no Open Targets field. They are grouped by question:
  - Q1: specificity and disease state;
  - Q2: DE, regulators and ligand–receptor scores;
  - Q3: `ko_pct` and `ko_screened`;
  - Q4: `is_ligand`, `is_receptor` and `gene_filter_keep`.
- **Model:** L2 logistic regression (C = 0.1, balanced classes, standardised features), cross-fitted with 5 folds × 20 seeds.
  - `A` = the percentile rank of the mean out-of-fold probability.
  - `A_spread` = its standard deviation across seeds.
- **Score:** `H = 1 − Π(1 − w·e)` with weights clinical 0.9, genetics 0.8, animal 0.2 and literature 0.2. One strong line of evidence is enough for a high H. Then:
  ```
  score = H·(0.8 + 0.4·A) + 0.3·A·(1 − H) − 0.2·clinical_negative
  ```
  - A moves a gene with strong human evidence by at most ±20% and cannot evict it.
  - A is the only way into the list for genes with weak human evidence.
- **Per-question contributions:** the full-data coefficient × the standardised feature, summed per question group.
- **Corroboration.** A gene with clinical < 0.45, genetics < 0.5 and H < 0.5 needs at least 2 of 4 data families: DE, disease state, regulator/ligand–receptor, or knockout z > 2.

**Q6. Is the list complete?**
- **Free list:**
  - It guarantees a slot to the 37 eligible genes with clinical ≥ 0.8 (approved or Phase 3).
  - It then takes the top genes by score among the 608 eligible genes.
  - A guarded diversity step (MMR, λ 0.8) may only swap genes with H < 0.5 at ranks 61–100. There were 0 such slots.
- **Theme check.** We counted genes per IBD theme with a regex over GO BP term names. Every theme has ≥ 5 genes, so nothing was added.
- **Enrichment.** Offline GO BP enrichment of each list against the 25,848 expressed genes.

**The anchored list (recommended):**
- It starts from submission 1's 100 genes.
- **Outgoing candidates** are genes among submission 1's 30 lowest v2 scores, never an approved or Phase 3 gene.
- **Incoming candidates** are genes from the free top 100 that pass Q4, approved or Phase 3 genes first. This rule was added during the run (section 13).
- **Swap rule:** a swap happens only if the score gain is > 0.05, with at most 10 swaps. The final 100 are ordered by the v2 score.

**Q7. Can we show it?** The evaluation sets are read only by the report: approved IBD targets, Phase 3+, genetics-only genes and KEGG hsa05321. The decision rule (section 3) was fixed before the run.

## 8. Helical: fine-tuned Geneformer and the knockout screen

This is the answer to "model use". Scripts are in `src/ranking_v2/helical/` (`common.py` sets paths to `out/RankingV2/helical/`). Small result tables are in `reports/helical/` (in git); large files are in `out/RankingV2/helical/` (git-ignored, on Montana's PC).

### 8.1 Fine-tuned model

| Name | Version | Model id | Base | Trained on |
|---|---|---|---|---|
| `gf12L_IBD_withinCD_fibromacro_4class` | 1 | `7b393d53-4b07-4f2d-a500-c5da3a30b3ab` | `gf-12L-40M-i2048` | 4 classes, {fibro, macro} × {CD_uninflamed, CD_inflamed}: 6,100 cells from 88 CD donors (≤ 50 per donor per class); validation on 1,583 cells from 21 held-out CD donors |

- **Settings:** 2 epochs, lr 1e-4 constant, batch 16, 2 trainable layers, weight decay 0.01, seed 42.
- **Run:** `mcp-2026-11-29T03-42-19-080Z-2ebpcs`, 5 min, 0.83 credits.
- **Weights:** they are **not downloadable** (the run has no artifacts), so the model is usable on the platform only.
- **Why within-CD labels:** Healthy vs Crohn's mirrors the sample series (Cramér's V 0.94). The model only ever sees one series, so that confound cannot leak into it.
- **Donor split:** `reports/helical/donor_split.csv`. Every CD donor has only one condition, so the held-out split is by donor within each condition.

### 8.2 Datasets and runs

| Dataset id | Content | Local copy |
|---|---|---|
| `80ff7252-2b72-4588-9e7c-071908293c46` | fine-tune train set, 6,100 cells, raw counts, label `ft_label` | `out/RankingV2/helical/ft_train.h5ad` |
| `1a7c2f11-8cec-44dc-9ad6-d09f73497d9d` | fine-tune held-out set, 1,583 cells, 21 CD donors | `out/RankingV2/helical/ft_heldout.h5ad` |
| `a4fc26b5-97dd-40c4-85e3-2771e0d798ee` | knockout screen, 30,958 cells, held-out donors only | `out/RankingV2/helical/screen_input.h5ad` |

| Run | Model | Dataset | Credits | Local file |
|---|---|---|---|---|
| `…03-42-19-080Z-2ebpcs` | fine-tuning | train + held-out | 0.83 | (no artifact) |
| `…03-50-23-912Z-659bny` | fine-tuned v1, embedding | screen | 0.52 | `emb_finetuned/gf12L_IBD_withinCD_fibromacro_4class_v1.npy` |
| `…03-50-24-758Z-kexaaz` | zero-shot, embedding | screen | 0.52 | `emb_zeroshot/gf-12L-40M-i2048.npy` |
| `…03-58-38-690Z-bfn05x` | fine-tuned v1, embedding | train | 0.34 | `emb_train_finetuned/…_v1.npy` |
| `…03-58-39-544Z-o5nes2` | zero-shot, embedding | train | 0.34 | `emb_train_zeroshot/gf-12L-40M-i2048.npy` |

- All runs succeeded, for a total of 2.55 credits out of a balance of 33 (Montana's Helical account).
- The embedding `.npy` files have no cell ids. Their rows follow the uploaded `.h5ad` order: 30,958 × 512 for the screen and 6,100 × 512 for the train set.
- **To reuse:** pass the fine-tuned model's `name` + `version` as `model` + `model_version` to `triggerEmbedding` / `triggerPerturbation`. Fetch any artifact with `downloadArtifact(artifact_id)`; it is free and the link expires after 15 min.

### 8.3 Does the model see inflammation, not series?

This is the clean test: centroids or a logistic model are fitted on train donors and scored on 21 unseen CD donors (`04_heldout_eval.py`).

| | Fine-tuned (fibro / macro) | Zero-shot (fibro / macro) |
|---|---|---|
| Cell AUC, inflamed vs uninflamed (centred centroids / logistic) | **0.60** / 0.60 | 0.55 / 0.58 |
| Donor-level AUC (best method) | **0.68** / 0.67 | 0.62 / 0.62 |
| Healthy cells nearer the uninflamed centroid | 72% / 85% | 75% / 78% |

- Fine-tuning gives a **modest gain**.
- The within-CD axis places healthy donors on the uninflamed side, so it captures **inflammation, not sample series**: the confound test passes.
- An earlier figure of 0.51 came from a biased leave-one-donor-out test run inside the 21 held-out donors. Use the table above instead.

### 8.4 The in-silico knockout screen

**Candidate rule** (generic, written before scoring), per cell type. Fibroblasts use the `Fibroblasts` DE group. Macrophages use `Macrophages_CD163_hi`, `Macrophages_CD163_lo` and `Macrophages_ITGA4`, plus `Macrophages_all` only for genes also primary-up in a subtype.
1. **DE rule:** up in both contrasts of the same group:
   - CD_inflamed vs Healthy: padj < 0.05, log2FC > 0, replicated;
   - CD_inflamed vs CD_uninflamed: padj < 0.1, log2FC > 0.

   Drop stress genes, any `exclude_reason`, and (fibroblasts only) ambient suspects.
2. **Plus PROGENy:** the genes in the top 50 by |weight| of the JAK-STAT, NFkB or TNFa footprints that are present in the focus data (105 of 107).
3. **Detection:** raw count > 0 in ≥ 10% of the CD_inflamed cells of that cell type.
4. **Cap:** if more than 120 per cell type, keep the 120 strongest by `std_effect`.

**Result:** 219 unique genes, 240 gene × cell-type pairs (120 fibroblast, 120 macrophage).

**Controls:**
- **Positive controls** TNF, JAK1, OSMR, IL23A, IL1B and TNFSF15 were added in both cell types when not already selected. They are flagged and never used to choose settings.
- **Nulls:** 15 random genes, matched to the candidates' detection rates, that are not candidates, not up in any group and not artefacts. They are knocked out in both cell types.

**Cells:** held-out donors only, never seen in fine-tuning. Per cell type:
- reference = 150 CD_uninflamed cells (9 donors);
- control = 100 CD_inflamed cells (12 donors);
- each perturbation = a copy of the 100 control cells with that gene's raw counts set to 0.

An `eval` block of 2,458 unedited cells (held-out CD + 40 random Healthy donors) is used for the confound test.

**Scoring** (`03_score.py`):
1. The axis is the uninflamed centroid minus the inflamed centroid (centroids = the mean of per-donor means).
2. For each edited cell, the shift is (edited − same cell unedited) · axis. Only cells expressing the gene before the edit count.
3. Shifts are averaged per donor, then across donors.
4. `ko_z` = (shift − null mean) / null SD, within cell type. Genes with < 10 expressing cells are flagged low power.
5. Artefact filter: a fixed list (B2M, FTH1, SAT1, ACTB, FTL, TMSB4X, S100A11), or genes expressed in ≥ 85% of control cells with a mean move > 3× the median null move.

| | Fibroblasts | Macrophages |
|---|---|---|
| Rule-selected genes with z > 2 (fine-tuned) | **41 / 118** | 4 / 119 |
| Nulls with z > 2 | 0 / 15 | 0 / 15 |
| Agreement with zero-shot (Spearman) | 0.64 (33 genes z > 2 in both) | 0.24 |
| Positive controls, mean z (reported only) | 2.8 | 0.7 |

- **Top fibroblast genes:** GBP1, C1S, CXCL1, **OSMR (z 6.7)**, IFITM3, HIF1A.
- **For a feature table,** use only (gene, cell type) pairs whose `source` in `screen_genes.csv` is `de` or `progeny`. Positive controls were added because they are known targets, so using them would leak the label.
- Score tables: `reports/helical/ko_scores_finetuned.csv`, `ko_scores_zeroshot.csv`, `ko_scores_best.csv`, `model_agreement.csv`, `model_quality.csv`.

**Still worth running:**
- **scGPT** on the same screen dataset, for a second-model consensus (about 0.65 credits).
- **A larger screen** (more genes, or more cells per gene) with the fine-tuned model, to reduce low-power genes. Build it with `02_build_screen.py`.

## 9. Results and evaluation

The evaluation sets (`out/Ranking/validation/`) are frozen and read only by the report.

### 9.1 Does the system add anything beyond Open Targets?

- **Training-label CV:** out-of-fold AUROC 0.842 on the 93 clinical labels (range 0.805–0.862 over 20 seeds). The pooled AUROC of the seed-averaged out-of-fold `p_logistic` is 0.863. Random = 0.5.
- **Unlabelled KEGG test.** On the 51 KEGG hsa05321 genes that are not clinical labels, against 34,977 other non-label genes:
  - A scores an AUROC of **0.858** (null SD 0.040);
  - H (the Open Targets block alone) scores **0.954**.

Standardised logistic coefficients (`model_coefficients.csv`), most negative and most positive:

| feature | coef_std | group |
|---|---|---|
| pct_ref_Myeloid | -1.110 | q1 |
| state_down_lfc | -0.766 | q1 |
| pct_ref_Enterocyte | -0.689 | q1 |
| pct_ref_Plasma_B_cell | -0.476 | q1 |
| n_down_within_cd | -0.460 | q2 |
| pct_ref_Secretory | -0.351 | q1 |
| ko_screened | 0.365 | q3 |
| de_primary_max | 0.470 | q2 |
| is_receptor | 0.526 | q4 |
| is_ligand | 0.595 | q4 |
| gene_filter_keep | 0.706 | q4 |
| pct_all_focus | 0.746 | q1 |
| pct_ref_B_cell | 0.748 | q1 |
| max_pct_outside | 1.111 | q1 |

**Ablations** (`q5_ablation.csv`):

| feature_set | n_features | auc_mean | auc_std |
|---|---|---|---|
| all | 36 | 0.842 | 0.009 |
| de_only | 10 | 0.718 | 0.007 |
| drop_q1 | 20 | 0.863 | 0.003 |
| drop_q2 | 21 | 0.872 | 0.009 |
| drop_q3 | 34 | 0.843 | 0.006 |
| drop_q4 | 33 | 0.757 | 0.015 |

These are training-label CV results, so read them honestly:
- **Higher than all features (0.842):** drop_q1 (0.863), drop_q2 (0.872), drop_q3 (0.843). A higher AUROC after dropping a question means that question does not help recover clinical labels. It can still order genes, which is what A is used for.
- **Lower:** de_only (0.718), drop_q4 (0.757).

### 9.2 Head-to-head (hits@100 / NDCG@100)

**Set definitions:**
- Phase 3+ = `c_clinical_raw >= 0.8`.
- Genetics-only = `c_genetics >= 0.5` and `c_clinical_raw < 0.45`.
- NDCG uses the same definition as `compare.py`: ideal = min(set size, 100) hits at the top.

| list | overlap sub1 | approved (n=23) hits / NDCG | phase3_plus (n=55) hits / NDCG | genetics_only (n=322) hits / NDCG | kegg (n=66) hits / NDCG |
|---|---|---|---|---|---|
| submission1 | 100 | 17 / 0.732 | 37 / 0.691 | 50 / 0.414 | 18 / 0.240 |
| **anchored** | 90 | 18 / 0.813 | 38 / 0.723 | 50 / 0.410 | 16 / 0.283 |
| free | 78 | 18 / 0.813 | 37 / 0.711 | 51 / 0.418 | 16 / 0.283 |
| reordered | 100 | 17 / 0.792 | 37 / 0.713 | 50 / 0.410 | 18 / 0.303 |

`approved_core` (n=23) gives the same numbers as `approved`.

**Anchored list vs submission 1,** genes gained and lost per evaluation set:
- approved: gained IMPDH1; lost none.
- phase3_plus: gained IMPDH1, NCBP2; lost IL13.
- genetics_only: gained CIITA, EGFR, IRF5, IRF8, PDGFB, SH2B3; lost CUL1, IL27, IL7R, PTPN2, RIPK2, TNFSF11.
- kegg: gained IFNG; lost IL13, IL1B, STAT1.

**Free list vs submission 1:**
- approved: gained IMPDH1; lost none.
- phase3_plus: gained IMPDH1, NCBP2; lost IL13, PDE4C.
- genetics_only: gained BANK1, CARD9, CCR5, CD28, CIITA, EGFR, FOS, GATA3, IRF5, IRF8, JAZF1, PDGFB, RASGRP1, RORC, SATB2, SH2B3, TAGAP, TNFRSF1A; lost CCL2, CD274, CUL1, FUT2, IFIH1, IL18R1, IL27, IL7R, LITAF, PRKCB, PTPN2, PTPRC, RIPK2, SLC22A4, SOCS1, STAT3, TNFSF11.
- kegg: gained GATA3, IFNG, RORC; lost IL13, IL18R1, IL1B, STAT1, STAT3.

The reordered list has the same 100 genes as submission 1; only the order differs.

**Approved IBD targets missing from the anchored and free lists:** ALOX5, MC2R, PPARG, PTGS1, PTGS2. The reordered list also misses IMPDH1.

<details>
<summary>Raw <code>compare.py</code> outputs (anchored, free, reordered)</summary>

```
# anchored
             approved_hits  phase3_plus_hits  genetics_only_hits  kegg_hits  approved_ndcg  phase3_plus_ndcg
v2                    18.0              38.0                50.0       16.0         0.8130            0.7232
submission1           17.0              37.0                50.0       18.0         0.7319            0.6909
Losses of v2 vs the best reference on each recall proxy: {'approved_hits': -1, 'phase3_plus_hits': -1, 'genetics_only_hits': 0} (allowed <= 1)
Approved NDCG v2 0.813 vs best 0.7319 (allowed drop 0.02)
Verdict: SUBMIT v2
overlap: 90/100
only in v2: EGFR, SH2B3, IRF5, IRF8, ALOX5AP, IMPDH1, IFNG, CIITA, PDGFB, NCBP2
only in submission1: PTPN2, IL13, CXCL1, STAT1, IL7R, RIPK2, IL27, TNFSF11, CUL1, IL1B

# free
             approved_hits  phase3_plus_hits  genetics_only_hits  kegg_hits  approved_ndcg  phase3_plus_ndcg
v2                    18.0              37.0                51.0       16.0         0.8130            0.7114
submission1           17.0              37.0                50.0       18.0         0.7319            0.6909
Losses of v2 vs the best reference on each recall proxy: {'approved_hits': -1, 'phase3_plus_hits': 0, 'genetics_only_hits': -1} (allowed <= 1)
Approved NDCG v2 0.813 vs best 0.7319 (allowed drop 0.02)
Verdict: SUBMIT v2
overlap: 78/100
only in v2: EGFR, SH2B3, IRF5, IRF8, ALOX5AP, IMPDH1, IFNG, CIITA, PDGFB, RORC, TAGAP, JAZF1, CARD9, FOS, TNFRSF1A, CCR5, GATA3, BANK1, RASGRP1, SATB2, CD28, NCBP2
only in submission1: PTPN2, IL13, CCL2, CXCL1, STAT1, SOCS1, IL7R, RIPK2, CD274, IL27, PRKCB, SLC22A4, TNFSF11, STAT3, CUL1, IL18R1, FUT2, PTPRC, LITAF, IFIH1, IL1B, PDE4C

# reordered
             approved_hits  phase3_plus_hits  genetics_only_hits  kegg_hits  approved_ndcg  phase3_plus_ndcg
v2                    17.0              37.0                50.0       18.0         0.7924            0.7131
submission1           17.0              37.0                50.0       18.0         0.7319            0.6909
Losses of v2 vs the best reference on each recall proxy: {'approved_hits': 0, 'phase3_plus_hits': 0, 'genetics_only_hits': 0} (allowed <= 1)
Approved NDCG v2 0.7924 vs best 0.7319 (allowed drop 0.02)
Verdict: SUBMIT v2
overlap: 100/100
```

In `compare.py`, a negative "loss" means the v2 list is better than the reference.

</details>

### 9.3 Sensitivity

**Setup:**
- The four H weights (0.9, 0.8, 0.2, 0.2) and the four score constants (0.8, 0.4, 0.3, 0.2) are each multiplied by an independent U(0.5, 1.5) draw (1,000 draws, seed 0); w·e is capped at 1.
- The score is recomputed and the top 100 is taken by score among the `eligible` genes.
- This is simplified: no anchoring, no swap rule, no MMR.
- Check of the recomputation at the unperturbed constants: the maximum |H − table H| and |score − table score| are both 0.

**Results:**
- The unperturbed simplified top 100 shares 87 genes with the anchored list and 97 with the free list.
- Overlap with the anchored list across draws: median 78, 5th percentile 60.
- Overlap with the free list across draws: median 83, 5th percentile 65.
- 32 genes are in the top 100 in ≥ 95% of draws, and all 32 are in the anchored list. Full frequencies: `q7_sensitivity_freq.csv`.

### 9.4 Movement vs an Open Targets-only ranking

**How to read the tables:**
- Ranks are among the `eligible` genes: by H alone (Open Targets / Amass human evidence) vs by the v2 score. Ties share their mean rank.
- Only genes in the top 100 of either ranking are shown.
- `dominant` is the question with the largest positive (promoted) or most negative (demoted) logistic contribution, in logit units.

**Most promoted**

| gene | rank OT-only (H) | rank v2 | moved | H | A | dominant |
|---|---|---|---|---|---|---|
| PTPRC | 140 | 100 | 40 | 0.63 | 1.00 | Q4 +7.70 |
| CD28 | 135 | 96 | 39 | 0.63 | 1.00 | Q4 +7.70 |
| IL1R2 | 130 | 94 | 36 | 0.64 | 0.99 | Q4 +3.97 |
| IL12RB2 | 134 | 99 | 35 | 0.63 | 0.99 | Q4 +3.97 |
| BANK1 | 124 | 91 | 33 | 0.64 | 1.00 | Q1 +4.81 |
| IRF1 | 115 | 86 | 29 | 0.65 | 0.99 | Q2 +5.85 |
| RASGRP1 | 119 | 92 | 27 | 0.65 | 0.98 | Q1 +2.78 |
| TNFRSF1A | 111 | 85 | 26 | 0.66 | 1.00 | Q4 +3.97 |
| TLR4 | 106 | 81 | 25 | 0.66 | 1.00 | Q4 +3.97 |
| TGFB1 | 75 | 52 | 23 | 0.72 | 1.00 | Q4 +7.70 |
| CCR5 | 109 | 87 | 22 | 0.66 | 0.97 | Q4 +3.97 |
| CCL20 | 83 | 63 | 20 | 0.70 | 1.00 | Q4 +4.41 |
| JAZF1 | 102 | 82 | 20 | 0.67 | 0.97 | Q1 +2.89 |
| EGFR | 77 | 58 | 19 | 0.71 | 1.00 | Q4 +7.70 |
| BACH2 | 65 | 47 | 18 | 0.72 | 0.99 | Q1 +4.91 |

**Most demoted**

| gene | rank OT-only (H) | rank v2 | moved | H | A | dominant |
|---|---|---|---|---|---|---|
| PTPN2 | 45 | 340 | -295 | 0.76 | 0.02 | Q2 -1.24 |
| RNF186 | 96 | 380 | -284 | 0.68 | 0.04 | Q4 -0.76 |
| S1PR5 | 15 | 226 | -211 | 0.90 | 0.02 | Q4 -0.76 |
| HSPA1L | 91 | 201 | -110 | 0.68 | 0.57 | Q4 -0.76 |
| ELANE | 57 | 135 | -78 | 0.73 | 0.62 | Q1 -0.03 |
| FUT2 | 62 | 120 | -58 | 0.73 | 0.70 | Q1 -0.34 |
| ICAM1 | 31 | 88 | -57 | 0.81 | 0.62 | Q2 -2.74 |
| CDKAL1 | 95 | 151 | -56 | 0.68 | 0.72 | Q1 -0.87 |
| CCL2 | 89 | 141 | -52 | 0.68 | 0.73 | Q2 -3.51 |
| GALC | 99 | 144 | -45 | 0.67 | 0.74 | Q1 -0.75 |
| PDE4D | 56 | 93 | -37 | 0.73 | 0.76 | Q3 -0.01 |
| NCBP2 | 71 | 103 | -32 | 0.72 | 0.76 | Q3 -0.01 |
| CXCR2 | 22 | 50 | -28 | 0.85 | 0.69 | Q2 -0.42 |
| SYK | 87 | 111 | -24 | 0.69 | 0.82 | Q2 -0.24 |
| PLAU | 74 | 97 | -23 | 0.72 | 0.79 | Q2 -3.52 |

### 9.5 Swaps, exclusions and guards

**The 10 swaps into the anchored list.** Every outgoing gene was among submission 1's 30 lowest v2 scores.

| In | Out | Score in / out | Gain | In: H / A, drug | Out: H / A |
|---|---|---|---|---|---|
| IMPDH1 | CXCL1 | 0.914 / 0.141 | 0.773 | 0.72 / 0.90, mycophenolic acid Phase 3 | 0.16 / 0.03 |
| EGFR | IL13 | 0.939 / 0.571 | 0.368 | 0.71 / 1.00, no drug | 0.32 / 0.94 |
| NCBP2 | STAT1 | 0.859 / 0.543 | 0.316 | 0.72 / 0.76, obefazimod Phase 3 | 0.30 / 0.91 |
| SH2B3 | PTPN2 | 0.933 / 0.619 | 0.314 | 0.72 / 0.96, no drug | 0.76 / 0.02 |
| IRF5 | TNFSF11 | 0.930 / 0.743 | 0.186 | 0.72 / 0.95, no drug | 0.52 / 0.94 |
| IRF8 | IL1B | 0.917 / 0.768 | 0.149 | 0.69 / 0.98, no drug | 0.52 / 1.00 |
| ALOX5AP | IL27 | 0.915 / 0.779 | 0.136 | 0.71 / 0.93, fiboflapon sodium Phase 2 | 0.64 / 0.73 |
| IFNG | RIPK2 | 0.914 / 0.781 | 0.133 | 0.70 / 0.95, fontolizumab Phase 2 | 0.54 / 0.98 |
| CIITA | CUL1 | 0.914 / 0.793 | 0.121 | 0.68 / 1.00, no drug | 0.58 / 0.91 |
| PDGFB | IL7R | 0.910 / 0.802 | 0.108 | 0.68 / 1.00, no drug | 0.56 / 0.99 |

**Exclusions and guards:**
- `exclusions.csv` has 7 rows: 6 `fails_corroboration` and 1 `not_expressed`.
- Of the 39 genes with clinical ≥ 0.8:
  - 1 is outside the anchored top 100 (MC2R: not eligible, not expressed);
  - 2 are outside the free top 100 (MC2R, and PDE4C: not eligible, not expressed).
- 1 anchored gene is not `eligible`: PDE4C (not expressed). The anchoring rule kept it from submission 1.
- 0 anchored genes have H < 0.5, i.e. no gene is carried by atlas/model evidence alone.

### 9.6 Q6 coverage

**Theme counts.** A gene counts for a theme if it belongs to any GO BP 2023 term whose name matches the theme's regular expression (`THEMES` in `src/ranking_v2/30_select.py`). This is a regex over term names, not a curated assignment.

| theme | anchored | free |
|---|---|---|
| Autophagy | 6 | 5 |
| Epithelial barrier | 7 | 8 |
| Fibrosis / ECM | 5 | 6 |
| IL-10 / regulation | 17 | 17 |
| IL-23 / Th17 / T-cell | 25 | 26 |
| Innate / microbial sensing | 16 | 15 |
| JAK-STAT / cytokine | 33 | 29 |
| Leukocyte trafficking | 19 | 19 |
| TNF / NF-kB | 29 | 25 |

No theme has fewer than 3 genes in either list.

**GO BP enrichment, anchored top 100 (top 15).**
- Test: offline hypergeometric against 25,848 expressed genes, with BH-FDR.
- Terms: 5,235 GO BP 2023 terms with 5–500 background genes.
- At most 8 genes are shown per term.

| term | n_genes | background | p | FDR | genes |
|---|---|---|---|---|---|
| Positive Regulation Of Cytokine Production (GO:0001819) | 32 | 299 | 1.4e-37 | 7.3e-34 | CD274;CD40;CD6;CD80;CD86;ELANE;IFIH1;IFNG |
| Cytokine-Mediated Signaling Pathway (GO:0019221) | 24 | 232 | 9.7e-28 | 2.5e-24 | CCL11;CCL2;CCL20;CSF2RA;CSF2RB;CXCR2;GPR35;IL12A |
| Cellular Response To Cytokine Stimulus (GO:0071345) | 23 | 276 | 2.1e-24 | 3.7e-21 | CCL11;CCL2;CCL20;CD40;CSF2RA;CSF2RB;IL12B;IL23R |
| Positive Regulation Of Lymphocyte Proliferation (GO:0050671) | 15 | 72 | 2.1e-22 | 2.7e-19 | CD274;CD3E;CD40;CD6;CD80;CD86;IL12A;IL12B |
| Regulation Of Inflammatory Response (GO:0050727) | 19 | 224 | 2.2e-20 | 2.3e-17 | ELANE;IFNG;IL10;IL10RA;IL12B;IL21;IL23A;JAK2 |
| Positive Regulation Of Type II Interferon Production (GO:0032729) | 13 | 57 | 4.1e-20 | 3.6e-17 | IL12A;IL12B;IL18R1;IL21;IL23A;IL23R;JAK2;PDE4B |
| Regulation Of Interleukin-17 Production (GO:0032660) | 11 | 31 | 1.3e-19 | 8.7e-17 | IFNG;IL12A;IL12B;IL21;IL23A;IL23R;JAK2;NOD2 |
| Negative Regulation Of Cytokine Production (GO:0001818) | 17 | 169 | 1.3e-19 | 8.7e-17 | ADCY7;CD274;ELANE;IFNG;IL10;IL12A;IL12B;IL23A |
| Regulation Of Type II Interferon Production (GO:0032649) | 14 | 85 | 2.0e-19 | 1.2e-16 | CD274;IL12A;IL12B;IL18R1;IL21;IL23A;IL23R;JAK2 |
| Response To Lipopolysaccharide (GO:0032496) | 16 | 151 | 7.2e-19 | 3.8e-16 | ADAM17;CCL2;CD274;CD6;CD80;CD86;IL10;IL12A |
| Regulation Of T Cell Proliferation (GO:0042129) | 13 | 74 | 1.7e-18 | 7.9e-16 | CD274;CD3E;CD6;CD80;CD86;IL10;IL12B;IL21 |
| Positive Regulation Of T Cell Activation (GO:0050870) | 14 | 101 | 2.5e-18 | 1.1e-15 | CCL2;CD274;CD3E;CD6;CD80;CD86;IL12B;IL21 |
| Positive Regulation Of T Cell Proliferation (GO:0042102) | 12 | 62 | 1.0e-17 | 4.2e-15 | CD274;CD3E;CD6;CD80;CD86;IL12B;IL21;IL23A |
| Cellular Response To Lipopolysaccharide (GO:0071222) | 14 | 117 | 2.2e-17 | 8.1e-15 | CCL2;CD274;CD6;CD80;CD86;IL10;NFKB1;NOD2 |
| Regulation Of Tumor Necrosis Factor Production (GO:0032680) | 14 | 120 | 3.1e-17 | 1.1e-14 | IFIH1;IFNG;IL10;IL12B;IL23A;JAK2;NOD2;PTPN22 |

<details>
<summary>GO BP enrichment, free top 100 (top 15)</summary>

Same test, against 25,847 expressed genes.

| term | n_genes | background | p | FDR | genes |
|---|---|---|---|---|---|
| Positive Regulation Of Cytokine Production (GO:0001819) | 31 | 299 | 6.1e-36 | 3.2e-32 | CARD9;CD28;CD40;CD6;CD80;CD86;ELANE;GATA3 |
| Cytokine-Mediated Signaling Pathway (GO:0019221) | 21 | 232 | 4.5e-23 | 1.1e-19 | CCL11;CCL20;CSF2RA;CSF2RB;CXCR2;GPR35;IL12A;IL12B |
| Cellular Response To Cytokine Stimulus (GO:0071345) | 22 | 276 | 6.3e-23 | 1.1e-19 | CCL11;CCL20;CD40;CSF2RA;CSF2RB;GATA3;IL12B;IL23R |
| Regulation Of Inflammatory Response (GO:0050727) | 20 | 224 | 7.0e-22 | 9.2e-19 | ELANE;GATA3;IFNG;IL10;IL10RA;IL12B;IL21;IL23A |
| Positive Regulation Of Lymphocyte Proliferation (GO:0050671) | 14 | 72 | 1.6e-20 | 1.7e-17 | CD28;CD3E;CD40;CD6;CD80;CD86;IL12A;IL12B |
| Positive Regulation Of Type II Interferon Production (GO:0032729) | 13 | 57 | 4.1e-20 | 3.6e-17 | IL12A;IL12B;IL21;IL23A;IL23R;JAK2;PDE4B;PDE4D |
| Regulation Of Interleukin-17 Production (GO:0032660) | 11 | 31 | 1.3e-19 | 9.8e-17 | IFNG;IL12A;IL12B;IL21;IL23A;IL23R;JAK2;NOD2 |
| Regulation Of Type II Interferon Production (GO:0032649) | 13 | 85 | 1.1e-17 | 6.6e-15 | IL12A;IL12B;IL21;IL23A;IL23R;JAK2;PDE4B;PDE4D |
| Inflammatory Response (GO:0006954) | 17 | 219 | 1.1e-17 | 6.6e-15 | CCL11;CCL20;CCR5;CD40;CIITA;CXCR2;FOS;GATA3 |
| Response To Lipopolysaccharide (GO:0032496) | 15 | 151 | 2.6e-17 | 1.3e-14 | ADAM17;CCR5;CD6;CD80;CD86;IL10;IL12A;IL23R |
| Positive Regulation Of Peptidyl-Tyrosine Phosphorylation (GO:0050731) | 14 | 119 | 2.8e-17 | 1.3e-14 | BANK1;CD40;CD80;IFNG;IL12A;IL12B;IL21;IL23A |
| Regulation Of T Cell Proliferation (GO:0042129) | 12 | 74 | 1.0e-16 | 4.5e-14 | CD28;CD3E;CD6;CD80;CD86;IL10;IL12B;IL21 |
| Positive Regulation Of T Cell Activation (GO:0050870) | 13 | 101 | 1.2e-16 | 4.8e-14 | CD28;CD3E;CD6;CD80;CD86;GATA3;IL12B;IL21 |
| Negative Regulation Of Cytokine Production (GO:0001818) | 15 | 169 | 1.4e-16 | 5.3e-14 | ADCY7;ELANE;IFNG;IL10;IL12A;IL12B;IL23A;IL23R |
| Regulation Of Tyrosine Phosphorylation Of STAT Protein (GO:0042509) | 11 | 57 | 2.6e-16 | 9.2e-14 | CD40;IFNG;IL12A;IL12B;IL21;IL23A;IL23R;JAK2 |

</details>

## 10. Example target: OSMR (runner-up NFKBIA)

This is the answer to "example target".

**Selection rule (automatic, fixed).** Take the highest-ranked anchored gene that:
- has clinical < 0.5 (i.e. not already approved);
- passes Q1;
- is up in both contrasts (Q2);
- has knockout z > 2 (Q3; z = 0 means not screened or low power);
- passes Q4.

Two genes meet the rule, in anchored order: OSMR, then NFKBIA.

### OSMR, the automatic pick

**Summary.**
- Rank 29 in the anchored list (rank 5 in submission 1); v2 score 0.998.
- Human evidence H = 0.79: clinical 0.45 (vixarelimab, Phase 2), genetics 0.73, animal 0.00, literature 0.74.
- Atlas/model block A = 0.97 (cross-fitted, clinical excluded).

**The story in one sentence.** Macrophages make the ligand OSM, and inflammatory fibroblasts carry its receptor OSMR. This axis links the two focus cell types, and an antibody that blocks it is already in the clinic.

**Q1, where [pass].**
- OSMR has its highest detection in Mesenchymal cells (42.2%).
- It marks the disease-enriched state F2 (inflammatory VCAM1+ NNMT+ CCL2+ fibroblasts): log2FC 1.89, in 82% of its cells vs 37% of other cells.

**Q2, what [pass].** Donor pseudobulk DE:
- inflamed vs healthy, fibroblasts: log2FC 0.96 (padj 1.0e-13, replicated);
- inflamed vs uninflamed within Crohn's, fibroblasts: log2FC 0.65 (padj 6.6e-03).

It is up in both contrasts. Its ligand–receptor score is 0.55 as a receptor and 0.00 as a ligand.

**Q3, drives [pass].**
- In the within-CD fine-tuned Geneformer screen, the in-silico knockout gives z = 6.74: rank 4 of 215 screened genes (percentile 0.986). Deleting OSMR in fibroblasts moves inflamed cells toward the uninflamed state.
- Open Targets genetics is 0.73.

**Q4, targetable and safe [pass].**
- OSMR is a cell-surface receptor, clinical score 0.45.
- The antibody vixarelimab is in a Phase 2 trial.
- Tractability proxy: has a drug.

**Q5, contributions** to the cross-fitted logistic score (logit units): Q1 +1.52, Q2 +2.21, Q3 −1.61, Q4 +3.97. The largest is Q4.
- The model learned weights for the knockout features: `ko_screened` +0.365 and `ko_pct` −0.288.
- So the knockout lowers A here. It is reported as evidence; it does not push the gene up.

**Q6, Q7.** Q6 themes (GO regex): JAK-STAT / cytokine. OSMR is in no Q7 evaluation set. Any mechanism beyond these numbers is [unverified].

**Supporting evidence:**
- **Our knockouts.** OSMR deleted in fibroblasts (56 cells, 11 donors) gives z 6.74 with the fine-tuned model (`reports/helical/ko_scores_finetuned.csv`) and z 6.52 zero-shot (`ko_scores_zeroshot.csv`). The result does not depend on fine-tuning.
- **J's earlier Geneformer knockout screen.** OSMR was among its candidates (`candidates.csv`) but is not in its top 100 (`top 100s/model_top100.csv`).
- **The ligand OSM, inflamed vs healthy.** Macrophages_all log2FC 3.13 (×8.8; padj 1.2e-07, replicated); Macrophages_ITGA4 log2FC 1.86 (padj 1.5e-02, replicated).
- **OSMR in every DE table, inflamed vs healthy.** Fibroblasts log2FC 0.96 (×1.9; padj 1.0e-13, replicated); Macrophages_all log2FC −0.18 (padj 6.2e-01, not replicated). The receptor is up only in fibroblasts.

**Why the earlier screen missed it [unverified].** The ligand OSM comes from another cell, the macrophage, so OSMR matters through a macrophage-to-fibroblast axis. Our screen deletes OSMR inside fibroblasts, with a Geneformer fine-tuned on the within-Crohn's inflamed vs uninflamed axis, and recovers it.

**Clinical hook (cited in the rationale).** High mucosal OSM predicts anti-TNF failure (West et al., *Nat Med* 2017).

### NFKBIA, the runner-up

**Summary.**
- Rank 38 in the anchored list (rank 54 in submission 1); v2 score 0.976.
- Human evidence H = 0.76: clinical 0.00, genetics 0.88, animal 0.27, literature 0.83.
- A = 0.97.

**Q1, where [pass].**
- NFKBIA has its highest detection in the focus cells (88.9%).
- It marks the F2 state: log2FC 2.25, in 88% of its cells vs 44% of other cells.

**Q2, what [pass].** It is up in both contrasts.
- Inflamed vs healthy: fibroblasts log2FC 0.94 (padj 1.8e-08, replicated); Macrophages_all log2FC 0.60 (padj 6.4e-05, replicated).
- Within Crohn's: fibroblasts log2FC 0.72 (padj 2.5e-02); Macrophages_all log2FC 0.85 (padj 6.7e-04).

**Q3, drives [pass].** Knockout z = 2.84 (rank 29 of 215, percentile 0.870); genetics 0.88.

**Q4 [pass].** No drug, and no tractability data.

**Q5, contributions:** Q1 +0.18, Q2 +3.92, Q3 −0.87, Q4 +0.68. The largest is Q2.

**Q6, Q7.** Themes: TNF / NF-kB and JAK-STAT / cytokine. Evaluation sets: genetics_only.

## 11. The submitted rationale, verbatim

From `reports/pipeline_7q/rationale.md` (445 words).

> **Approach.** One generic pipeline asks seven questions of every gene. Only the atlas and disease IDs are IBD-specific; no IBD gene or drug list is coded. Known targets serve only as cross-fitted labels or evaluation, never for tuning.
>
> **Q1 Where?** Healthy vs Crohn's mirrors sample series (Cramér's V 0.94) and donors vary ~14× more than condition, so every result is also tested within Crohn's (inflamed vs uninflamed). A rule (donor-level share up in both contrasts) selects five states: F2, F3, F12 inflammatory fibroblasts; M6 monocyte-derived, M13 neutrophil-like.
>
> **Q2 What changes?** Donor-level pseudobulk DESeq2, signed, both contrasts, both cohorts; CollecTRI/PROGENy regulators; ligand–receptor pairs. Stress, ambient and cell-mix genes get no credit.
>
> **Q3 What drives it?** Helical Geneformer fine-tuned on within-Crohn's labels, so the confound cannot leak: donor AUC 0.68 on 21 unseen donors (zero-shot 0.62), healthy donors on the uninflamed side. In-silico knockout of 219 rule-selected genes: in fibroblasts 41/118 shift inflamed cells toward uninflamed (z > 2) vs 0/15 matched nulls.
>
> **Q4 Targetable, safe?** Clinical credit counts only for drugs in ATC classes of approved IBD drugs: 81 co-medication links (caffeine, laxatives, PPIs, NSAIDs) drop without a list. Complex-level mechanisms get half credit (thalidomide→CUL4A); artefacts get none. One hand-coded flag remains: IL-17 blockade worsened Crohn's.
>
> **Q5 How to rank?** H = human evidence (clinical 0.9, genetics 0.8, animal and literature 0.2). A = target-likeness from a cross-fitted logistic model on 93 clinical genes, from atlas and model features only: out-of-fold AUROC 0.84 (DE alone 0.72). Score = H·(0.8 + 0.4A) + 0.3·A·(1 − H): data reorders by ±20% but cannot evict strong human evidence. Ten capped swaps from submission 1 added Phase 3 targets IMPDH1, NCBP2 and high-A genetic hits (SH2B3, IRF5…), removing CXCL1 (no human evidence) and PTPN2 (A 0.02).
>
> **Q6 Complete?** Every IBD theme has ≥ 5 genes (barrier 7, autophagy 6, fibrosis 5).
>
> **Q7 Shown?** Versus submission 1: approved 18 vs 17, Phase 3+ 38 vs 37, genetics-only 50 vs 50, KEGG 16 vs 18, approved NDCG 0.81 vs 0.73. Perturbing all eight constants ±50% keeps a median 83 of the unconstrained top 100. Knockout strength gets a small negative weight in A.
>
> **Example target: OSMR (rank 29), picked by a fixed rule** (best non-approved gene passing Q1–Q4).
> - **Q1:** marks inflammatory F2 fibroblasts (82% of cells vs 37% elsewhere).
> - **Q2:** up in inflamed fibroblasts (log2FC 0.96, padj 1e-13, also within Crohn's) while its ligand OSM rises in macrophages (log2FC 3.1): a macrophage→fibroblast axis linking both focus cell types.
> - **Q3:** knockout moves inflamed fibroblasts toward uninflamed (z 6.7, 4th of 215; zero-shot 6.5); genetics 0.73.
> - **Q4:** cell-surface receptor; the antibody vixarelimab is in a Phase 2 IBD trial.
> - **Why:** high mucosal OSM predicts anti-TNF failure (West et al., Nat Med 2017).

## 12. Limits, and what was not built

**Limits:**
- **A alone is weaker than Open Targets.** On the same KEGG test, H scores 0.954 and A 0.858. Most of A's weight is on expression breadth, compartment and receptor/ligand status.
- **The knockout gets a small negative weight in A:** `ko_pct` −0.288, `ko_screened` +0.365. Only 215 genes have a usable knockout score.
- **Two question groups hurt label recovery.** Dropping the Q1 or Q2 features raises the training AUROC (0.863 and 0.872, against 0.842). They still reorder genes, but they do not help recover labels.
- **No gene enters without human evidence.** All 100 anchored genes have H ≥ 0.5, so the list has no data-only novel genes.
- **The atlas has no ulcerative colitis.** It covers Crohn's terminal ileum only, so "IBD" here is Crohn's-driven.

**Planned but not built today:**
- LIANA;
- the `config.yaml` refactor (constants are at the top of each script);
- `chip_version` in the DESeq2 design;
- DE in non-focus compartments;
- a new knockout screen and the scGPT second-model consensus;
- a generic stop-reason rule (so IL-17 stays hand-coded);
- real tractability data;
- LightGBM and SHAP (skipped by design: LightGBM overfit the 93 labels).

## 13. Changelog: choices made during the run

From `out/pipeline/CHANGELOG.md`. Script: `src/pipeline/run_7q.py` (constants at the top, no config.yaml).

- **The Q5 features hold no Open Targets fields.** X is the 36 atlas/model columns of `out/RankingV2/features.csv`; clinical, genetics, animal and literature evidence are left out.
  - Why: the spec splits `H` (what Open Targets says) from `A` (what our data and models add), so `A` must not re-learn `H`.
  - Labels: `c_clinical >= 0.45` after the ATC class rule and the complex rule, as in `20_score.py`.
- **`ko_z` was replaced by `ko_pct`,** the percentile of `ko_z` among `ko_screened == 1` genes (0 if not screened), as the Q5 spec requires.
  - Why: as a raw z, the sparse knockout feature crushed strongly screened genes.
  - The fitted coefficient of `ko_pct` is still negative (`ko_screened` positive), so the knockout lowers `A` slightly among screened genes. This is reported in the per-question contributions and not corrected.
- **LightGBM and SHAP were skipped.** The spec says logistic only, and LightGBM overfit the ~93 positives on training-label CV the night before. Per-question contributions = full-data logistic coefficient × standardised feature, summed per group.
- **No tractability column exists** in our inputs. Q4 uses "has any drug at any stage" (`c_clinical_raw > 0`) as a proxy, and says so in `reason_q4`.
- **The anchored list got an approved guarantee.** Incoming candidates with `c_clinical >= 0.8` are tried before the others (then by score), so the 10-swap cap cannot leave an eligible approved or Phase 3 gene out.
  - Why: the first run, ordered by score only, left NCBP2 (eligible, `c_clinical` 0.8) outside the anchored top 100. That breaks the spec's "0 approved targets below rank 100" rule.
  - Otherwise the swap rule follows the spec: outgoing among submission 1's 30 lowest v2 scores, never `c_clinical >= 0.8`; gain > 0.05; at most 10.
- **The Q1–Q4 gene scores (`q<k>_score`) are descriptive** and do not enter the final score; only `H` and `A` do.
- **The optional scGPT step was skipped,** because the Helical MCP was not authenticated in that session.

## 14. Reproduce

From the repo root, with `.venv` active:

```
python src/pipeline/run_7q.py                 # Q1-Q5 tables, scores, three lists (~2 min, CPU)
python src/pipeline/report_7q.py              # Q6-Q7 report, cards, example target
python src/pipeline/export_for_mixing.py      # slim all-gene table for mixing
python src/ranking_v2/compare.py --submitted Submission_1_actually_submited.csv --v2 submissions/submission_v2_anchored.csv
```

These need the git-ignored inputs on Montana's PC: `out/RankingV2/`, `out/Ranking/`, `out/DataAnalysis/` and `results/prior_evidence/v2/`.

## Appendix A. The anchored top 100

This is the content of `submissions/submission_v2_anchored.csv` (git-ignored), with the main evidence per gene. Sub. 1 = rank in submission 1 ("new" = one of the 10 swaps). Clinical uses the drug with the best stage after the class rule. KO z is the fine-tuned knockout z (0 = not screened or low power). Q1–Q4: ✓ = passes the question.

| Rank | Gene | Sub. 1 | Score | H | A | Clinical (drug, stage) | Genetics | KO z | Q1 | Q2 | Q3 | Q4 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | **IL12B** | 13 | 1.178 | 0.98 | 0.99 | Ustekinumab (approved) | 0.96 | 0.00 | · | · | ✓ | ✓ |
| 2 | **ITGA4** | 6 | 1.176 | 0.97 | 1.00 | Vedolizumab (approved) | 0.91 | 0.00 | · | ✓ | ✓ | ✓ |
| 3 | **TNF** | 4 | 1.137 | 0.93 | 1.00 | Infliximab (approved) | 0.00 | 0.00 | · | · | · | ✓ |
| 4 | **IL23A** | 7 | 1.132 | 0.93 | 0.98 | Ustekinumab (approved) | 0.00 | 0.00 | · | · | · | ✓ |
| 5 | **ITGB7** | 19 | 1.116 | 0.92 | 0.96 | Vedolizumab (approved) | 0.00 | 0.00 | · | ✓ | · | ✓ |
| 6 | **S1PR1** | 26 | 1.114 | 0.91 | 0.99 | Etrasimod (approved) | 0.00 | 0.00 | · | · | · | ✓ |
| 7 | **JAK3** | 2 | 1.114 | 0.92 | 0.97 | Tofacitinib (approved) | 0.00 | 0.22 | · | ✓ | · | ✓ |
| 8 | **ITGB1** | 29 | 1.112 | 0.91 | 0.99 | Natalizumab (approved) | 0.00 | 0.00 | · | ✓ | · | ✓ |
| 9 | **MMP9** | 12 | 1.104 | 0.90 | 1.00 | Andecaliximab (Phase 3) | 0.67 | 0.00 | · | · | ✓ | ✓ |
| 10 | **TYK2** | 3 | 1.101 | 0.98 | 0.80 | Tofacitinib (approved) | 0.92 | 0.00 | · | · | ✓ | ✓ |
| 11 | **NR3C1** | 22 | 1.100 | 0.92 | 0.93 | Prednisolone (approved) | 0.05 | 0.00 | · | ✓ | · | ✓ |
| 12 | **IL12A** | 30 | 1.090 | 0.90 | 0.94 | Ustekinumab (approved) | 0.00 | 0.00 | · | · | · | ✓ |
| 13 | **JAK2** | 1 | 1.076 | 0.98 | 0.74 | Tofacitinib (approved) | 0.90 | -0.82 | ✓ | ✓ | ✓ | ✓ |
| 14 | **JAK1** | 14 | 1.074 | 0.91 | 0.90 | Tofacitinib (approved) | 0.00 | 0.00 | · | · | · | ✓ |
| 15 | **IL2RA** | 8 | 1.066 | 0.85 | 0.99 | Aldesleukin (Phase 2) | 0.84 | 0.76 | · | ✓ | ✓ | ✓ |
| 16 | **S1PR4** | 15 | 1.064 | 0.90 | 0.87 | Etrasimod (approved) | 0.00 | 0.00 | · | · | · | ✓ |
| 17 | **CSF2RB** | 9 | 1.050 | 0.89 | 0.87 | Sargramostim (Phase 3) | 0.67 | 0.00 | · | ✓ | ✓ | ✓ |
| 18 | **PTGER4** | 28 | 1.037 | 0.83 | 0.98 | Rivenprost (Phase 2) | 0.85 | 0.00 | · | ✓ | ✓ | ✓ |
| 19 | **MAP3K8** | 11 | 1.034 | 0.86 | 0.90 | Tilpisertib (Phase 2) | 0.87 | 0.00 | · | · | ✓ | ✓ |
| 20 | **PPAT** | 33 | 1.034 | 0.90 | 0.80 | Azathioprine (approved) | 0.00 | 0.00 | · | · | · | ✓ |
| 21 | **DHFR** | 35 | 1.033 | 0.90 | 0.80 | Methotrexate (approved) | 0.00 | 0.00 | · | · | · | ✓ |
| 22 | **IL10RA** | 23 | 1.031 | 0.82 | 0.99 | – | 0.90 | 0.00 | · | ✓ | ✓ | ✓ |
| 23 | **RIPK1** | 27 | 1.027 | 0.82 | 0.98 | Gsk2982772 (Phase 2) | 0.80 | 0.00 | · | · | ✓ | ✓ |
| 24 | **IFNGR2** | 50 | 1.022 | 0.80 | 1.00 | Interferon Gamma-1B (Phase 2) | 0.83 | 0.00 | · | · | ✓ | ✓ |
| 25 | **IL23R** | 39 | 1.016 | 0.80 | 0.98 | – | 0.95 | 0.00 | · | · | ✓ | ✓ |
| 26 | **IL10** | 17 | 1.013 | 0.82 | 0.92 | – | 0.92 | 0.00 | · | ✓ | ✓ | ✓ |
| 27 | **NOD2** | 21 | 1.011 | 0.84 | 0.89 | – | 0.97 | 0.00 | · | · | ✓ | ✓ |
| 28 | **TNFSF15** | 38 | 1.008 | 0.79 | 0.99 | – | 0.93 | 0.00 | · | · | ✓ | ✓ |
| 29 | **OSMR** | 5 | 0.998 | 0.79 | 0.97 | Vixarelimab (Phase 2) | 0.73 | 6.74 | ✓ | ✓ | ✓ | ✓ |
| 30 | **SMAD3** | 41 | 0.998 | 0.78 | 0.98 | – | 0.89 | 0.00 | · | ✓ | ✓ | ✓ |
| 31 | **PDE4A** | 44 | 0.996 | 0.81 | 0.90 | Tetomilast (Phase 3) | 0.27 | 0.00 | · | · | · | ✓ |
| 32 | **CD40** | 20 | 0.996 | 0.78 | 1.00 | – | 0.90 | 0.00 | · | ✓ | ✓ | ✓ |
| 33 | **TLR9** | 43 | 0.994 | 0.82 | 0.89 | Cobitolimod (Phase 3) | 0.09 | 0.00 | · | · | · | ✓ |
| 34 | **FCGR2A** | 16 | 0.987 | 0.77 | 0.98 | – | 0.89 | 1.11 | · | ✓ | ✓ | ✓ |
| 35 | **CXCR1** | 58 | 0.984 | 0.77 | 0.98 | Navarixin (Phase 2) | 0.66 | 0.00 | · | ✓ | ✓ | ✓ |
| 36 | **MST1** | 60 | 0.979 | 0.77 | 0.98 | – | 0.85 | 0.00 | · | · | ✓ | ✓ |
| 37 | **CD86** | 42 | 0.978 | 0.75 | 1.00 | Abatacept (Phase 3) | 0.00 | 0.00 | · | ✓ | · | ✓ |
| 38 | **NFKBIA** | 54 | 0.977 | 0.76 | 0.97 | – | 0.88 | 2.84 | ✓ | ✓ | ✓ | ✓ |
| 39 | **CD80** | 24 | 0.976 | 0.77 | 0.97 | Abatacept (Phase 3) | 0.00 | 0.00 | · | ✓ | · | ✓ |
| 40 | **IL21** | 55 | 0.974 | 0.77 | 0.94 | Nnc0114-0006 (Phase 2) | 0.63 | 0.00 | · | · | ✓ | ✓ |
| 41 | **ADAM17** | 76 | 0.969 | 0.75 | 0.98 | – | 0.84 | 0.00 | · | · | ✓ | ✓ |
| 42 | **NFKB1** | 36 | 0.969 | 0.75 | 0.98 | – | 0.81 | 0.00 | · | ✓ | ✓ | ✓ |
| 43 | **MADCAM1** | 77 | 0.968 | 0.75 | 0.98 | Ontamalimab (Phase 3) | 0.00 | 0.00 | · | · | · | ✓ |
| 44 | **CCR9** | 67 | 0.967 | 0.76 | 0.96 | Vercirnon (Phase 3) | 0.00 | 0.00 | · | · | · | ✓ |
| 45 | **SMAD7** | 25 | 0.964 | 0.84 | 0.75 | Mongersen Sodium (Phase 3) | 0.40 | 0.00 | · | · | · | ✓ |
| 46 | **NKX2-3** | 69 | 0.948 | 0.76 | 0.91 | – | 0.85 | 0.00 | · | · | ✓ | ✓ |
| 47 | **BACH2** | 97 | 0.948 | 0.72 | 0.99 | – | 0.88 | 0.00 | · | ✓ | ✓ | ✓ |
| 48 | **CSF2RA** | 98 | 0.947 | 0.72 | 0.99 | Sargramostim (Phase 3) | 0.00 | 0.00 | · | · | · | ✓ |
| 49 | **GPR35** | 37 | 0.946 | 0.81 | 0.79 | – | 0.94 | 0.00 | · | · | ✓ | ✓ |
| 50 | **CXCR2** | 40 | 0.945 | 0.85 | 0.69 | Navarixin (Phase 2) | 0.87 | 0.00 | ✓ | ✓ | ✓ | ✓ |
| 51 | **NR5A2** | 73 | 0.945 | 0.75 | 0.91 | – | 0.84 | 0.00 | · | ✓ | ✓ | ✓ |
| 52 | **TGFB1** | 64 | 0.944 | 0.72 | 1.00 | – | 0.74 | 0.00 | · | ✓ | ✓ | ✓ |
| 53 | **CD6** | 84 | 0.943 | 0.73 | 0.96 | – | 0.86 | 0.00 | · | · | ✓ | ✓ |
| 54 | **ADCY7** | 100 | 0.943 | 0.72 | 0.98 | – | 0.89 | 0.00 | · | · | ✓ | ✓ |
| 55 | **IL10RB** | 72 | 0.941 | 0.72 | 0.98 | – | 0.80 | 0.00 | · | ✓ | ✓ | ✓ |
| 56 | **PDE4B** | 10 | 0.941 | 0.75 | 0.90 | Tetomilast (Phase 3) | 0.06 | 0.29 | ✓ | ✓ | · | ✓ |
| 57 | **LACC1** | 81 | 0.940 | 0.73 | 0.95 | – | 0.85 | 0.00 | · | · | ✓ | ✓ |
| 58 | **EGFR** | new | 0.939 | 0.71 | 1.00 | – | 0.79 | 0.00 | · | ✓ | ✓ | ✓ |
| 59 | **SH2B3** | new | 0.933 | 0.72 | 0.96 | – | 0.89 | 0.00 | · | · | ✓ | ✓ |
| 60 | **IRF5** | new | 0.930 | 0.72 | 0.95 | – | 0.87 | 0.00 | · | ✓ | ✓ | ✓ |
| 61 | **IMPDH2** | 85 | 0.929 | 0.73 | 0.93 | Mycophenolic Acid (Phase 3) | 0.00 | 0.00 | · | · | · | ✓ |
| 62 | **CD3E** | 86 | 0.929 | 0.73 | 0.93 | Visilizumab (Phase 3) | 0.00 | 0.00 | · | · | · | ✓ |
| 63 | **CCL20** | 74 | 0.925 | 0.70 | 1.00 | – | 0.78 | 0.00 | · | · | ✓ | ✓ |
| 64 | **GPR65** | 46 | 0.925 | 0.72 | 0.94 | – | 0.82 | 0.00 | · | ✓ | ✓ | ✓ |
| 65 | **RUNX3** | 63 | 0.923 | 0.70 | 0.98 | – | 0.78 | 0.00 | · | ✓ | ✓ | ✓ |
| 66 | **PTPN22** | 68 | 0.922 | 0.75 | 0.87 | – | 0.88 | 0.00 | · | ✓ | ✓ | ✓ |
| 67 | **CCL11** | 75 | 0.921 | 0.70 | 0.97 | Bertilimumab (Phase 2) | 0.50 | 0.00 | · | · | · | ✓ |
| 68 | **FOSL2** | 71 | 0.919 | 0.70 | 0.96 | – | 0.88 | 0.00 | · | ✓ | ✓ | ✓ |
| 69 | **IRF8** | new | 0.917 | 0.69 | 0.98 | – | 0.84 | 0.00 | · | ✓ | ✓ | ✓ |
| 70 | **ALOX5AP** | new | 0.914 | 0.71 | 0.93 | Fiboflapon Sodium (Phase 2) | 0.64 | 0.00 | · | · | ✓ | ✓ |
| 71 | **IMPDH1** | new | 0.914 | 0.72 | 0.90 | Mycophenolic Acid (Phase 3) | 0.00 | 0.00 | · | · | · | ✓ |
| 72 | **IFNG** | new | 0.914 | 0.70 | 0.95 | Fontolizumab (Phase 2) | 0.47 | 0.00 | · | · | · | ✓ |
| 73 | **CIITA** | new | 0.914 | 0.68 | 1.00 | – | 0.80 | 0.00 | · | ✓ | ✓ | ✓ |
| 74 | **FKBP1A** | 53 | 0.911 | 0.74 | 0.84 | Tacrolimus Anhydrous (Phase 3) | 0.00 | 0.00 | · | ✓ | · | ✓ |
| 75 | **DLD** | 94 | 0.911 | 0.72 | 0.89 | – | 0.88 | 0.00 | · | · | ✓ | ✓ |
| 76 | **PDGFB** | new | 0.910 | 0.68 | 1.00 | – | 0.83 | 0.00 | · | · | ✓ | ✓ |
| 77 | **PRDM1** | 48 | 0.908 | 0.68 | 0.99 | – | 0.79 | 1.38 | · | ✓ | ✓ | ✓ |
| 78 | **NCBP1** | 89 | 0.899 | 0.73 | 0.85 | Obefazimod (Phase 3) | 0.00 | 0.00 | · | · | · | ✓ |
| 79 | **TLR4** | 93 | 0.892 | 0.66 | 1.00 | – | 0.72 | 0.00 | · | ✓ | ✓ | ✓ |
| 80 | **IRF1** | 61 | 0.885 | 0.65 | 0.99 | – | 0.73 | 0.00 | · | ✓ | ✓ | ✓ |
| 81 | **ICAM1** | 18 | 0.882 | 0.81 | 0.62 | Alicaforsen (Phase 3) | 0.08 | 1.82 | · | ✓ | · | ✓ |
| 82 | **TNFAIP3** | 51 | 0.877 | 0.67 | 0.94 | – | 0.69 | 2.72 | · | ✓ | ✓ | ✓ |
| 83 | **PDE4D** | 79 | 0.871 | 0.73 | 0.76 | Tetomilast (Phase 3) | 0.04 | 0.00 | · | · | · | ✓ |
| 84 | **IL1R2** | 99 | 0.871 | 0.64 | 0.99 | – | 0.72 | 0.00 | · | ✓ | ✓ | ✓ |
| 85 | **PLAU** | 31 | 0.867 | 0.72 | 0.79 | – | 0.78 | 5.04 | · | ✓ | ✓ | ✓ |
| 86 | **IFIH1** | 92 | 0.865 | 0.65 | 0.94 | – | 0.77 | 0.00 | · | ✓ | ✓ | ✓ |
| 87 | **PTPRC** | 90 | 0.864 | 0.63 | 1.00 | – | 0.68 | 0.00 | ✓ | ✓ | ✓ | ✓ |
| 88 | **SLC22A4** | 70 | 0.863 | 0.67 | 0.88 | – | 0.72 | 0.00 | · | · | ✓ | ✓ |
| 89 | **NCBP2** | new | 0.859 | 0.72 | 0.76 | Obefazimod (Phase 3) | 0.00 | 0.00 | · | · | · | ✓ |
| 90 | **IL18R1** | 87 | 0.855 | 0.65 | 0.91 | – | 0.75 | 0.00 | · | ✓ | ✓ | ✓ |
| 91 | **FUT2** | 88 | 0.845 | 0.73 | 0.70 | – | 0.84 | 0.00 | · | · | ✓ | ✓ |
| 92 | **STAT3** | 82 | 0.842 | 0.62 | 0.97 | – | 0.65 | 0.00 | · | ✓ | ✓ | ✓ |
| 93 | **PRKCB** | 66 | 0.839 | 0.66 | 0.85 | – | 0.81 | 0.00 | · | ✓ | ✓ | ✓ |
| 94 | **SOCS1** | 56 | 0.819 | 0.64 | 0.85 | – | 0.67 | 1.50 | · | ✓ | ✓ | ✓ |
| 95 | **ELANE** | 80 | 0.817 | 0.73 | 0.62 | Sivelestat (Phase 3) | 0.00 | 0.00 | · | · | · | ✓ |
| 96 | **CCL2** | 47 | 0.813 | 0.68 | 0.73 | – | 0.76 | 1.92 | ✓ | ✓ | ✓ | ✓ |
| 97 | **LITAF** | 91 | 0.807 | 0.58 | 0.96 | – | 0.70 | 0.00 | ✓ | · | ✓ | ✓ |
| 98 | **CD274** | 62 | 0.802 | 0.58 | 0.95 | – | 0.59 | 0.74 | · | ✓ | ✓ | ✓ |
| 99 | **S1PR5** | 32 | 0.730 | 0.90 | 0.02 | Etrasimod (approved) | 0.00 | 0.00 | · | · | · | ✓ |
| 100 | **PDE4C** | 96 | 0.587 | 0.72 | 0.02 | Tetomilast (Phase 3) | 0.00 | 0.00 | · | · | · | · |

## Appendix B. Evidence cards (Q1–Q7) for every gene

Copied from `reports/pipeline_7q/cards.md`.

Q1-Q4 = the readable reason from each question's table ([pass]/[fail] = its flag); Q5 = final score, human-evidence block H, atlas/model block A and the question with the largest |contribution| (logit units); Q6 = GO BP regex themes; Q7 = submission-1 rank and evaluation-set membership.

#### 1. IL12B
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.82; marker_spec=0.69; pct focus=1.2% outside=0.2%; top=focus 1.2%
- **Q2** [fail] none; DE primary +0.00/+0.00 (up 0, down 0); within-CD +0.00/+0.00 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=1; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.96
- **Q4** [pass] clinical=1.00 (raw 1.00); USTEKINUMAB APPROVAL; tractability proxy=any drug
- **Q5** score 1.178; H 0.98; A 0.99; largest |contribution| Q4 (+4.41)
- **Q6** TNF / NF-kB; JAK-STAT / cytokine; IL-23 / Th17 / T-cell; Innate / microbial sensing; IL-10 / regulation
- **Q7** submission 1 rank 13; eval sets: approved, approved_core, phase3_plus, kegg

#### 2. ITGA4
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.61; marker_spec=4.02; pct focus=89.9% outside=58.6%; top=focus 89.9%
- **Q2** [pass] down; DE primary -0.77/+0.31 (up 0, down 1); within-CD -0.27/+0.34 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=1; LR rec=1.30 lig=0.00
- **Q3** [pass] not screened; genetics=0.91
- **Q4** [pass] clinical=1.00 (raw 1.00); VEDOLIZUMAB APPROVAL; tractability proxy=any drug
- **Q5** score 1.176; H 0.97; A 1.00; largest |contribution| Q4 (+3.97)
- **Q6** Leukocyte trafficking
- **Q7** submission 1 rank 6; eval sets: approved, approved_core, phase3_plus

#### 3. TNF
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.68; marker_spec=11.78; pct focus=30.0% outside=14.4%; top=focus 30.0%
- **Q2** [fail] none; DE primary -0.50/+0.46 (up 0, down 0); within-CD -0.40/+0.34 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=2; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=1.00 (raw 1.00); INFLIXIMAB APPROVAL; tractability proxy=any drug
- **Q5** score 1.137; H 0.93; A 1.00; largest |contribution| Q4 (+4.41)
- **Q6** TNF / NF-kB; JAK-STAT / cytokine; IL-23 / Th17 / T-cell; Leukocyte trafficking; Epithelial barrier
- **Q7** submission 1 rank 4; eval sets: approved, approved_core, phase3_plus, kegg

#### 4. IL23A
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.63; marker_spec=3.58; pct focus=5.3% outside=3.1%; top=focus 5.3%
- **Q2** [fail] none; DE primary -0.09/+0.00 (up 0, down 0); within-CD -0.14/+0.00 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=1.00 (raw 1.00); USTEKINUMAB APPROVAL; tractability proxy=any drug
- **Q5** score 1.132; H 0.93; A 0.98; largest |contribution| Q4 (+4.41)
- **Q6** TNF / NF-kB; IL-23 / Th17 / T-cell; Innate / microbial sensing; IL-10 / regulation
- **Q7** submission 1 rank 7; eval sets: approved, approved_core, phase3_plus, kegg

#### 5. ITGB7
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.73; marker_spec=22.53; pct focus=56.4% outside=20.7%; top=focus 56.4%
- **Q2** [pass] none; DE primary -0.53/+0.00 (up 0, down 0); within-CD -0.60/+0.00 (up 0, down 1); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=1.03 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=1.00 (raw 1.00); VEDOLIZUMAB APPROVAL; tractability proxy=any drug
- **Q5** score 1.116; H 0.92; A 0.96; largest |contribution| Q4 (+3.97)
- **Q6** Leukocyte trafficking
- **Q7** submission 1 rank 19; eval sets: approved, approved_core, phase3_plus

#### 6. S1PR1
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.11; marker_spec=2.60; pct focus=3.4% outside=28.2%; top=Mesenchymal 28.2%
- **Q2** [fail] none; DE primary +0.00/+0.00 (up 0, down 0); within-CD +0.00/+0.00 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=1.00 (raw 1.00); ETRASIMOD APPROVAL; tractability proxy=any drug
- **Q5** score 1.114; H 0.91; A 0.99; largest |contribution| Q4 (+3.97)
- **Q6** no regex theme
- **Q7** submission 1 rank 26; eval sets: approved, approved_core, phase3_plus

#### 7. JAK3
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.55; marker_spec=2.47; pct focus=50.2% outside=40.7%; top=focus 50.2%
- **Q2** [pass] up; DE primary +0.26/+1.13 (up 3, down 0); within-CD -0.28/+1.08 (up 3, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] knockout z=0.22 (pct 0.27 of screened); genetics=0.00
- **Q4** [pass] clinical=1.00 (raw 1.00); TOFACITINIB APPROVAL; tractability proxy=any drug
- **Q5** score 1.114; H 0.92; A 0.97; largest |contribution| Q1 (+3.23)
- **Q6** JAK-STAT / cytokine; IL-23 / Th17 / T-cell; Leukocyte trafficking; IL-10 / regulation
- **Q7** submission 1 rank 2; eval sets: approved, approved_core, phase3_plus

#### 8. ITGB1
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.49; marker_spec=4.08; pct focus=82.2% outside=87.0%; top=Mesenchymal 87.0%
- **Q2** [pass] none; DE primary -0.40/+0.33 (up 0, down 0); within-CD -0.39/+0.28 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=1.30 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=1.00 (raw 1.00); NATALIZUMAB APPROVAL; tractability proxy=any drug
- **Q5** score 1.112; H 0.91; A 0.99; largest |contribution| Q4 (+3.97)
- **Q6** Leukocyte trafficking
- **Q7** submission 1 rank 29; eval sets: approved, approved_core, phase3_plus

#### 9. MMP9
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.93; marker_spec=7.14; pct focus=16.1% outside=1.2%; top=focus 16.1%
- **Q2** [fail] none; DE primary -0.24/+0.40 (up 0, down 0); within-CD -0.14/+0.55 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=2; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.67
- **Q4** [pass] clinical=0.80 (raw 0.80); ANDECALIXIMAB PHASE3; tractability proxy=any drug
- **Q5** score 1.104; H 0.90; A 1.00; largest |contribution| Q4 (+4.41)
- **Q6** Epithelial barrier; Fibrosis / ECM
- **Q7** submission 1 rank 12; eval sets: phase3_plus

#### 10. TYK2
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.65; marker_spec=9.21; pct focus=53.4% outside=28.9%; top=focus 53.4%
- **Q2** [fail] none; DE primary -0.25/+0.08 (up 0, down 0); within-CD -0.22/+0.13 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.92
- **Q4** [pass] clinical=1.00 (raw 1.00); TOFACITINIB APPROVAL; tractability proxy=any drug
- **Q5** score 1.101; H 0.98; A 0.80; largest |contribution| Q4 (+0.68)
- **Q6** JAK-STAT / cytokine; IL-23 / Th17 / T-cell
- **Q7** submission 1 rank 3; eval sets: approved, approved_core, phase3_plus

#### 11. NR3C1
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.56; marker_spec=0.28; pct focus=84.2% outside=65.5%; top=focus 84.2%
- **Q2** [pass] down; DE primary -0.76/-0.37 (up 0, down 2); within-CD -0.58/-0.07 (up 0, down 0); both up=0 down=0; TF up=0.32 down=0.23; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.05
- **Q4** [pass] clinical=1.00 (raw 1.00); PREDNISOLONE APPROVAL; tractability proxy=any drug
- **Q5** score 1.100; H 0.92; A 0.93; largest |contribution| Q2 (+2.46)
- **Q6** no regex theme
- **Q7** submission 1 rank 22; eval sets: approved, approved_core, phase3_plus

#### 12. IL12A
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.21; marker_spec=0.26; pct focus=0.5% outside=1.8%; top=Stem_cell 1.8%
- **Q2** [fail] none; DE primary +0.00/+0.00 (up 0, down 0); within-CD +0.00/+0.00 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=1.00 (raw 1.00); USTEKINUMAB APPROVAL; tractability proxy=any drug
- **Q5** score 1.090; H 0.90; A 0.94; largest |contribution| Q4 (+2.97)
- **Q6** JAK-STAT / cytokine; IL-23 / Th17 / T-cell; Innate / microbial sensing; Leukocyte trafficking
- **Q7** submission 1 rank 30; eval sets: approved, approved_core, phase3_plus, kegg

#### 13. JAK2
- **Q1** [pass] state_up_lfc=2.17; focus_spec=0.58; marker_spec=6.67; pct focus=88.0% outside=64.8%; top=focus 88.0%; marks disease state M6 FCN1+ VCAN+ CD300E+ monocyte-derived inflammatory (log2FC 2.17)
- **Q2** [pass] up; DE primary +0.43/+0.92 (up 3, down 0); within-CD +0.31/+0.99 (up 2, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] knockout z=-0.82 (pct 0.07 of screened); genetics=0.90
- **Q4** [pass] clinical=1.00 (raw 1.00); TOFACITINIB APPROVAL; tractability proxy=any drug
- **Q5** score 1.076; H 0.98; A 0.74; largest |contribution| Q3 (+4.26)
- **Q6** TNF / NF-kB; JAK-STAT / cytokine; IL-23 / Th17 / T-cell
- **Q7** submission 1 rank 1; eval sets: approved, approved_core, phase3_plus

#### 14. JAK1
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.53; marker_spec=1.90; pct focus=86.9% outside=78.5%; top=focus 86.9%
- **Q2** [fail] none; DE primary -0.22/+0.28 (up 0, down 0); within-CD -0.62/+0.33 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=1.00 (raw 1.00); TOFACITINIB APPROVAL; tractability proxy=any drug
- **Q5** score 1.074; H 0.91; A 0.90; largest |contribution| Q1 (+1.50)
- **Q6** JAK-STAT / cytokine; IL-23 / Th17 / T-cell; Epithelial barrier
- **Q7** submission 1 rank 14; eval sets: approved, approved_core, phase3_plus

#### 15. IL2RA
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.74; marker_spec=20.34; pct focus=39.5% outside=14.1%; top=focus 39.5%
- **Q2** [pass] up; DE primary +0.00/+1.18 (up 2, down 0); within-CD +0.00/+0.85 (up 3, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.82 lig=0.00
- **Q3** [pass] knockout z=0.76 (pct 0.53 of screened); genetics=0.84
- **Q4** [pass] clinical=0.45 (raw 0.45); ALDESLEUKIN PHASE2; tractability proxy=any drug
- **Q5** score 1.066; H 0.85; A 0.99; largest |contribution| Q4 (+3.97)
- **Q6** JAK-STAT / cytokine
- **Q7** submission 1 rank 8; eval sets: none

#### 16. S1PR4
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.56; marker_spec=12.23; pct focus=19.3% outside=14.9%; top=focus 19.3%
- **Q2** [fail] none; DE primary +0.00/+0.52 (up 0, down 0); within-CD -0.32/+0.35 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=1.00 (raw 1.00); ETRASIMOD APPROVAL; tractability proxy=any drug
- **Q5** score 1.064; H 0.90; A 0.87; largest |contribution| Q2 (+0.82)
- **Q6** no regex theme
- **Q7** submission 1 rank 15; eval sets: approved, approved_core, phase3_plus

#### 17. CSF2RB
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.68; marker_spec=15.82; pct focus=66.6% outside=30.8%; top=focus 66.6%
- **Q2** [pass] up; DE primary +0.00/+0.78 (up 1, down 0); within-CD +0.00/+0.67 (up 2, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.67
- **Q4** [pass] clinical=0.80 (raw 0.80); SARGRAMOSTIM PHASE3; tractability proxy=any drug
- **Q5** score 1.050; H 0.89; A 0.87; largest |contribution| Q4 (+3.97)
- **Q6** JAK-STAT / cytokine
- **Q7** submission 1 rank 9; eval sets: phase3_plus

#### 18. PTGER4
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.47; marker_spec=2.09; pct focus=40.2% outside=44.5%; top=Secretory 44.5%
- **Q2** [pass] none; DE primary +0.09/+0.60 (up 0, down 0); within-CD -0.11/+0.94 (up 1, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=1.23 lig=0.00
- **Q3** [pass] not screened; genetics=0.85
- **Q4** [pass] clinical=0.45 (raw 0.45); RIVENPROST PHASE2; tractability proxy=any drug
- **Q5** score 1.037; H 0.83; A 0.98; largest |contribution| Q4 (+3.97)
- **Q6** IL-10 / regulation
- **Q7** submission 1 rank 28; eval sets: none

#### 19. MAP3K8
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.67; marker_spec=0.07; pct focus=56.3% outside=28.3%; top=focus 56.3%
- **Q2** [fail] up; DE primary +0.24/+0.73 (up 1, down 0); within-CD +0.24/+0.78 (up 1, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=2; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.87
- **Q4** [pass] clinical=0.45 (raw 0.45); TILPISERTIB PHASE2; tractability proxy=any drug
- **Q5** score 1.034; H 0.86; A 0.90; largest |contribution| Q1 (+1.55)
- **Q6** no regex theme
- **Q7** submission 1 rank 11; eval sets: none

#### 20. PPAT
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.31; marker_spec=2.41; pct focus=14.7% outside=32.3%; top=Stem_cell 32.3%
- **Q2** [fail] none; DE primary -0.28/+0.12 (up 0, down 0); within-CD -0.20/+0.12 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=1.00 (raw 1.00); AZATHIOPRINE APPROVAL; tractability proxy=any drug
- **Q5** score 1.034; H 0.90; A 0.80; largest |contribution| Q4 (+0.68)
- **Q6** no regex theme
- **Q7** submission 1 rank 33; eval sets: approved, approved_core, phase3_plus

#### 21. DHFR
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.24; marker_spec=1.46; pct focus=18.2% outside=56.2%; top=Stem_cell 56.2%
- **Q2** [fail] none; DE primary -0.09/+0.21 (up 0, down 0); within-CD -0.41/+0.28 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=1.00 (raw 1.00); METHOTREXATE APPROVAL; tractability proxy=any drug
- **Q5** score 1.033; H 0.90; A 0.80; largest |contribution| Q1 (+0.73)
- **Q6** no regex theme
- **Q7** submission 1 rank 35; eval sets: phase3_plus

#### 22. IL10RA
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.73; marker_spec=5.05; pct focus=78.7% outside=28.8%; top=focus 78.7%
- **Q2** [pass] none; DE primary -0.25/+0.52 (up 0, down 0); within-CD -0.01/+0.70 (up 1, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.57 lig=0.00
- **Q3** [pass] not screened; genetics=0.90
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 1.031; H 0.82; A 0.99; largest |contribution| Q4 (+3.97)
- **Q6** JAK-STAT / cytokine; Autophagy; IL-10 / regulation
- **Q7** submission 1 rank 23; eval sets: genetics_only

#### 23. RIPK1
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.44; marker_spec=2.90; pct focus=51.2% outside=64.1%; top=Enterocyte 64.1%
- **Q2** [fail] none; DE primary +0.05/+0.37 (up 0, down 0); within-CD -0.19/+0.21 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.80
- **Q4** [pass] clinical=0.45 (raw 0.45); GSK2982772 PHASE2; tractability proxy=any drug
- **Q5** score 1.027; H 0.82; A 0.98; largest |contribution| Q4 (+3.97)
- **Q6** TNF / NF-kB; JAK-STAT / cytokine
- **Q7** submission 1 rank 27; eval sets: none

#### 24. IFNGR2
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.54; marker_spec=0.47; pct focus=85.2% outside=72.5%; top=focus 85.2%
- **Q2** [fail] none; DE primary -0.10/+0.56 (up 0, down 0); within-CD -0.16/+0.25 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=2; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.83
- **Q4** [pass] clinical=0.45 (raw 0.45); INTERFERON GAMMA-1B PHASE2; tractability proxy=any drug
- **Q5** score 1.022; H 0.80; A 1.00; largest |contribution| Q4 (+3.97)
- **Q6** no regex theme
- **Q7** submission 1 rank 50; eval sets: kegg

#### 25. IL23R
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.12; marker_spec=0.30; pct focus=2.1% outside=16.1%; top=T_cell 16.1%
- **Q2** [fail] none; DE primary +0.00/+0.13 (up 0, down 0); within-CD -0.12/+0.00 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.95
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 1.016; H 0.80; A 0.98; largest |contribution| Q4 (+3.97)
- **Q6** JAK-STAT / cytokine; IL-23 / Th17 / T-cell; Innate / microbial sensing; IL-10 / regulation
- **Q7** submission 1 rank 39; eval sets: genetics_only, kegg

#### 26. IL10
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.92; marker_spec=7.10; pct focus=10.9% outside=1.0%; top=focus 10.9%
- **Q2** [pass] up; DE primary -0.03/+0.57 (up 1, down 0); within-CD +0.00/+0.40 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.57
- **Q3** [pass] not screened; genetics=0.92
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 1.013; H 0.82; A 0.92; largest |contribution| Q4 (+4.41)
- **Q6** TNF / NF-kB; JAK-STAT / cytokine; IL-23 / Th17 / T-cell; Autophagy; IL-10 / regulation
- **Q7** submission 1 rank 17; eval sets: genetics_only, kegg

#### 27. NOD2
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.82; marker_spec=2.83; pct focus=36.1% outside=8.1%; top=focus 36.1%
- **Q2** [fail] none; DE primary -0.14/+0.26 (up 0, down 0); within-CD +0.00/+0.24 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.97
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 1.011; H 0.84; A 0.89; largest |contribution| Q1 (+0.91)
- **Q6** TNF / NF-kB; Innate / microbial sensing; IL-10 / regulation
- **Q7** submission 1 rank 21; eval sets: genetics_only, kegg

#### 28. TNFSF15
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.41; marker_spec=0.68; pct focus=12.2% outside=17.6%; top=Enterocyte 17.6%
- **Q2** [fail] none; DE primary -0.17/+0.48 (up 0, down 0); within-CD -0.03/+0.29 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=1; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.93
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 1.007; H 0.79; A 0.99; largest |contribution| Q4 (+4.41)
- **Q6** TNF / NF-kB
- **Q7** submission 1 rank 38; eval sets: genetics_only

#### 29. OSMR
- **Q1** [pass] state_up_lfc=1.89; focus_spec=0.47; marker_spec=36.50; pct focus=37.5% outside=42.2%; top=Mesenchymal 42.2%; marks disease state F2 inflammatory VCAM1+ NNMT+ CCL2+ (log2FC 1.89)
- **Q2** [pass] up; DE primary +0.00/+1.53 (up 1, down 0); within-CD +0.00/+0.97 (up 1, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.55 lig=0.00
- **Q3** [pass] knockout z=6.74 (pct 0.99 of screened); genetics=0.73
- **Q4** [pass] clinical=0.45 (raw 0.45); VIXARELIMAB PHASE2; tractability proxy=any drug
- **Q5** score 0.998; H 0.79; A 0.97; largest |contribution| Q4 (+3.97)
- **Q6** JAK-STAT / cytokine
- **Q7** submission 1 rank 5; eval sets: none

#### 30. SMAD3
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.31; marker_spec=7.45; pct focus=34.4% outside=77.8%; top=Enterocyte 77.8%
- **Q2** [pass] none; DE primary -0.34/+0.25 (up 0, down 0); within-CD -0.29/+0.30 (up 0, down 0); both up=0 down=0; TF up=0.84 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.89
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.998; H 0.78; A 0.98; largest |contribution| Q2 (+4.04)
- **Q6** IL-23 / Th17 / T-cell; Epithelial barrier; Fibrosis / ECM
- **Q7** submission 1 rank 41; eval sets: genetics_only, kegg

#### 31. PDE4A
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.76; marker_spec=8.07; pct focus=38.7% outside=12.5%; top=focus 38.7%
- **Q2** [fail] none; DE primary -0.29/+0.29 (up 0, down 0); within-CD -0.55/+0.07 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.27
- **Q4** [pass] clinical=0.80 (raw 0.80); TETOMILAST PHASE3; tractability proxy=any drug
- **Q5** score 0.996; H 0.81; A 0.90; largest |contribution| Q2 (+0.87)
- **Q6** no regex theme
- **Q7** submission 1 rank 44; eval sets: phase3_plus

#### 32. CD40
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.59; marker_spec=14.57; pct focus=58.1% outside=41.1%; top=focus 58.1%
- **Q2** [pass] up; DE primary +0.39/+0.81 (up 2, down 0); within-CD +0.00/+0.67 (up 2, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.90
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.996; H 0.78; A 1.00; largest |contribution| Q4 (+3.97)
- **Q6** TNF / NF-kB; IL-23 / Th17 / T-cell; Innate / microbial sensing
- **Q7** submission 1 rank 20; eval sets: genetics_only

#### 33. TLR9
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.03; marker_spec=0.01; pct focus=0.0% outside=0.9%; top=Myeloid 0.9%
- **Q2** [fail] none; DE primary +0.00/+0.00 (up 0, down 0); within-CD +0.00/+0.00 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.09
- **Q4** [pass] clinical=0.80 (raw 0.80); COBITOLIMOD PHASE3; tractability proxy=any drug
- **Q5** score 0.994; H 0.82; A 0.89; largest |contribution| Q4 (+2.53)
- **Q6** TNF / NF-kB; IL-23 / Th17 / T-cell; Innate / microbial sensing; IL-10 / regulation
- **Q7** submission 1 rank 43; eval sets: phase3_plus

#### 34. FCGR2A
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.95; marker_spec=12.95; pct focus=80.2% outside=4.5%; top=focus 80.2%
- **Q2** [pass] up; DE primary +0.00/+1.14 (up 3, down 0); within-CD +0.00/+0.83 (up 2, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] knockout z=1.11 (pct 0.60 of screened); genetics=0.89
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.987; H 0.77; A 0.98; largest |contribution| Q1 (+3.66)
- **Q6** no regex theme
- **Q7** submission 1 rank 16; eval sets: genetics_only

#### 35. CXCR1
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.99; marker_spec=12.80; pct focus=22.7% outside=0.2%; top=focus 22.7%
- **Q2** [pass] none; DE primary +0.00/+0.00 (up 0, down 0); within-CD -0.25/+0.00 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=1.79 lig=0.00
- **Q3** [pass] not screened; genetics=0.66
- **Q4** [pass] clinical=0.45 (raw 0.45); NAVARIXIN PHASE2; tractability proxy=any drug
- **Q5** score 0.984; H 0.77; A 0.98; largest |contribution| Q4 (+3.97)
- **Q6** Leukocyte trafficking
- **Q7** submission 1 rank 58; eval sets: none

#### 36. MST1
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.09; marker_spec=1.26; pct focus=2.9% outside=28.3%; top=Enterocyte 28.3%
- **Q2** [fail] none; DE primary -0.35/+0.00 (up 0, down 0); within-CD -0.10/+0.05 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.85
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.979; H 0.77; A 0.98; largest |contribution| Q4 (+4.41)
- **Q6** JAK-STAT / cytokine
- **Q7** submission 1 rank 60; eval sets: genetics_only

#### 37. CD86
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.84; marker_spec=0.47; pct focus=81.1% outside=15.9%; top=focus 81.1%
- **Q2** [pass] up; DE primary +0.00/+0.71 (up 1, down 0); within-CD +0.00/+0.44 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.71
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=0.80 (raw 0.80); ABATACEPT PHASE3; tractability proxy=any drug
- **Q5** score 0.978; H 0.75; A 1.00; largest |contribution| Q4 (+7.70)
- **Q6** TNF / NF-kB
- **Q7** submission 1 rank 42; eval sets: phase3_plus

#### 38. NFKBIA
- **Q1** [pass] state_up_lfc=2.25; focus_spec=0.62; marker_spec=28.61; pct focus=88.9% outside=55.3%; top=focus 88.9%; marks disease state F2 inflammatory VCAM1+ NNMT+ CCL2+ (log2FC 2.25)
- **Q2** [pass] up; DE primary -0.30/+1.20 (up 1, down 0); within-CD -0.12/+0.83 (up 1, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=3; LR rec=0.00 lig=0.00
- **Q3** [pass] knockout z=2.84 (pct 0.87 of screened); genetics=0.88
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.976; H 0.76; A 0.97; largest |contribution| Q2 (+3.92)
- **Q6** TNF / NF-kB; JAK-STAT / cytokine
- **Q7** submission 1 rank 54; eval sets: genetics_only

#### 39. CD80
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.87; marker_spec=14.62; pct focus=46.4% outside=6.9%; top=focus 46.4%
- **Q2** [pass] up; DE primary +0.00/+0.88 (up 2, down 0); within-CD +0.00/+0.61 (up 1, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.88
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=0.80 (raw 0.80); ABATACEPT PHASE3; tractability proxy=any drug
- **Q5** score 0.976; H 0.77; A 0.97; largest |contribution| Q4 (+7.70)
- **Q6** no regex theme
- **Q7** submission 1 rank 24; eval sets: phase3_plus

#### 40. IL21
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.20; marker_spec=0.17; pct focus=0.2% outside=0.8%; top=T_cell 0.8%
- **Q2** [fail] none; DE primary +0.00/+0.00 (up 0, down 0); within-CD +0.00/+0.00 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.63
- **Q4** [pass] clinical=0.45 (raw 0.45); NNC0114-0006 PHASE2; tractability proxy=any drug
- **Q5** score 0.974; H 0.77; A 0.94; largest |contribution| Q4 (+2.97)
- **Q6** JAK-STAT / cytokine
- **Q7** submission 1 rank 55; eval sets: kegg

#### 41. ADAM17
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.56; marker_spec=2.88; pct focus=63.8% outside=50.4%; top=focus 63.8%
- **Q2** [fail] none; DE primary -0.40/+0.14 (up 0, down 0); within-CD -0.17/+0.73 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.84
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.969; H 0.75; A 0.98; largest |contribution| Q4 (+4.41)
- **Q6** Leukocyte trafficking
- **Q7** submission 1 rank 76; eval sets: genetics_only

#### 42. NFKB1
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.58; marker_spec=12.06; pct focus=94.5% outside=68.6%; top=focus 94.5%
- **Q2** [pass] up; DE primary -0.12/+0.56 (up 1, down 0); within-CD -0.10/+0.61 (up 1, down 0); both up=1 down=0; TF up=0.67 down=0.00; footprints=2; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.81
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.969; H 0.75; A 0.98; largest |contribution| Q2 (+4.79)
- **Q6** TNF / NF-kB
- **Q7** submission 1 rank 36; eval sets: genetics_only, kegg

#### 43. MADCAM1
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.19; marker_spec=1.59; pct focus=4.0% outside=17.5%; top=Mesenchymal 17.5%
- **Q2** [fail] none; DE primary -0.29/+0.00 (up 0, down 0); within-CD -0.01/+0.13 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=0.80 (raw 0.80); ONTAMALIMAB PHASE3; tractability proxy=any drug
- **Q5** score 0.968; H 0.75; A 0.98; largest |contribution| Q4 (+4.41)
- **Q6** Leukocyte trafficking
- **Q7** submission 1 rank 77; eval sets: phase3_plus

#### 44. CCR9
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.05; marker_spec=0.26; pct focus=1.1% outside=20.4%; top=T_cell 20.4%
- **Q2** [fail] none; DE primary +0.00/+0.00 (up 0, down 0); within-CD +0.00/+0.00 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=0.80 (raw 0.80); VERCIRNON PHASE3; tractability proxy=any drug
- **Q5** score 0.967; H 0.76; A 0.96; largest |contribution| Q4 (+2.53)
- **Q6** no regex theme
- **Q7** submission 1 rank 67; eval sets: phase3_plus

#### 45. SMAD7
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.46; marker_spec=10.90; pct focus=31.6% outside=37.6%; top=Enterocyte 37.6%
- **Q2** [fail] none; DE primary -0.04/+0.34 (up 0, down 0); within-CD -0.14/+0.24 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.41; footprints=1; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.40
- **Q4** [pass] clinical=0.80 (raw 0.80); MONGERSEN SODIUM PHASE3; tractability proxy=any drug
- **Q5** score 0.964; H 0.84; A 0.75; largest |contribution| Q2 (+2.27)
- **Q6** IL-23 / Th17 / T-cell; Epithelial barrier
- **Q7** submission 1 rank 25; eval sets: phase3_plus

#### 46. NKX2-3
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.54; marker_spec=44.36; pct focus=44.5% outside=37.5%; top=focus 44.5%
- **Q2** [fail] none; DE primary -0.09/+0.00 (up 0, down 0); within-CD -0.26/+0.00 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.85
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.948; H 0.76; A 0.91; largest |contribution| Q1 (+1.46)
- **Q6** no regex theme
- **Q7** submission 1 rank 69; eval sets: genetics_only

#### 47. BACH2
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.28; marker_spec=10.06; pct focus=21.5% outside=55.9%; top=B_cell 55.9%
- **Q2** [pass] none; DE primary -0.34/+0.04 (up 0, down 0); within-CD -0.37/+0.23 (up 0, down 0); both up=0 down=0; TF up=0.24 down=0.36; footprints=1; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.88
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.948; H 0.72; A 0.99; largest |contribution| Q1 (+4.91)
- **Q6** no regex theme
- **Q7** submission 1 rank 97; eval sets: genetics_only

#### 48. CSF2RA
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.78; marker_spec=8.39; pct focus=80.9% outside=23.1%; top=focus 80.9%
- **Q2** [fail] none; DE primary -0.29/+0.00 (up 0, down 0); within-CD -0.42/+0.08 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=0.80 (raw 0.80); SARGRAMOSTIM PHASE3; tractability proxy=any drug
- **Q5** score 0.947; H 0.72; A 0.99; largest |contribution| Q4 (+3.97)
- **Q6** JAK-STAT / cytokine
- **Q7** submission 1 rank 98; eval sets: phase3_plus

#### 49. GPR35
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.35; marker_spec=6.22; pct focus=26.4% outside=50.0%; top=Enterocyte 50.0%
- **Q2** [fail] none; DE primary -0.09/+0.19 (up 0, down 0); within-CD -0.17/+0.22 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.94
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.946; H 0.81; A 0.79; largest |contribution| Q4 (+0.68)
- **Q6** JAK-STAT / cytokine
- **Q7** submission 1 rank 37; eval sets: genetics_only

#### 50. CXCR2
- **Q1** [pass] state_up_lfc=7.25; focus_spec=0.99; marker_spec=24.79; pct focus=52.8% outside=0.3%; top=focus 52.8%; marks disease state M13 S100A8/9+ FCGR3B+ CSF3R+ neutrophil-like (log2FC 7.25)
- **Q2** [pass] none; DE primary -0.36/+0.33 (up 0, down 0); within-CD -0.65/+0.57 (up 0, down 1); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=1.79 lig=0.00
- **Q3** [pass] not screened; genetics=0.87
- **Q4** [pass] clinical=0.45 (raw 0.45); NAVARIXIN PHASE2; tractability proxy=any drug
- **Q5** score 0.945; H 0.85; A 0.69; largest |contribution| Q4 (+3.97)
- **Q6** JAK-STAT / cytokine; Leukocyte trafficking
- **Q7** submission 1 rank 40; eval sets: none

#### 51. NR5A2
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.05; marker_spec=1.37; pct focus=5.1% outside=89.4%; top=Enterocyte 89.4%
- **Q2** [pass] none; DE primary -0.58/+0.00 (up 0, down 0); within-CD -0.43/+0.00 (up 0, down 0); both up=0 down=0; TF up=0.38 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.84
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.944; H 0.75; A 0.91; largest |contribution| Q2 (+1.94)
- **Q6** no regex theme
- **Q7** submission 1 rank 73; eval sets: genetics_only

#### 52. TGFB1
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.66; marker_spec=7.58; pct focus=81.0% outside=41.3%; top=focus 81.0%
- **Q2** [pass] none; DE primary -0.21/+0.45 (up 0, down 0); within-CD -0.20/+0.53 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=1.05 lig=0.00
- **Q3** [pass] not screened; genetics=0.74
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.944; H 0.72; A 1.00; largest |contribution| Q4 (+7.70)
- **Q6** IL-23 / Th17 / T-cell; Autophagy; Leukocyte trafficking; Epithelial barrier; Fibrosis / ECM
- **Q7** submission 1 rank 64; eval sets: genetics_only, kegg

#### 53. CD6
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.08; marker_spec=0.15; pct focus=3.8% outside=45.6%; top=T_cell 45.6%
- **Q2** [fail] none; DE primary +0.00/+0.25 (up 0, down 0); within-CD -0.12/+0.20 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.86
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.943; H 0.73; A 0.96; largest |contribution| Q1 (+2.51)
- **Q6** no regex theme
- **Q7** submission 1 rank 84; eval sets: genetics_only

#### 54. ADCY7
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.71; marker_spec=14.94; pct focus=71.4% outside=29.6%; top=focus 71.4%
- **Q2** [fail] none; DE primary -0.44/+0.00 (up 0, down 0); within-CD -0.17/+0.26 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.89
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.943; H 0.72; A 0.98; largest |contribution| Q4 (+3.97)
- **Q6** no regex theme
- **Q7** submission 1 rank 100; eval sets: genetics_only

#### 55. IL10RB
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.46; marker_spec=0.40; pct focus=16.6% outside=19.5%; top=Enterocyte 19.5%
- **Q2** [pass] none; DE primary +0.03/+0.41 (up 0, down 0); within-CD -0.13/+0.37 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.57 lig=0.00
- **Q3** [pass] not screened; genetics=0.80
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.941; H 0.72; A 0.98; largest |contribution| Q4 (+3.97)
- **Q6** JAK-STAT / cytokine
- **Q7** submission 1 rank 72; eval sets: genetics_only

#### 56. PDE4B
- **Q1** [pass] state_up_lfc=3.89; focus_spec=0.70; marker_spec=1.88; pct focus=86.5% outside=37.2%; top=focus 86.5%; marks disease state M13 S100A8/9+ FCGR3B+ CSF3R+ neutrophil-like (log2FC 3.89)
- **Q2** [pass] up; DE primary +0.71/+1.45 (up 4, down 0); within-CD +0.10/+1.13 (up 4, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] knockout z=0.29 (pct 0.32 of screened); genetics=0.06
- **Q4** [pass] clinical=0.80 (raw 0.80); TETOMILAST PHASE3; tractability proxy=any drug
- **Q5** score 0.941; H 0.75; A 0.90; largest |contribution| Q1 (+2.85)
- **Q6** Leukocyte trafficking
- **Q7** submission 1 rank 10; eval sets: phase3_plus

#### 57. LACC1
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.77; marker_spec=45.19; pct focus=76.3% outside=22.5%; top=focus 76.3%
- **Q2** [fail] none; DE primary -0.33/+0.18 (up 0, down 0); within-CD -0.47/+0.00 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.85
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.940; H 0.73; A 0.95; largest |contribution| Q1 (+1.39)
- **Q6** Innate / microbial sensing
- **Q7** submission 1 rank 81; eval sets: genetics_only

#### 58. EGFR
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.38; marker_spec=40.28; pct focus=43.7% outside=70.7%; top=Stem_cell 70.7%
- **Q2** [pass] none; DE primary -0.42/+0.00 (up 0, down 0); within-CD -0.54/+0.00 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=1.23 lig=0.00
- **Q3** [pass] not screened; genetics=0.79
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.939; H 0.71; A 1.00; largest |contribution| Q4 (+7.70)
- **Q6** TNF / NF-kB
- **Q7** not in submission 1; eval sets: genetics_only

#### 59. SH2B3
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.67; marker_spec=0.15; pct focus=83.4% outside=40.9%; top=focus 83.4%
- **Q2** [fail] none; DE primary -0.48/+0.21 (up 0, down 0); within-CD -0.16/+0.34 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=1; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.89
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.933; H 0.72; A 0.96; largest |contribution| Q1 (+1.50)
- **Q6** JAK-STAT / cytokine
- **Q7** not in submission 1; eval sets: genetics_only

#### 60. IRF5
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.81; marker_spec=0.33; pct focus=25.0% outside=5.9%; top=focus 25.0%
- **Q2** [pass] none; DE primary -0.44/+0.00 (up 0, down 0); within-CD -0.15/+0.43 (up 0, down 0); both up=0 down=0; TF up=0.60 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.87
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.930; H 0.72; A 0.95; largest |contribution| Q2 (+2.12)
- **Q6** JAK-STAT / cytokine; IL-23 / Th17 / T-cell
- **Q7** not in submission 1; eval sets: genetics_only

#### 61. IMPDH2
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.32; marker_spec=4.59; pct focus=30.8% outside=64.9%; top=Stem_cell 64.9%
- **Q2** [fail] none; DE primary -0.54/+0.05 (up 0, down 0); within-CD -0.34/+0.00 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=0.80 (raw 0.80); MYCOPHENOLIC ACID PHASE3; tractability proxy=any drug
- **Q5** score 0.929; H 0.73; A 0.93; largest |contribution| Q1 (+1.87)
- **Q6** no regex theme
- **Q7** submission 1 rank 85; eval sets: approved, approved_core, phase3_plus

#### 62. CD3E
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.06; marker_spec=1.44; pct focus=3.9% outside=65.2%; top=T_cell 65.2%
- **Q2** [fail] none; DE primary -0.04/+0.00 (up 0, down 0); within-CD -0.38/+0.00 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=0.80 (raw 0.80); VISILIZUMAB PHASE3; tractability proxy=any drug
- **Q5** score 0.929; H 0.73; A 0.93; largest |contribution| Q1 (+2.98)
- **Q6** no regex theme
- **Q7** submission 1 rank 86; eval sets: phase3_plus

#### 63. CCL20
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.37; marker_spec=8.09; pct focus=10.6% outside=17.9%; top=Enterocyte 17.9%
- **Q2** [fail] none; DE primary -0.12/+0.30 (up 0, down 0); within-CD -0.11/+0.00 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=2; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.78
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.925; H 0.70; A 1.00; largest |contribution| Q4 (+4.41)
- **Q6** TNF / NF-kB; JAK-STAT / cytokine; Leukocyte trafficking
- **Q7** submission 1 rank 74; eval sets: genetics_only

#### 64. GPR65
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.65; marker_spec=14.62; pct focus=48.6% outside=26.7%; top=focus 48.6%
- **Q2** [pass] up; DE primary +0.00/+0.91 (up 2, down 0); within-CD -0.13/+0.64 (up 1, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.82
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.925; H 0.72; A 0.94; largest |contribution| Q1 (+1.37)
- **Q6** no regex theme
- **Q7** submission 1 rank 46; eval sets: genetics_only

#### 65. RUNX3
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.55; marker_spec=6.73; pct focus=69.2% outside=55.7%; top=focus 69.2%
- **Q2** [pass] none; DE primary -0.44/+0.00 (up 0, down 0); within-CD -0.86/+0.01 (up 0, down 1); both up=0 down=0; TF up=0.55 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.78
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.923; H 0.70; A 0.98; largest |contribution| Q1 (+4.23)
- **Q6** IL-23 / Th17 / T-cell
- **Q7** submission 1 rank 63; eval sets: genetics_only

#### 66. PTPN22
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.45; marker_spec=6.26; pct focus=49.4% outside=61.1%; top=T_cell 61.1%
- **Q2** [pass] up; DE primary +0.00/+0.74 (up 2, down 0); within-CD -0.70/+0.06 (up 0, down 1); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.88
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.922; H 0.75; A 0.87; largest |contribution| Q1 (+0.95)
- **Q6** TNF / NF-kB; IL-23 / Th17 / T-cell; Innate / microbial sensing; Autophagy; Leukocyte trafficking
- **Q7** submission 1 rank 68; eval sets: genetics_only

#### 67. CCL11
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.99; marker_spec=19.60; pct focus=20.1% outside=0.2%; top=focus 20.1%
- **Q2** [fail] none; DE primary +0.00/+0.41 (up 0, down 0); within-CD +0.00/+0.54 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.50
- **Q4** [pass] clinical=0.45 (raw 0.45); BERTILIMUMAB PHASE2; tractability proxy=any drug
- **Q5** score 0.921; H 0.70; A 0.97; largest |contribution| Q4 (+4.41)
- **Q6** TNF / NF-kB; JAK-STAT / cytokine; Leukocyte trafficking
- **Q7** submission 1 rank 75; eval sets: none

#### 68. FOSL2
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.50; marker_spec=29.50; pct focus=61.1% outside=60.8%; top=focus 61.1%
- **Q2** [pass] none; DE primary +0.00/+0.00 (up 0, down 0); within-CD +0.00/+0.00 (up 0, down 0); both up=0 down=0; TF up=0.44 down=0.84; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.88
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.920; H 0.70; A 0.96; largest |contribution| Q2 (+3.86)
- **Q6** no regex theme
- **Q7** submission 1 rank 71; eval sets: genetics_only

#### 69. IRF8
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.63; marker_spec=16.73; pct focus=76.0% outside=45.5%; top=focus 76.0%
- **Q2** [pass] none; DE primary -0.39/+0.16 (up 0, down 0); within-CD -0.45/+0.22 (up 0, down 0); both up=0 down=0; TF up=0.56 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.84
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.917; H 0.69; A 0.98; largest |contribution| Q2 (+2.79)
- **Q6** no regex theme
- **Q7** not in submission 1; eval sets: genetics_only

#### 70. ALOX5AP
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.45; marker_spec=2.46; pct focus=40.5% outside=49.1%; top=Myeloid 49.1%
- **Q2** [fail] down; DE primary -0.58/+0.04 (up 0, down 1); within-CD -0.56/+0.52 (up 0, down 1); both up=0 down=0; TF up=0.00 down=0.00; footprints=1; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.64
- **Q4** [pass] clinical=0.45 (raw 0.45); FIBOFLAPON SODIUM PHASE2; tractability proxy=any drug
- **Q5** score 0.915; H 0.71; A 0.93; largest |contribution| Q4 (+4.41)
- **Q6** no regex theme
- **Q7** not in submission 1; eval sets: none

#### 71. IMPDH1
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.74; marker_spec=8.24; pct focus=33.2% outside=11.5%; top=focus 33.2%
- **Q2** [fail] none; DE primary -0.09/+0.22 (up 0, down 0); within-CD -0.37/+0.21 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=0.80 (raw 0.80); MYCOPHENOLIC ACID PHASE3; tractability proxy=any drug
- **Q5** score 0.914; H 0.72; A 0.90; largest |contribution| Q1 (+1.05)
- **Q6** no regex theme
- **Q7** not in submission 1; eval sets: approved, approved_core, phase3_plus

#### 72. IFNG
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.16; marker_spec=0.46; pct focus=0.6% outside=3.4%; top=T_cell 3.4%
- **Q2** [fail] none; DE primary +0.00/+0.00 (up 0, down 0); within-CD +0.00/+0.00 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.47
- **Q4** [pass] clinical=0.45 (raw 0.45); FONTOLIZUMAB PHASE2; tractability proxy=any drug
- **Q5** score 0.914; H 0.70; A 0.95; largest |contribution| Q4 (+2.97)
- **Q6** TNF / NF-kB; JAK-STAT / cytokine; IL-23 / Th17 / T-cell; Autophagy; IL-10 / regulation; Epithelial barrier
- **Q7** not in submission 1; eval sets: kegg

#### 73. CIITA
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.63; marker_spec=2.66; pct focus=90.4% outside=53.2%; top=focus 90.4%
- **Q2** [pass] down; DE primary -0.83/+0.07 (up 0, down 1); within-CD -0.45/+0.16 (up 0, down 0); both up=0 down=0; TF up=0.33 down=0.25; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.80
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.914; H 0.68; A 1.00; largest |contribution| Q1 (+3.69)
- **Q6** no regex theme
- **Q7** not in submission 1; eval sets: genetics_only

#### 74. FKBP1A
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.56; marker_spec=13.69; pct focus=77.7% outside=62.1%; top=focus 77.7%
- **Q2** [pass] up; DE primary +0.43/+1.05 (up 2, down 0); within-CD +0.28/+0.56 (up 1, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=0.80 (raw 0.80); TACROLIMUS ANHYDROUS PHASE3; tractability proxy=any drug
- **Q5** score 0.911; H 0.74; A 0.84; largest |contribution| Q1 (+1.22)
- **Q6** TNF / NF-kB; Innate / microbial sensing
- **Q7** submission 1 rank 53; eval sets: phase3_plus

#### 75. DLD
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.40; marker_spec=4.87; pct focus=41.3% outside=63.2%; top=Enterocyte 63.2%
- **Q2** [fail] none; DE primary -0.12/+0.50 (up 0, down 0); within-CD -1.04/+0.48 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.88
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.911; H 0.72; A 0.89; largest |contribution| Q2 (+1.02)
- **Q6** no regex theme
- **Q7** submission 1 rank 94; eval sets: genetics_only

#### 76. PDGFB
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.47; marker_spec=17.83; pct focus=20.7% outside=23.3%; top=Mesenchymal 23.3%
- **Q2** [fail] down; DE primary -0.56/+0.36 (up 0, down 1); within-CD +0.00/+0.61 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.83
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.910; H 0.68; A 1.00; largest |contribution| Q4 (+7.70)
- **Q6** JAK-STAT / cytokine; Leukocyte trafficking; Fibrosis / ECM
- **Q7** not in submission 1; eval sets: genetics_only

#### 77. PRDM1
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.58; marker_spec=18.14; pct focus=65.5% outside=47.2%; top=focus 65.5%
- **Q2** [pass] up; DE primary +0.18/+1.23 (up 2, down 0); within-CD -0.12/+0.87 (up 1, down 0); both up=1 down=0; TF up=0.57 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] knockout z=1.38 (pct 0.68 of screened); genetics=0.79
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.908; H 0.68; A 0.99; largest |contribution| Q2 (+3.70)
- **Q6** IL-23 / Th17 / T-cell
- **Q7** submission 1 rank 48; eval sets: genetics_only

#### 78. NCBP1
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.44; marker_spec=5.23; pct focus=37.2% outside=47.8%; top=Stem_cell 47.8%
- **Q2** [fail] none; DE primary -0.47/+0.27 (up 0, down 0); within-CD -0.52/+0.03 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=0.80 (raw 0.80); OBEFAZIMOD PHASE3; tractability proxy=any drug
- **Q5** score 0.899; H 0.73; A 0.85; largest |contribution| Q2 (+0.87)
- **Q6** no regex theme
- **Q7** submission 1 rank 89; eval sets: phase3_plus

#### 79. TLR4
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.84; marker_spec=11.68; pct focus=63.0% outside=12.2%; top=focus 63.0%
- **Q2** [pass] none; DE primary -0.32/+0.29 (up 0, down 0); within-CD +0.00/+0.60 (up 1, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=1.49 lig=0.00
- **Q3** [pass] not screened; genetics=0.72
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.892; H 0.66; A 1.00; largest |contribution| Q4 (+3.97)
- **Q6** TNF / NF-kB; IL-23 / Th17 / T-cell; Innate / microbial sensing; IL-10 / regulation
- **Q7** submission 1 rank 93; eval sets: genetics_only, kegg

#### 80. IRF1
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.55; marker_spec=3.17; pct focus=85.6% outside=69.8%; top=focus 85.6%
- **Q2** [pass] up; DE primary +0.67/+0.95 (up 4, down 0); within-CD +0.09/+0.60 (up 0, down 0); both up=0 down=0; TF up=0.60 down=0.00; footprints=3; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.73
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.885; H 0.65; A 0.99; largest |contribution| Q2 (+5.85)
- **Q6** IL-23 / Th17 / T-cell; Innate / microbial sensing; IL-10 / regulation
- **Q7** submission 1 rank 61; eval sets: genetics_only

#### 81. ICAM1
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.80; marker_spec=28.34; pct focus=85.6% outside=21.5%; top=focus 85.6%
- **Q2** [pass] up; DE primary +0.00/+0.82 (up 2, down 0); within-CD -0.07/+0.75 (up 2, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=2; LR rec=0.00 lig=0.82
- **Q3** [fail] knockout z=1.82 (pct 0.77 of screened); genetics=0.08
- **Q4** [pass] clinical=0.80 (raw 0.80); ALICAFORSEN PHASE3; tractability proxy=any drug
- **Q5** score 0.882; H 0.81; A 0.62; largest |contribution| Q4 (+4.41)
- **Q6** Leukocyte trafficking
- **Q7** submission 1 rank 18; eval sets: phase3_plus

#### 82. TNFAIP3
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.73; marker_spec=29.24; pct focus=87.1% outside=31.8%; top=focus 87.1%
- **Q2** [pass] up; DE primary -0.06/+1.10 (up 2, down 0); within-CD -0.36/+0.89 (up 1, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=2; LR rec=0.00 lig=0.00
- **Q3** [pass] knockout z=2.72 (pct 0.86 of screened); genetics=0.69
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.877; H 0.67; A 0.94; largest |contribution| Q2 (+2.71)
- **Q6** TNF / NF-kB; JAK-STAT / cytokine; Innate / microbial sensing; IL-10 / regulation
- **Q7** submission 1 rank 51; eval sets: genetics_only

#### 83. PDE4D
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.45; marker_spec=40.11; pct focus=76.8% outside=94.2%; top=Secretory 94.2%
- **Q2** [fail] down; DE primary -0.83/+0.25 (up 0, down 1); within-CD -0.87/+0.24 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.04
- **Q4** [pass] clinical=0.80 (raw 0.80); TETOMILAST PHASE3; tractability proxy=any drug
- **Q5** score 0.871; H 0.73; A 0.76; largest |contribution| Q2 (+1.24)
- **Q6** Innate / microbial sensing
- **Q7** submission 1 rank 79; eval sets: phase3_plus

#### 84. IL1R2
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.83; marker_spec=0.68; pct focus=38.5% outside=7.9%; top=focus 38.5%
- **Q2** [pass] none; DE primary -0.42/+0.28 (up 0, down 0); within-CD -0.10/+0.65 (up 1, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=1; LR rec=0.53 lig=0.00
- **Q3** [pass] not screened; genetics=0.72
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.871; H 0.64; A 0.99; largest |contribution| Q4 (+3.97)
- **Q6** no regex theme
- **Q7** submission 1 rank 99; eval sets: genetics_only

#### 85. PLAU
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.74; marker_spec=7.75; pct focus=36.8% outside=13.2%; top=focus 36.8%
- **Q2** [pass] up; DE primary +0.55/+1.35 (up 2, down 0); within-CD -0.11/+1.11 (up 1, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=2; LR rec=0.00 lig=1.35
- **Q3** [pass] knockout z=5.04 (pct 0.95 of screened); genetics=0.78
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.867; H 0.72; A 0.79; largest |contribution| Q4 (+4.41)
- **Q6** no regex theme
- **Q7** submission 1 rank 31; eval sets: genetics_only

#### 86. IFIH1
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.59; marker_spec=14.21; pct focus=66.0% outside=46.8%; top=focus 66.0%
- **Q2** [pass] up; DE primary +0.17/+0.68 (up 1, down 0); within-CD -0.19/+0.68 (up 2, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=2; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.77
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.865; H 0.65; A 0.94; largest |contribution| Q2 (+1.00)
- **Q6** TNF / NF-kB; Innate / microbial sensing
- **Q7** submission 1 rank 92; eval sets: genetics_only

#### 87. PTPRC
- **Q1** [pass] state_up_lfc=2.46; focus_spec=0.52; marker_spec=1.92; pct focus=98.5% outside=90.5%; top=focus 98.5%; marks disease state M13 S100A8/9+ FCGR3B+ CSF3R+ neutrophil-like (log2FC 2.46)
- **Q2** [pass] up; DE primary +0.00/+0.61 (up 2, down 0); within-CD -0.54/+0.71 (up 3, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.61
- **Q3** [pass] not screened; genetics=0.68
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.864; H 0.63; A 1.00; largest |contribution| Q4 (+7.70)
- **Q6** TNF / NF-kB; JAK-STAT / cytokine; IL-23 / Th17 / T-cell
- **Q7** submission 1 rank 90; eval sets: genetics_only

#### 88. SLC22A4
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.24; marker_spec=3.91; pct focus=14.4% outside=45.8%; top=Enterocyte 45.8%
- **Q2** [fail] none; DE primary +0.00/+0.24 (up 0, down 0); within-CD +0.00/+0.48 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=1; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.72
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.863; H 0.67; A 0.88; largest |contribution| Q4 (+0.68)
- **Q6** no regex theme
- **Q7** submission 1 rank 70; eval sets: genetics_only

#### 89. NCBP2
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.47; marker_spec=8.88; pct focus=42.5% outside=47.8%; top=Stem_cell 47.8%
- **Q2** [fail] none; DE primary -0.20/+0.41 (up 0, down 0); within-CD -0.16/+0.59 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=0.80 (raw 0.80); OBEFAZIMOD PHASE3; tractability proxy=any drug
- **Q5** score 0.859; H 0.72; A 0.76; largest |contribution| Q4 (+0.68)
- **Q6** no regex theme
- **Q7** not in submission 1; eval sets: phase3_plus

#### 90. IL18R1
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.30; marker_spec=8.42; pct focus=20.6% outside=47.7%; top=Myeloid 47.7%
- **Q2** [pass] up; DE primary -0.36/+0.78 (up 1, down 0); within-CD -0.26/+0.73 (up 1, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.75
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.855; H 0.65; A 0.91; largest |contribution| Q4 (+3.97)
- **Q6** TNF / NF-kB; JAK-STAT / cytokine
- **Q7** submission 1 rank 87; eval sets: genetics_only, kegg

#### 91. FUT2
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.05; marker_spec=0.49; pct focus=3.6% outside=64.5%; top=Enterocyte 64.5%
- **Q2** [fail] none; DE primary -0.32/+0.00 (up 0, down 0); within-CD -0.49/+0.00 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.84
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.845; H 0.73; A 0.70; largest |contribution| Q4 (+0.68)
- **Q6** no regex theme
- **Q7** submission 1 rank 88; eval sets: genetics_only

#### 92. STAT3
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.52; marker_spec=7.03; pct focus=89.6% outside=81.7%; top=focus 89.6%
- **Q2** [pass] up; DE primary +0.36/+0.77 (up 2, down 0); within-CD -0.05/+0.94 (up 1, down 0); both up=1 down=0; TF up=0.66 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.65
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.842; H 0.62; A 0.97; largest |contribution| Q2 (+2.85)
- **Q6** TNF / NF-kB; JAK-STAT / cytokine; IL-23 / Th17 / T-cell; Autophagy; IL-10 / regulation
- **Q7** submission 1 rank 82; eval sets: genetics_only, kegg

#### 93. PRKCB
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.59; marker_spec=20.32; pct focus=89.4% outside=62.9%; top=focus 89.4%
- **Q2** [pass] up; DE primary +0.00/+0.75 (up 2, down 0); within-CD +0.00/+0.90 (up 2, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.81
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.839; H 0.66; A 0.85; largest |contribution| Q1 (+2.06)
- **Q6** TNF / NF-kB
- **Q7** submission 1 rank 66; eval sets: genetics_only

#### 94. SOCS1
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.65; marker_spec=36.67; pct focus=48.8% outside=26.0%; top=focus 48.8%
- **Q2** [pass] up; DE primary +0.02/+1.21 (up 3, down 0); within-CD +0.23/+0.88 (up 2, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] knockout z=1.50 (pct 0.71 of screened); genetics=0.67
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.819; H 0.64; A 0.85; largest |contribution| Q1 (+1.14)
- **Q6** JAK-STAT / cytokine; IL-23 / Th17 / T-cell; IL-10 / regulation
- **Q7** submission 1 rank 56; eval sets: genetics_only

#### 95. ELANE
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.97; marker_spec=9.62; pct focus=10.0% outside=0.3%; top=focus 10.0%
- **Q2** [fail] none; DE primary +0.00/+0.27 (up 0, down 0); within-CD +0.00/+0.38 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=0.80 (raw 0.80); SIVELESTAT PHASE3; tractability proxy=any drug
- **Q5** score 0.817; H 0.73; A 0.62; largest |contribution| Q4 (+0.68)
- **Q6** Innate / microbial sensing; Leukocyte trafficking; IL-10 / regulation; Fibrosis / ECM
- **Q7** submission 1 rank 80; eval sets: phase3_plus

#### 96. CCL2
- **Q1** [pass] state_up_lfc=3.36; focus_spec=0.85; marker_spec=6.96; pct focus=26.5% outside=4.5%; top=focus 26.5%; marks disease state F2 inflammatory VCAM1+ NNMT+ CCL2+ (log2FC 3.36)
- **Q2** [pass] up; DE primary -0.32/+1.14 (up 1, down 0); within-CD -0.09/+0.90 (up 2, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=2; LR rec=0.00 lig=1.14
- **Q3** [pass] knockout z=1.92 (pct 0.78 of screened); genetics=0.76
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.813; H 0.68; A 0.73; largest |contribution| Q4 (+4.41)
- **Q6** TNF / NF-kB; JAK-STAT / cytokine; Leukocyte trafficking
- **Q7** submission 1 rank 47; eval sets: genetics_only

#### 97. LITAF
- **Q1** [pass] state_up_lfc=4.24; focus_spec=0.65; marker_spec=1.58; pct focus=94.9% outside=52.0%; top=focus 94.9%; marks disease state M13 S100A8/9+ FCGR3B+ CSF3R+ neutrophil-like (log2FC 4.24)
- **Q2** [fail] up; DE primary +0.00/+1.13 (up 1, down 0); within-CD +0.00/+0.37 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.70
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.807; H 0.58; A 0.96; largest |contribution| Q2 (+1.88)
- **Q6** TNF / NF-kB
- **Q7** submission 1 rank 91; eval sets: genetics_only

#### 98. CD274
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.90; marker_spec=24.96; pct focus=77.6% outside=9.0%; top=focus 77.6%
- **Q2** [pass] up; DE primary +0.00/+0.84 (up 3, down 0); within-CD +0.00/+0.77 (up 2, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=2; LR rec=0.00 lig=0.84
- **Q3** [pass] knockout z=0.74 (pct 0.52 of screened); genetics=0.59
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.802; H 0.58; A 0.95; largest |contribution| Q4 (+4.41)
- **Q6** TNF / NF-kB; IL-10 / regulation
- **Q7** submission 1 rank 62; eval sets: genetics_only

#### 99. S1PR5
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.03; marker_spec=0.02; pct focus=0.1% outside=2.5%; top=Mesenchymal 2.5%
- **Q2** [fail] none; DE primary +0.00/+0.00 (up 0, down 0); within-CD +0.00/+0.00 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=1.00 (raw 1.00); ETRASIMOD APPROVAL; tractability proxy=any drug
- **Q5** score 0.730; H 0.90; A 0.02; largest |contribution| Q4 (-0.76)
- **Q6** no regex theme
- **Q7** submission 1 rank 32; eval sets: approved, approved_core, phase3_plus

#### 100. PDE4C
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.55; marker_spec=0.05; pct focus=0.1% outside=0.0%; top=focus 0.1%
- **Q2** [fail] none; DE primary +0.00/+0.00 (up 0, down 0); within-CD +0.00/+0.00 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [fail] clinical=0.80 (raw 0.80); TETOMILAST PHASE3; tractability proxy=any drug; not expressed (<0.25% everywhere, genetics<0.5)
- **Q5** score 0.587; H 0.72; A 0.02; largest |contribution| Q4 (-0.76)
- **Q6** no regex theme
- **Q7** submission 1 rank 96; eval sets: phase3_plus
