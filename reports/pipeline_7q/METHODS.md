# v2 seven-question pipeline: methods, and how to mix it with your model

Sunday 29 Nov 2026, branch `montana/pipeline-7-questions`. Every number here comes from `out/pipeline/` (run of `src/pipeline/run_7q.py` and `report_7q.py`).

## 1. Files

| File | What it is |
|---|---|
| `out/pipeline/v2_gene_scores_for_mixing.csv` | **Use this one to mix.** All 35,121 genes, one row each: score, its two blocks H and A, the evidence, the filters and the per-question flags (columns in section 2) |
| `submissions/submission_v2_anchored.csv` | Our recommended top 100 (`rank,gene`) |
| `reports/pipeline_7q/rationale.md` | Half-page rationale (445 words), structured by the seven questions |
| `out/pipeline/report.md` | Full evaluation: AUROC, ablations, head-to-head, sensitivity, movement vs Open Targets, swaps, GO enrichment |
| `reports/pipeline_7q/cards.md` / `cards.csv` | One Q1–Q7 evidence card per top-100 gene |
| `reports/pipeline_7q/example_target.md` | OSMR (automatic pick) and NFKBIA (runner-up), numbers only |
| `out/pipeline/CHANGELOG.md` | Choices made during the run and deviations from the plan |

## 2. How to mix it with your model (read this first)

1. **Fuse full rankings, not top-100 lists.** In rank fusion, a gene outside a top 100 carries no information. Use `rank_score` or `rank_A` from the full table.
2. **Do not count Open Targets twice.** Our `score` is built from two blocks:
   - `H` = human evidence from Open Targets + Amass trials: clinical, genetics, animal, literature.
   - `A` = what the atlas and the foundation model add.

   If your model already uses Open Targets, fuse your prediction with our **`A`** (or `rank_A`), then add human evidence once. Fusing our `score` with an Open Targets-based score counts Open Targets twice.
3. **Scales:**
   - `A`: a percentile in [0, 1] of the out-of-fold logistic probability, over all genes.
   - `p_logistic`: not calibrated, because the classes were balanced.
   - `H`: in [0, 1].
   - `score`: not a probability; its range is about −0.2 to 1.2.
4. **Filters worth applying to any mix:**
   - `hard_exclude`: artefact patterns (mitochondrial, ribosomal, immunoglobulin, haemoglobin, unannotated/ncRNA, epithelial ambient).
   - `not_expressed`: < 0.25% of cells in every compartment and genetics < 0.5.

   `fails_corroboration` is our stricter rule, so apply it only if you agree with it. Only 608 genes are `eligible`, i.e. pass all three filters.
5. **Circularity:**
   - `label` marks our 93 training genes (clinical ≥ Phase 2 after the class rule). Their `A` is cross-fitted: each was scored by a model that never saw its label.
   - Any recall measured on clinical targets is still partly circular through `H`.
6. **IDs:** `gene` is the atlas symbol. `ensembl_id` comes from Open Targets; 12,087 genes have one.

**Columns:**
- Ranks and scores: `rank_score, rank_A, score, H, A, A_spread, p_logistic, label`.
- Human evidence: `c_clinical, c_genetics, c_animal, c_literature, clinical_negative, drug, stage`.
- Knockout: `ko_z, ko_pct, ko_screened`.
- Per question: `contrib_q1..q4` (logit units), `q1_pass..q4_pass`.
- Filters and lists: `hard_exclude, not_expressed, fails_corroboration, eligible, in_submission1, rank_anchored`.

## 3. Inputs

**Atlas.** IBDverse terminal-ileum atlas (300k cells), opened read-only. The focus cell types are fibroblasts and macrophages.

**Expression (DE).**
- Method: donor-level pseudobulk DESeq2 (`src/ranking/10_pseudobulk_de.py`), run on fibroblasts and three macrophage subtypes.
- Contrast 1: Crohn's-inflamed vs healthy, padj < 0.05.
- Contrast 2: Crohn's-inflamed vs Crohn's-uninflamed, padj < 0.1. Monocyte groups are tested in this contrast only.
- Masked genes get no DE credit: stress genes, flagged exclusions, and fibroblast genes suspected to be ambient RNA.

**Other atlas tables.** EDA substate tables, PROGENy pathways and CollecTRI regulators (`out/DataAnalysis/`). Ligand–receptor pairs from OmniPath (`out/RankingV2/cache/`).

**Human evidence.**
- Open Targets 26.09 plus Amass IBD trials (`results/prior_evidence/v2/prior_targets_v2.csv`).
- ChEMBL ATC classes of each drug.

**Helical.** Geneformer fine-tuned within Crohn's, and an in-silico knockout screen (`reports/helical/ASSETS.md`).

**Upstream scripts** (`src/ranking_v2/`):
- `05_annotations.py`
- `10_features.py`, which writes `features.csv` (36 atlas/model features)
- `15_human_evidence.py`, which builds `H` and applies the class and complex rules
- `helical/`

## 4. The seven questions, as built

**Q1. Where is the disease?**
- **Disease states, chosen by rule.** A substate is disease-enriched if its donor-level share rises in both contrasts: Healthy vs CD-inflamed, and CD-uninflamed vs CD-inflamed. The rule selects five states:
  - fibroblasts F2 (VCAM1+ CCL2+), F3 (MMP1/3+) and F12 (C3+);
  - myeloid M6 (FCN1+ monocyte-derived) and M13 (neutrophil-like).
- **Features:** the disease-state log2FC and specificity against the atlas compartments.
- **Pass:** state log2FC > 0 and expressed.

**Q2. What changes?**
- **Features:**
  - signed DE in both contrasts (direction is kept, not filtered);
  - TF activity (CollecTRI) and active-pathway footprints (PROGENy);
  - ligand and receptor scores (OmniPath pairs crossed with DE).
- **Pass, any of:**
  - up in both contrasts;
  - up in at least 2 groups;
  - an active TF;
  - a ligand–receptor score.

**Q3. What drives it?**
- **Knockout score:** knockout z from the within-CD fine-tuned Geneformer.
  - Screen: 219 rule-selected genes, scored against 15 expression-matched nulls, averaged per donor.
  - Only (gene, cell type) pairs from the DE/PROGENy rules are used, never positive controls.
  - Low-power and artefact genes get 0.
- **Bounding:** the score is used as `ko_pct`, the percentile among the 215 genes with a usable score; unscreened genes get 0.
- **Genetics:** Open Targets genetics `c_genetics`.
- **Pass:** knockout z > 2 or genetics ≥ 0.5.

**Q4. Is it targetable and safe?**
- **Therapeutic-class rule:** clinical credit counts only for drugs in the ATC classes of approved IBD drugs. This removes 81 co-medication links (caffeine, laxatives, PPIs, statins, NSAIDs, …) without any hand-written list.
- **Complex rule:** drugs acting on multi-subunit complexes give half credit (thalidomide → CRBN, CUL4A, DDB1, RBX1).
- **Negative evidence:** `clinical_negative` is set for IL17A and IL17RA. This is the one hand-coded flag: IL-17 blockade worsened Crohn's.
- **Artefacts and expression:** artefact patterns and `not_expressed` remove genes.
- **Tractability:** no tractability data is available, so "has any drug at any stage" is used as a stated proxy.
- **Pass:** not an artefact, expressed, and no negative evidence.

The `q1_score`…`q4_score` columns are descriptive. Only `H` and `A` enter the final score.

**Q5. How to rank?**
- **Labels:** `c_clinical` ≥ 0.45 (Phase 2 or later after the class rule), which gives 93 genes.
- **Features:** the 36 atlas/model columns, with no Open Targets field. They are grouped by question:
  - Q1: specificity and disease state;
  - Q2: DE, regulators and ligand–receptor scores;
  - Q3: `ko_pct` and `ko_screened`;
  - Q4: `is_ligand`, `is_receptor` and `gene_filter_keep`.
- **Model:** L2 logistic regression (C = 0.1, balanced classes, standardised features), cross-fitted with 5 folds × 20 seeds.
  - `A` = percentile rank of the mean out-of-fold probability.
  - `A_spread` = its standard deviation across seeds.
- **Score:** `H = 1 − Π(1 − w·e)` with weights clinical 0.9, genetics 0.8, animal 0.2 and literature 0.2. Then:
  ```
  score = H·(0.8 + 0.4·A) + 0.3·A·(1 − H) − 0.2·clinical_negative
  ```
  - A moves a gene with strong human evidence by at most ±20% and cannot evict it.
  - A is the only way into the list for genes with weak human evidence.
- **Per-question contributions:** full-data coefficient × standardised feature, summed per question group.
- **Corroboration:** a gene with clinical < 0.45, genetics < 0.5 and H < 0.5 needs at least 2 of 4 data families (DE, disease state, regulator/ligand–receptor, knockout z > 2).

**Q6. Is the list complete?**
- **Free list:**
  - It guarantees a slot to the 37 eligible genes with clinical ≥ 0.8 (approved or Phase 3).
  - It then takes the top genes by score among the 608 eligible genes.
  - A guarded diversity step (MMR, λ 0.8) may only swap genes with H < 0.5 at ranks 61–100. There were 0 such slots.
- **Theme check:** we counted genes per IBD theme with a regex over GO BP term names. Every theme has ≥ 5 genes, so nothing was added.
- **Enrichment:** offline GO BP enrichment of each list against the 25,848 expressed genes.

**Anchored list (recommended).**
- It starts from submission 1's 100 genes.
- **Outgoing candidates:** genes among submission 1's 30 lowest v2 scores, never an approved or Phase 3 gene.
- **Incoming candidates:** genes from the free top 100 that pass Q4, approved or Phase 3 genes first (rule added during the run, logged in the CHANGELOG).
- **Swap rule:** a swap happens only if the score gain is > 0.05, with at most 10 swaps. The final 100 are ordered by v2 score.
- **The 10 swaps:**
  - In: IMPDH1, NCBP2, EGFR, SH2B3, IRF5, IRF8, ALOX5AP, IFNG, CIITA, PDGFB.
  - Out: CXCL1, STAT1, IL13, PTPN2, TNFSF11, IL1B, IL27, RIPK2, CUL1, IL7R.

**Q7. Can we show it?** The evaluation sets are read only by the report: approved IBD targets, Phase 3+, genetics-only genes and KEGG hsa05321. The decision rule (`src/ranking_v2/compare.py`) was fixed before the run:
- submit the anchored list if it loses at most 1 gene on approved, Phase 3+ and genetics-only, and does not lower NDCG;
- submit the free list instead only if it beats the anchored list on two of these and loses on none.

## 5. Results

| List | Overlap with sub. 1 | Approved | Phase 3+ | Genetics-only | KEGG | Approved NDCG |
|---|---|---|---|---|---|---|
| Submission 1 | 100 | 17 | 37 | 50 | 18 | 0.732 |
| **Anchored** | 90 | 18 | 38 | 50 | 16 | 0.813 |
| Free | 78 | 18 | 37 | 51 | 16 | 0.813 |
| Sub. 1 reordered | 100 | 17 | 37 | 50 | 18 | 0.792 |

**Model quality:**
- Out-of-fold AUROC on clinical labels is 0.842 (20 seeds). With DE features only it is 0.718.
- A on KEGG genes that are not labels scores 0.858, against 0.5 for random.

**Sensitivity:** all eight constants were multiplied by U(0.5, 1.5), over 1,000 draws. The unconstrained top 100 keeps a median 83 genes (5th percentile 65), and 32 genes stay in ≥ 95% of draws.

## 6. Limits, and what was not built

**Limits:**
- **A alone is weaker than Open Targets.** On the same KEGG test, H scores 0.954 and A 0.858. Most of A's weight is on expression breadth, compartment and receptor/ligand status.
- **The knockout gets a small negative weight in A:** `ko_pct` −0.288, `ko_screened` +0.365. Only 215 genes have a usable knockout score.
- **Two question groups hurt label recovery.** Dropping Q1 or Q2 features raises the training AUROC (0.863 and 0.872, against 0.842). They still reorder genes, but they do not help recover labels.
- **No gene enters without human evidence.** All 100 anchored genes have H ≥ 0.5, so the list has no data-only novel genes.
- **OSMR does not depend on fine-tuning.** Zero-shot Geneformer also recovers it (z 6.5, against 6.7 fine-tuned).

**Planned but not built today:**
- LIANA;
- the `config.yaml` refactor (constants are at the top of each script);
- `chip_version` in the DESeq2 design;
- DE in non-focus compartments;
- a new knockout screen and the scGPT second-model consensus;
- a generic stop-reason rule (so IL-17 stays hand-coded);
- real tractability data;
- LightGBM and SHAP (skipped by design: LightGBM overfit the 93 labels).

## 7. Reproduce (from the repo root, `.venv` active)

```
python src/pipeline/run_7q.py                 # Q1-Q5 tables, scores, three lists (~2 min, CPU)
python src/pipeline/report_7q.py              # Q6-Q7 report, cards, example target
python src/pipeline/export_for_mixing.py      # slim all-gene table for mixing
python src/ranking_v2/compare.py --submitted Submission_1_actually_submited.csv --v2 submissions/submission_v2_anchored.csv
```

These need the git-ignored inputs on Montana's PC: `out/RankingV2/`, `out/Ranking/`, `out/DataAnalysis/` and `results/prior_evidence/v2/`.
