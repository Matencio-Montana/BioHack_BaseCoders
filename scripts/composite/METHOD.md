> Method write-up by the teammate who built this list, copied unchanged from their hand-over folder.
> Paths such as `~/biohack_out/`, `~/Desktop/` and `~/helical-env` are from their laptop: in this repo the outputs go to `results/composite/`, and the commands are in `PIPELINE.md` ("The composite list").
> `SUBMISSION_FINAL_top100.csv` is tracked here as `top 100s/geneformer_top100.csv`.

# README: how `SUBMISSION_FINAL_top100.csv` was produced

**File.** `~/Desktop/SUBMISSION_FINAL_top100.csv` (identical copy:
`~/biohack_out/submission_top100_v5_ot_finetuned_2screens.csv`). 100 rows, columns `rank,gene`.

**One-line method.** Genes are ranked by a weighted evidence score. The score combines
donor-level differential expression in inflamed fibroblasts and macrophages (40%), Open Targets
human genetic and clinical evidence (45%), an in-silico knockout score from a fine-tuned
Geneformer model (10%, boost-only) and druggability (5%).

---

## 0. Inputs
| Input | Details |
|---|---|
| Atlas | `~/Desktop/IBDverse_TI_atlas_300k_cells.h5ad`: 300,000 cells × 33,538 genes, raw counts, terminal ileum |
| Conditions | Healthy (232 donors), CD_uninflamed (47), CD_inflamed (64), from `obs['condition']` |
| Focus cells | **fibroblast** = `Fibroblasts`; **macrophage** = 4 `Macrophages …` labels; **monocyte** = 2 `Monocytes …` labels |
| Human evidence | Open Targets Platform API, downloaded 28 Nov 2026 |
| Foundation model | Helical platform, Geneformer `gf-12L-40M-i2048`, fine-tuned (§4) |
| Environment | `~/helical-env` (Python 3.13; anndata, numpy, pandas, scipy) |

## 1. Pseudobulk aggregation (`bio_hack.py`)
- The atlas is streamed in 20,000-cell chunks.
- Raw counts are summed per **cell group × condition × donor**. Pseudobulks with < 20 cells are dropped.
- Mean CPM is computed per cell label for all 57 labels. This is used for specificity.
- Cached in `biohack_out/pseudobulk.pkl`.

## 2. Differential expression (`bio_hack.py`)
- Normalisation: log2(CPM + 1) per pseudobulk.
- Genes are kept if log2CPM > 1 in ≥ 25% of donors in either group.
- Test: Welch t-test per gene. Benjamini–Hochberg FDR (`scipy.stats.false_discovery_control`).
- Contrasts and donors (inflamed vs control):

| Group | CD_inflamed vs Healthy | CD_inflamed vs CD_uninflamed |
|---|---|---|
| fibroblast | 33 vs 59 (710 genes FDR < 0.05) | 33 vs 22 |
| macrophage | 63 vs 203 (6,180 genes) | 63 vs 47 |
| monocyte | 39 vs 5 (1,347 genes) | 39 vs 10 |

- Output: `biohack_out/pseudobulk_de.csv`.

## 3. Human evidence (`fetch_opentargets.py`)
- Open Targets associations for Crohn disease (MONDO_0005011), IBD (MONDO_0005265) and
  ulcerative colitis (MONDO_0005101). For each gene and evidence type, the maximum across the three is kept. That gives 12,144 genes.
- Output: `biohack_out/ot_scores.csv`.
- Merged in `bio_hack.py` with small curated lists (`GWAS`, `CLINICAL`), down-weighted by 0.8 and 0.9.
  They add recent trial targets missing from Open Targets (e.g. TNFSF15, OSM):
  - **genetic** = max(OT genetic_association, OT genetic_literature, 0.8 × curated GWAS)
  - **clinical** = max(OT clinical, 0.9 × curated clinical)
  - **experimental** = OT animal_model; **literature** = OT literature

## 4. Foundation-model knockout screen
**4a. Candidates and cells** (`fm_prep.py`, `fm_build.py`, `fm_build2.py`)
- Candidates come from the earlier DE + prior ranking (v1). They must be detected in ≥ 10% of the inflamed cells of that type.
- Per cell type, the cells are:
  - **reference:** healthy cells, unedited (150 fibroblasts / 200 macrophages)
  - **control:** 100 inflamed cells, unedited, balanced across labels
  - **knockouts:** one copy of the control cells per gene, with that gene's raw counts set to **0**
- Controls in every screen:
  - **6 positive controls:** TNF, JAK1, OSMR, IL23A, IL1B, TNFSF15
  - **15 null genes:** random genes matched on detection rate, labelled `null_<gene>`
- Screens:

| Screen | Genes per cell type | Cells | Helical dataset |
|---|---|---|---|
| 1 | 110 candidates + 6 positives + 15 nulls | 26,750 | `ibd_ti_fibro_macro_knockout_screen_v1` |
| 2 | next 150 candidates + the same 21 controls, same reference/control cells | 34,750 | `ibd_ti_fibro_macro_knockout_screen_v2` |

**4b. Fine-tuning** (`fm_finetune_prep.py` → Helical run `mcp-2026-11-28T17-47-37-191Z-d5cp8k`)
- Label `state_label` with 4 classes: fibroblast/macrophage × Healthy/Inflamed.
- Training data: 5,999 cells from 232 donors. Validation: 1,285 cells from 58 **held-out donors**. **No screen cells were used.**
- Settings: Geneformer `gf-12L-40M-i2048`, 1 epoch, learning rate 1e-4, batch size 16, 2 trainable layers,
  constant schedule, weight decay 0.01, seed 42.
- Registered as `gf12L_ibd_fibro_macro_state` v1.

**4c. Embedding.** Both screens were embedded with the fine-tuned model:
- screen 1: `mcp-2026-11-28T17-53-51-188Z-j6dmzs`
- screen 2: `mcp-2026-11-28T18-13-04-066Z-ir3o31`

Each output is 512 dimensions, one row per cell. The rows are assumed to follow the uploaded file's order, since the row counts match. The shared controls reproduced identically across both screens.

**4d. Scoring** (`fm_embed_score.py`), per cell type, using cosine distance:
1. `H` = the centroid of the reference cells.
2. For each control cell: `shift = (d(control, H) − d(KO, H)) / d(control, H)`.
3. Gene score = the mean shift over control cells that **express** the gene. This gives a **z-score vs the null genes**.
4. **Identity check:** ≥ 90% of KO cells must stay nearest their own cell-type centroid.
5. Per gene, keep the best z across cell types. Positive controls are averaged across screens.

Result: z-scores for 389 genes, in `biohack_out/fm_scores.csv`.

**Model quality** (nearest-centroid separation of healthy vs inflamed, and the positive-control mean z):

| Model | Separation (fibroblast / macrophage) | Positive-control mean z (fibroblast / macrophage) |
|---|---|---|
| Geneformer, zero-shot (not used) | 0.66 / 0.59 | −0.44 / −0.06 |
| scGPT, zero-shot (not used) | 0.64 / 0.67 | 0.05 / 0.52 |
| **Geneformer, fine-tuned (used)** | **0.77 / 0.63** | **1.53 / 0.76** |

## 5. Scoring and ranking (`bio_hack.py`)
**Components**, each scaled 0–1:
- **DE:** only positive t-statistics count (up-regulated genes). They are percentile-ranked **within each cell group**, with weights fibroblast 1.0, macrophage 1.0, monocyte 0.7. A gene takes its maximum over groups, which is then percentile-ranked across genes.
- **Specificity:** max mean CPM in the focus labels ÷ mean CPM across all 57 labels, percentile-ranked.
- **Tractable:** 1 if the gene name matches a druggable family pattern (receptors, kinases, cytokines, integrins, proteases…).
- **Model:** the percentile of the knockout z among the 389 screened genes.

| Component | Weight |
|---|---|
| DE inflamed vs healthy | 0.25 |
| DE inflamed vs uninflamed | 0.08 |
| Specificity | 0.07 |
| Genetic | 0.17 |
| Clinical | 0.17 |
| Animal model | 0.06 |
| Literature | 0.05 |
| Tractable | 0.05 |
| Knockout model | 0.10 |

**Rules:**
- **Untested genes:** genes with no knockout score are scored on the other components. Weights are renormalised per gene.
- **Boost-only:** if genetic or clinical ≥ 0.5 and the model percentile is < 0.5, the model term is ignored.
- **Exclusions:**
  - ribosomal (RPL/RPS/MRP), mitochondrial (MT-), Ig/TCR, histone, lncRNA/LINC/ENSG/antisense
  - housekeeping and dissociation-stress genes (e.g. ACTB, GAPDH, FOS, JUN, HSPA1A)
  - **IL17A and IL17RA**, because their blockade worsened Crohn's disease in trials
- **Evidence filter:** a gene must be significantly up (inflamed vs healthy, FDR < 0.05, log2FC > 0.5) or have
  genetic or clinical evidence > 0.3.
- **Sort** by score and take the top 100.

**Command:**
```bash
USE_FM=1 TAG=v5_ot_finetuned_2screens ~/helical-env/bin/python ~/bio_hack.py
```
The output was then copied to `SUBMISSION_FINAL_top100.csv`.

## 6. Result
- **Top 10:** JAK2, CD40, OSMR, TNF, RIPK2, IL6ST, CD274, IL7R, MMP9, ITGAL.
- 42 fibroblast-led and 58 macrophage-led genes.
- 74/100 have a knockout score. 83/100 are significantly up in the data.
- 19 IBD drug targets (OT clinical ≥ 0.5) and 64 genetic hits (OT genetic ≥ 0.5).
- All 13 IBD pathways checked are covered. Fibrosis is the weakest (4/12).
- Format checked: 100 unique genes, ranks 1–100, no blanks, no excluded genes.

## 7. Checks (no access to the hidden list)
**Leave-one-evidence-out** (`eval_method.py`): hide one evidence type, rank without it, and count the hidden targets in the top 100.

| Method | Hidden drug targets found (/43 expressed) | Hidden genetic targets found (/299) |
|---|---|---|
| Plain DE (rank by t) | 3 | 6 |
| Our data processing only | 7 | 18 |
| Full method minus the hidden evidence | 8 | 24 |

- The knockout model alone gives AUC 0.55 (clinical) and 0.58 (genetic) among screened genes, only slightly better than random. That's why it has 10% weight and can only boost.

**Version history:**
- v1: memory-based priors (11 drug targets)
- v2: base models, rejected because they demoted IL23A and other proven targets
- v3: Open Targets (19)
- v4: + fine-tuned model
- **v5: + screen 2 (final)**

## 8. Limitations
- The model's signal is modest, especially in macrophages, and it does not recover TNF or OSMR.
- Knockout z-scores use 15 nulls and no multiple-testing correction. They are a ranking signal, not significance.
- The DE step uses a Welch t-test without covariates, not DESeq2.
- Targets not expressed in fibroblasts or macrophages (e.g. IL12B, ITGB7, S1PR1, MADCAM1) are excluded by design.
  A teammate's list (Montana) keeps them and contains 31 vs 19 IBD drug targets.
- The druggability flag is a name heuristic.

## 9. Files and cost
- **Scripts (`~/`):**
  - `bio_hack.py`, `fetch_opentargets.py`
  - `fm_prep.py`, `fm_build.py`, `fm_build2.py`, `fm_finetune_prep.py`
  - `fm_embed_score.py`, `eval_method.py`
- **Outputs (`~/biohack_out/`):**
  - `all_scores_v5_ot_finetuned_2screens.csv`: every score component per gene
  - `pseudobulk_de.csv`, `ot_scores.csv`
  - `fm_scores.csv`, `fm_report_s1.csv`, `fm_report_s2.csv`
  - embeddings `emb_s*_*.npy`
- **Helical credits:** 2.69 of 5 used. 2.31 remain.
