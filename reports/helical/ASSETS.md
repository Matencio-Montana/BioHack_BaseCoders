# Helical assets already built: reuse them, do not redo them

**Account:** Montana's Helical account (the one holding the credits). 2.55 credits were spent on 2026-11-29, out of a balance of 33.
**How to reuse:** pass a fine-tuned model's `name` + `version` as `model` + `model_version` to `triggerEmbedding` / `triggerPerturbation`. Fetch any listed artifact with `downloadArtifact(artifact_id)` (free, and the link expires after 15 min).
**Scripts:** `src/ranking_v2/helical/` (`common.py` sets paths to `out/RankingV2/helical/`). **Small result tables:** this folder (tracked). **Large files:** `out/RankingV2/helical/` (git-ignored, on Montana's PC).

## Fine-tuned model

| Name | Version | Model id | Base | Trained on |
|---|---|---|---|---|
| `gf12L_IBD_withinCD_fibromacro_4class` | 1 | `7b393d53-4b07-4f2d-a500-c5da3a30b3ab` | `gf-12L-40M-i2048` | dataset `80ff7252…`: 4 classes, {fibro, macro} × {CD_uninflamed, CD_inflamed}; 6,100 cells from 88 CD donors (≤ 50 per donor per class); validation dataset `1a7c2f11…` (21 held-out CD donors) |

- **Settings:** 2 epochs, lr 1e-4 constant, batch 16, 2 trainable layers, weight decay 0.01, seed 42.
- **Run:** `mcp-2026-11-29T03-42-19-080Z-2ebpcs`, 5 min, 0.83 credits.
- **Weights:** they are **not downloadable** (the run has no artifacts). The model is usable on the platform only.
- **Why within-CD labels:** Healthy vs Crohn's mirrors sample series (Cramér's V 0.94), so the model only ever sees one series, and that confound cannot leak into it.

## Datasets registered on the platform

| Dataset id | Content | Local copy |
|---|---|---|
| `80ff7252-2b72-4588-9e7c-071908293c46` | fine-tune train set, 6,100 cells, raw counts, label `ft_label` | `out/RankingV2/helical/ft_train.h5ad` |
| `1a7c2f11-8cec-44dc-9ad6-d09f73497d9d` | fine-tune held-out set, 1,583 cells, 21 CD donors | `out/RankingV2/helical/ft_heldout.h5ad` |
| `a4fc26b5-97dd-40c4-85e3-2771e0d798ee` | knockout screen, 30,958 cells: held-out donors only; reference (CD_uninflamed), control (CD_inflamed), one block per knocked-out gene, 15 nulls, plus an `eval` block (held-out CD + unseen Healthy) | `out/RankingV2/helical/screen_input.h5ad` |

The donor split is in `donor_split.csv`, and the screen gene list and its generic selection rule are in `screen_genes.csv` and `runs.md`.

## Embedding runs (all succeeded)

| Run | Model | Dataset | Artifact id | Local file |
|---|---|---|---|---|
| `mcp-2026-11-29T03-50-23-912Z-659bny` | fine-tuned v1 | screen `a4fc26b5` | `45ccb958-9dbb-4b70-9589-62a13ef01266` | `emb_finetuned/gf12L_IBD_withinCD_fibromacro_4class_v1.npy` |
| `mcp-2026-11-29T03-50-24-758Z-kexaaz` | zero-shot `gf-12L-40M-i2048` | screen `a4fc26b5` | `f0b75060-5dad-423a-b07e-d99dc589bec4` | `emb_zeroshot/gf-12L-40M-i2048.npy` |
| `mcp-2026-11-29T03-58-38-690Z-bfn05x` | fine-tuned v1 | train `80ff7252` | `d318a88b-f92d-4165-959e-f63995f06169` | `emb_train_finetuned/gf12L_IBD_withinCD_fibromacro_4class_v1.npy` |
| `mcp-2026-11-29T03-58-39-544Z-o5nes2` | zero-shot `gf-12L-40M-i2048` | train `80ff7252` | `d2376bd6-2e62-4d1a-bed9-3b736f0cd885` | `emb_train_zeroshot/gf-12L-40M-i2048.npy` |

The embedding `.npy` files have no cell ids. Their rows follow the uploaded `.h5ad` order: 30,958 × 512 for the screen and 6,100 × 512 for the train set.

## Results (`model_quality.csv`, `ko_scores*.csv`, `model_agreement.csv`)

**Q1: does the model see inflammation, not series?**

This is the clean test: centroids or a logistic model are fitted on train donors and scored on 21 unseen CD donors (`04_heldout_eval.py`).

| | Fine-tuned (fibro / macro) | Zero-shot (fibro / macro) |
|---|---|---|
| Cell AUC, inflamed vs uninflamed (centred centroids / logistic) | **0.60** / 0.60 | 0.55 / 0.58 |
| Donor-level AUC (best method) | **0.68** / 0.67 | 0.62 / 0.62 |
| Healthy cells nearer the uninflamed centroid | 72% / 85% | 75% / 78% |

Fine-tuning gives a **modest gain**. The within-CD axis places healthy donors on the uninflamed side, so it captures **inflammation, not sample series** (the confound test passes). The earlier figure of 0.51 came from a biased leave-one-donor-out test run inside the 21 held-out donors; use the table above instead.

**Q3: in-silico knockout**

The axis runs from inflamed to uninflamed. Scores are averaged per donor, then turned into z against 15 expression-matched nulls.

| | Fibroblasts | Macrophages |
|---|---|---|
| Rule-selected genes with z > 2 (fine-tuned) | **41 / 118** | 4 / 119 |
| Nulls with z > 2 | 0 / 15 | 0 / 15 |
| Agreement with zero-shot (Spearman) | 0.64 (33 genes z > 2 in both) | 0.24 |
| Positive controls, mean z (reported only) | 2.8 | 0.7 |

- **Top fibroblast genes:** GBP1, C1S, CXCL1, **OSMR (z 6.7)**, IFITM3, HIF1A.
- **For a feature table:** use only (gene, cell type) pairs whose `source` in `screen_genes.csv` is `de` or `progeny`. Positive controls were added because they are known targets; using them would leak the label.

## What is still worth running (not done yet)

- **scGPT** (`scgpt`, about 0.4 + 8e-6 credits per cell) on the same screen dataset `a4fc26b5`, for a second-model consensus on the knockout: about 0.65 credits.
- **A screen for more genes or more cells per gene** with the fine-tuned model, to reduce low-power genes. Build it with `02_build_screen.py`, then register and embed it.
