# Helical runs (ranking v2, within-CD track)

Account balance at start: 33 credits. Track cap: 20 credits.
Prices from `listModels`: gf-12L-40M-i2048 = 0.3 credits/job + 7e-6 credits/cell (fine-tune: 6 passes per epoch per training cell, plus 1 pass per epoch per validation cell).

## Datasets

| dataset id | name | cells | content |
|---|---|---|---|
| 80ff7252-2b72-4588-9e7c-071908293c46 | ibd_ti_withinCD_ft_train_fibro_macro_v2 | 6100 | CD train donors (88), label `ft_label` = {fibro,macro} x {uninflamed,inflamed}, <= 50 cells per donor per class, raw counts |
| 1a7c2f11-8cec-44dc-9ad6-d09f73497d9d | ibd_ti_withinCD_ft_heldout_fibro_macro_v2 | 1583 | held-out CD donors (21 = 20% per donor-condition stratum, seed 0), same capping |
| a4fc26b5-97dd-40c4-85e3-2771e0d798ee | ibd_ti_withinCD_ko_screen_heldout_v2 | 30958 | `screen_input.h5ad`: knockout screen + eval block, held-out donors only (parent 1a7c2f11) |

Donor split: `donor_split.csv`. Every CD donor has only one condition (no donor contributes both uninflamed and inflamed cells), so the held-out split is by donor within each condition.

## Runs

| # | run id | type | model | dataset | n cells (quoted) | credits est. | credits charged | settings | state |
|---|---|---|---|---|---|---|---|---|---|
| 1 | mcp-2026-11-29T03-42-19-080Z-2ebpcs (confirmation 4147702f) | finetuning | gf-12L-40M-i2048 -> `gf12L_IBD_withinCD_fibromacro_4class` | train 80ff7252, val 1a7c2f11 | 76366 cell-passes (6100 x 6 x 2 + 1583 x 2) | 0.8346 (quote) | 0.8346 (charged at start) | label ft_label (4 classes), epochs 2, lr 1e-4 constant, batch 16, 2 trainable layers, weight decay 0.01, seed 42 | succeeded 04:47 clock (5 min); registered as `gf12L_IBD_withinCD_fibromacro_4class` v1 (model id 7b393d53); no artifacts (no metrics file) |
| 2 | mcp-2026-11-29T03-50-23-912Z-659bny (confirmation 21c1fa9e) | embedding | `gf12L_IBD_withinCD_fibromacro_4class` v1 (fine-tuned) | a4fc26b5 | 30958 | 0.5168 (quote) | 0.5168 (charged at start) | default embedding settings | succeeded 04:55 clock (4 min); artifact .npy 30958 x 512, no cell ids (rows assumed in file order) |
| 3 | mcp-2026-11-29T03-50-24-758Z-kexaaz (confirmation 53a07c09) | embedding | gf-12L-40M-i2048 (zero-shot) | a4fc26b5 | 30958 | 0.5168 (quote) | 0.5168 (charged at start) | default embedding settings | succeeded 04:55 clock (4 min); artifact .npy 30958 x 512, no cell ids (rows assumed in file order) |
| 4 | mcp-2026-11-29T03-58-38-690Z-bfn05x (confirmation 4a024e91) | embedding | `gf12L_IBD_withinCD_fibromacro_4class` v1 (fine-tuned) | 80ff7252 (train set) | 6100 | 0.3427 (quote) | 0.3427 (charged at start) | default; purpose: train-donor centroids / classifier for a true held-out-donor test (LODO within 21 held-out donors is biased when donor effect dominates) | running (approved 04:58 clock) |
| 5 | mcp-2026-11-29T03-58-39-544Z-o5nes2 (confirmation dfa87097) | embedding | gf-12L-40M-i2048 (zero-shot) | 80ff7252 (train set) | 6100 | 0.3427 (quote) | 0.3427 (charged at start) | same purpose, zero-shot baseline | running (approved 04:58 clock) |

Running credit total (charged or committed): 2.55 (0.8346 + 2 x 0.5168 + 2 x 0.3427)

## Knockout screen: candidate rule (generic, written before scoring)

Per cell type (fibro = `Fibroblasts` DE group; macro = `Macrophages_CD163_hi`, `Macrophages_CD163_lo`, `Macrophages_ITGA4`, plus `Macrophages_all` only for genes also primary-UP in a subtype):
1. DE rule: UP in both contrasts of the same group: CD_inflamed_vs_Healthy padj < 0.05, log2FC > 0, `replicates` True; AND CD_inflamed_vs_CD_uninflamed padj < 0.1, log2FC > 0. Drop `stress_gene`, any `exclude_reason`, and (fibroblasts only) `ambient_suspect` in either table.
2. PLUS PROGENy: genes in the top 50 by |weight| of the JAK-STAT, NFkB or TNFa footprints (`q3_progeny_net.csv`) present in the focus data (105 of 107 genes).
3. AND detected (raw count > 0) in >= 10% of CD_inflamed cells of that cell type (QC'd cells, up to 3000 sampled).
4. If more than 120 per cell type, keep the 120 strongest by `std_effect` (max over the cell type's groups, primary contrast; PROGENy-only genes use the primary-contrast std_effect of Fibroblasts / Macrophages_all).
Result: fibro 120 (116 pass the DE rule, 4 PROGENy-only; 26 of the 120 are PROGENy footprint genes; 286 passed detection), macro 120 (117 DE rule, 3 PROGENy-only; 15 PROGENy footprint genes; 646 passed detection); 219 unique genes, 240 gene x cell-type pairs. PROGENy-only genes mostly fall below the std_effect cut.
Positive controls TNF, JAK1, OSMR, IL23A, IL1B, TNFSF15 added in both cell types when not already selected (5 per cell type; flagged, never used to choose settings).
Nulls: 15 random genes, detected >= 10% in inflamed cells of both cell types, not a candidate, not primary-UP in any group, not on the MT/ribo/Ig/Hb/lncRNA exclusion list, matched to the candidates' detection-rate quantiles (5 closest, random pick, seed 0); knocked out in both cell types (`null_<gene>`).
Cells (`screen_input.h5ad`, 30,958 cells): held-out donors only (never seen in fine-tuning). Per cell type: reference = 150 CD_uninflamed cells (9 donors, round-robin balanced), control = 100 CD_inflamed cells (12 donors, balanced); each perturbation = copy of the 100 control cells with that gene's raw counts set to 0. Plus an `eval` block (2,458 unedited cells: held-out CD donors + 40 random Healthy donors, <= 30 per donor x compartment x condition) for the confound test.
Scoring (`03_score.py`, logic of `score_knockouts.py`): axis = uninflamed centroid - inflamed centroid (centroids = mean of per-donor means); per edited cell, shift = (edited - same cell unedited) . axis; only cells expressing the gene before the edit; shift averaged per donor, then across donors; ko_z = (shift - mean null) / sd null within cell type; same for `direction` (cosine of the move with the axis) -> z_direction; low_power when < 10 expressing cells. Artifact filter (from `rank_perturbations.py`): fixed list B2M, FTH1, SAT1, ACTB, FTL, TMSB4X, S100A11, or expressed in >= 85% of control cells with mean move > 3x the median null move (the original absolute 0.4 threshold was for zero-shot space).
