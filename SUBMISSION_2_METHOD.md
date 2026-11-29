# Submission 2: the final combination of all team methods

Base Coders, Imperial BioHack x Helical, IBD track, 29 Nov 2026.

- **List to submit:** `top 100s/Submission_2_final.csv` (100 rows, `rank,gene`).
- **Rationale to submit:** `SUBMISSION_2_RATIONALE.md`.
- **Code:** `python scripts/final_combination.py` (about 10 seconds, CPU). It writes the list, `results/final/report.md` (every number below), `results/final/Submission_2_final_evidence.csv` (one row per submitted gene with each evidence score) and `results/final/final_all_genes.csv` (all genes).

## 1. What goes in

| Input | What it is | How it is used |
|---|---|---|
| `submission_v2_anchored_Montana.csv` | pipeline v2 anchored top 100 | the starting list |
| `v2_gene_scores_for_mixing_Montana.csv` | pipeline v2 table, all genes: human evidence `H`, atlas block `A`, filters | `H`, `A`, artefact and eligibility flags |
| `prior_targets_v2.csv` | Open Targets 26.09 + Amass trials | **only through `H`** (it is the source of `H`), and to define the evaluation sets |
| `ml_data_score.csv` | teammate's out-of-fold classifier on single-cell features (15,121 genes) | atlas line `ml` |
| `baseline_ranked_all.csv` | donor pseudobulk DESeq2, inflamed fibroblasts and macrophages (1,490 genes) | atlas line `de` (stress genes get 0) |
| `geneformer_top100.csv` | teammate's composite: DE 40%, Open Targets 45%, Geneformer knockout 10%, druggability 5% | atlas line `composite`, discounted for its Open Targets share |
| `model_top100.csv` | Geneformer in-silico knockout top 100 | atlas line `fm_ko` |
| `results/lr/lr_gene_support.csv` | ligand-receptor step (LIANA consensus pairs x DE, permutation null) | atlas line `lr` |
| `results/expression_filter/detection.csv` | % of cells expressing each gene, per atlas cell type | gene rule 1 |

`submission_v1_Montana.csv` is not used.

## 2. The score

Every atlas gene gets one score. The form is pipeline v2's, unchanged:

```
S = H · (0.8 + 0.4 · A*) + 0.3 · A* · (1 − H) − 0.2 · clinical_negative
```

- `H` in [0, 1] is the human evidence: `H = 1 − Π(1 − w·e)` over clinical (w 0.9), genetics (0.8), animal (0.2) and literature (0.2), after the drug-class rule (v2 guide, Q4 and Q5).
- `A*` in [0, 1] is new. It is the consensus of six atlas and model evidence lines:

```
A* = Σ_i w_i · s_i / Σ_i w_i        (a line with no score for a gene is left out of both sums)
w_i = max(AUROC_i − 0.5, 0) · independence_i
```

- `s_i` in [0, 1] is the gene's score on line i:
  - `A_v2` and `ml`: the percentile the model gives the gene.
  - `de`, `composite`, `fm_ko`: `1 − (rank − 1) / list length`; 0 if the gene is not in the list.
  - `lr`: best pair score / largest pair score, for genes in a pair with p < 0.05 against the permutation null and themselves up in inflamed cells; 0 otherwise.
- `AUROC_i` is how well line i alone separates the 93 clinical-stage targets (v2 labels, Phase 2 or later) from the other atlas-expressed genes. It is measured by the script, not chosen.
- `independence_i` is the share of the line that is not Open Targets: 0.55 for the composite list (45% of its score is Open Targets), 1 for the others.

**Weights as measured on this run:**

| Line | Genes with a score | AUROC | Independence | Weight |
|---|---|---|---|---|
| `ml` (out-of-fold classifier) | 15,007 | 0.827 | 1 | 0.412 |
| `A_v2` (cross-fitted logistic, includes the fine-tuned Geneformer knockout) | 17,025 | 0.796 | 1 | 0.374 |
| `de` (pseudobulk DESeq2) | 1,460 | 0.578 | 1 | 0.099 |
| `composite` | 100 | 0.633 | 0.55 | 0.092 |
| `lr` (ligand-receptor) | 42 | 0.516 | 1 | 0.020 |
| `fm_ko` (knockout top 100) | 97 | 0.503 | 1 | 0.003 |

## 3. Why each decision was made

1. **Human evidence is counted once.** Submission 1 fused five lists and three of them carried Open Targets (the prior, the composite, Montana's v1), so the same evidence was counted several times; the markers scored its ranking logic 1/5. Here `prior_targets_v2` enters only as `H`. The composite list is discounted by its Open Targets share. The two models (`A_v2`, `ml`) use atlas features only, and their scores are out-of-fold: each gene was scored by a model that never saw its own label.
2. **The weights are measured, not hand-set.** A line's weight is its skill above chance at recovering known clinical targets. A line that is no better than chance gets about zero weight automatically. This is why the knockout top 100 (AUROC 0.503) has weight 0.003, and the ligand-receptor line 0.020.
3. **The v2 score form is kept**, so the meaning of the two blocks is unchanged:
   - Atlas evidence moves a gene with strong human evidence by at most ±20% (`0.8 + 0.4·A*` runs from 0.8 to 1.2). It can reorder such a gene but not remove it.
   - `0.3·A*·(1 − H)` is the only way up for a gene with weak human evidence, and it is capped at 0.3.
   - `−0.2·clinical_negative` keeps the one negative-evidence flag (IL-17 blockade worsened Crohn's).
4. **`A*` replaces `A` because one model is one opinion.** `A_v2` is a single logistic model. `A*` asks whether independent analyses of the same atlas agree. A gene found by DE, by both models and by the ligand-receptor step ranks above a gene that only one model likes. Example: ICAM1 moves from 81 to 27 (four lines), MST1 from 36 to 95 (one line).
5. **A missing ML score is not a zero.** The ML model scored 15,121 genes; 7 anchored genes have no ML score (NFKBIA, IL12B, IFNG, …). For them the weight is renormalised over the remaining lines. Absence from a ranked list (DE, composite, knockout, ligand-receptor) is a real zero: the analysis looked at the gene and did not select it.
6. **Gene rules** (every submitted gene):
   - **Rule 1, in the atlas and expressed:** the gene is in the atlas `.h5ad` and is detected in at least 1% of the cells of at least one annotated cell type. All 100 genes were checked against the atlas file's gene index.
   - **Rule 2, not an artefact and no negative clinical evidence** (v2 `hard_exclude`, `clinical_negative`).
7. **Selection keeps the v2 anchoring rule and its numbers.** Start from the v2 anchored 100, remove genes failing a rule, then swap: outgoing only among the 30 lowest `S`, never an approved or Phase 3 target; incoming must pass the v2 eligibility filters; a swap needs a gain above 0.05; at most 10 swaps. The 100 are then ordered by `S`.

## 4. What changed against the v2 anchored list

| In | Out | S in / out | Why |
|---|---|---|---|
| TNFRSF1A | PDE4C | 0.823 / 0.584 | PDE4C fails rule 1 (0.89% of cells at most, in any cell type) |
| TAGAP | PDGFB | 0.820 / 0.695 | swap rule |
| CCR5 | FUT2 | 0.819 / 0.728 | swap rule |
| PTPN2 | IRF8 | 0.811 / 0.731 | swap rule |
| SYK | IRF5 | 0.809 / 0.746 | swap rule |

- 95 genes are shared with the v2 anchored list and 89 with Submission 1.
- PTPN2 returns. Pipeline v2 removed it because `A_v2` is 0.02; the ML model puts it at 0.94 and it is in the DE and composite lists.
- The ML-tail genes TNFRSF1A and CCR5 enter here too. The four ligand-receptor additions of the earlier list (ITGAV, CCRL2, OSM, APOE) do not: their `H` is below 0.5, and no gene with `H` below 0.5 enters. Ligand-receptor evidence instead moves supported genes up (OSMR, PLAU, ICAM1, CCL2, CCR5).

## 5. Evaluation against Submission 1 (the baseline to beat, 61.22)

Hits in the top 100 / NDCG@100. Sets: approved = prior clinical ≥ 0.9 (17 genes); Phase 3+ = clinical ≥ 0.8 (55); genetics-only = genetics ≥ 0.5 and clinical < 0.45 (322); KEGG hsa05321 (64 in the table). The first three are partly circular through `H`. KEGG is used by no step.

| List | Approved | Phase 3+ | Genetics-only | KEGG | Expressed in atlas | ≥ 1 atlas line | ≥ 2 atlas lines |
|---|---|---|---|---|---|---|---|
| Submission 1 | 17 / 0.895 | 37 / 0.691 | 50 / 0.414 | 18 / 0.245 | 98 | 91 | 71 |
| v2 anchored | 17 / 0.970 | 38 / 0.723 | 50 / 0.410 | 16 / 0.289 | 99 | 90 | 64 |
| LR + ML tail | 17 / 0.895 | 35 / 0.665 | 49 / 0.409 | 18 / 0.246 | 100 | 94 | 82 |
| **Submission 2 final** | **17 / 0.919** | **37 / 0.700** | **51 / 0.423** | 16 / 0.225 | **100** | 92 | 68 |
| Alternative, strict atlas support | 14 / 0.841 | 30 / 0.619 | 58 / 0.476 | 17 / 0.235 | 100 | 100 | 73 |

"Atlas line" = `A_v2` or `ml` in the top 10% of genes, or the gene is in the DE, composite, knockout or ligand-receptor list.

- **Against Submission 1:** the same number of approved and Phase 3+ targets, ranked higher (NDCG 0.919 against 0.895, and 0.700 against 0.691); one more genetics-only gene; all 100 genes expressed in the atlas (98 before).
- **KEGG is 2 lower (16 against 18).** This comes from the v2 anchored list (IL13, IL1B, STAT1 out; IFNG in), not from this step.
- **Against the v2 anchored list:** one Phase 3+ target fewer (PDE4C, removed by rule 1) and a lower approved NDCG (0.919 against 0.970). The cause is that DHFR and PPAT (methotrexate and azathioprine targets) have no atlas line and drop from ranks 21 and 20 to 59 and 49.

**Sensitivity** (re-running the whole selection):
- The six line weights each multiplied by U(0.5, 1.5), 1,000 draws: the top 100 shares a median of 99 genes with the final list (minimum 97). 96 genes are in the list in at least 95% of draws. Least stable: PTPN2 (57%), MST1 (62%), SYK (70%).
- Leaving one line out changes 4 genes (`A_v2`), 4 (`ml`), 2 (`de`), 1 (`composite`), 0 (`fm_ko`), 0 (`lr`).

## 6. Limits

- **Eight submitted genes have no atlas line:** PPAT (49), TLR9 (52), DHFR (59), DLD (88), ELANE (96), NCBP2 (97), NCBP1 (98), S1PR5 (99). They are expressed in the atlas and are there on human evidence; `A*` pushes them down but the ±20% bound keeps them. Requiring an atlas line for every gene gives `results/final/Submission_2_alt_strict_atlas_support.csv`, which loses 3 approved and 7 Phase 3+ targets (table above).
- **No gene has `H` below 0.5.** The list has no data-only novel gene.
- **The line weights are measured on clinical-stage targets**, so a line that finds novel biology but not known targets gets little weight (knockout list, ligand-receptor).
- **The approved set here has 17 genes;** the v2 guide's frozen set has 23 and is not in this repo, so the approved numbers differ from the guide's.
- The atlas is Crohn's terminal ileum only.

## 7. Reproduce

From the repo root, with the virtual environment active (`README_install.md`):

```
python scripts/final_combination.py
```

- **Output:** `top 100s/Submission_2_final.csv`, md5 `3ebd6969ec75c9226ebbdd5b85de5031`, plus `results/final/`.
- **Inputs, all tracked:** the seven lists in `top 100s/` (section 1), `top 100s/Submission_1.csv` (the scored submission 1, for the comparison only), and three snapshots in `reference_inputs/final/`: `detection.csv` (from `scripts/expression_filter.py`), `lr_gene_support.csv` (from `scripts/ligand_receptor.py`) and `kegg_hsa05321.txt`.
- **Which copy is read:** the script reads `results/expression_filter/`, `results/lr/` and `results/reference/` when a pipeline run has made them, and the snapshots otherwise. The snapshots are the files used for the submitted list.
- **Checked 29 Nov 2026:** a fresh clone of `main` plus these files, with no `results/` folder and no atlas, gives the list, `report.md`, the evidence table and the alternative list byte-identical to the originals.

**What this does not re-run:**
- the upstream steps that made the inputs (`PIPELINE.md` steps 1-7, and Montana's pipeline v2, `PIPELINE_V2_TEAM_GUIDE_Montana.md`, branch `montana/pipeline-7-questions`);
- the Helical runs behind the knockout scores, which are in teammates' accounts.

The v2 table (`v2_gene_scores_for_mixing_Montana.csv`) and the anchored list are Montana's outputs; their source folder `out/` is git-ignored and exists only on Montana's PC, so the tracked copies are the inputs of record.
