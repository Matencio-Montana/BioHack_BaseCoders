# Pipeline: from the atlas to the submitted list

**Submission 2 (29 Nov 2026): `top 100s/Submission_2_final.csv`**, made by `python scripts/final_combination.py`. It combines pipeline v2 (Montana) with every list below. Method, weights and evaluation: `SUBMISSION_2_METHOD.md`; rationale: `SUBMISSION_2_RATIONALE.md`. It runs from tracked files only: the inputs that live in `results/` have snapshots in `reference_inputs/final/` (reproduction check: `SUBMISSION_2_METHOD.md` section 7).

Earlier final list (now one of the inputs' sources): `top 100s/Submission_LR_ml_tail.csv` (rank, gene).
It is Submission 1 (weighted rank fusion) + ML tie-breakers for ranks 61-100 + expression filter + ligand-receptor additions.

All commands run from the repo root with the virtual environment active (`README_install.md`).
`results/` is not in git: every script writes there, and a fresh clone starts without it.

## Run order

| # | Command | Needs | Writes |
|---|---|---|---|
| 1 | `python scripts/pseudobulk_de.py IBDverse_TI_atlas_300k_cells.h5ad` then `python scripts/de_summary_tables.py` | the atlas file | `results/pseudobulk/` (DESeq2 per cell group, `baseline_ranked_all.csv`, `de_gene_summary.csv`) |
| 2 | `python scripts/opentargets_ibd.py` and `python scripts/amass_ibd_targets.py` | internet; `AMASS_API_KEY` in `.env` | `results/opentargets/`, `results/amass/` |
| 3 | `python scripts/merge_prior_evidence_v2.py` then `python scripts/prior_ibd.py` | step 2 | `results/prior_evidence/v2/`, `results/combined/prior_ibd/prior_targets_ibd.csv` |
| 4 | `python scripts/combine_rankings.py` | steps 1 and 3; setup below | `results/combined/combined_top100.csv` (= Submission 1), `combined_all.csv`, `validation.md` |
| 5 | `python scripts/combine_rankings.py --ml-tail` | step 4 inputs; `top 100s/ml_data_score.csv` | `results/combined/ml_tail/` (same three files) |
| 6 | `python scripts/expression_filter.py --family-rule --list results/combined/ml_tail/combined_top100.csv` | the atlas file (first run only; the detection table is cached) | `results/expression_filter/` |
| 7 | `python scripts/ligand_receptor.py --family-rule --list results/combined/ml_tail/combined_top100.csv --tag ml_tail` | steps 1, 4 and 6; setup below | `results/lr/Submission_LR_ml_tail.csv`, `changes_ml_tail.md` |
| 8 | `python scripts/ml_tail_checks.py` (optional) | step 4 inputs | `results/ml_eval/ml_tail_checks.md` |

Step 7 orders its additions by `results/combined/combined_all.csv` from step 4 (the fusion without the ML step). Step 5 writes to its own folder so that file is never overwritten. Run step 4 before step 7.

### Setup for steps 4-7 on a fresh clone

Fetched reference files and the teammates' input lists are tracked outside `results/`. Copy them in once:

```bash
mkdir -p results/lr/resource results/reference results/combined/inputs
cp reference_inputs/lr_resource/omni_resource.csv results/lr/resource/
cp reference_inputs/reference/kegg_hsa05321.txt results/reference/
cp "top 100s/geneformer_top100.csv" "top 100s/model_top100.csv" "top 100s/submission_v1_Montana.csv" results/combined/inputs/
```

`ml_data_score.csv` needs no copy: step 5 reads `top 100s/ml_data_score.csv` when `results/combined/inputs/ml_data_score.csv` is absent.

## What was checked (29 Nov 2026, macOS, Python 3.11, scikit-learn 1.9.1, pandas 2.3.3, numpy 2.4.6)

- Step 4 gives the scored Submission 1 exactly, and its `combined_all.csv` and `validation.md` are byte-identical to the files made on 28 Nov.
- Step 5 gives the same list as the teammate's original patched script on the same inputs.
- Steps 5-7 give `top 100s/Submission_LR_ml_tail.csv` exactly (md5 `cf898a780b94a4e2bce56bc54cb33b05`).
- Steps 1-3 were **not** re-run for this check; steps 4-8 used the `results/` files made on 28-29 Nov. Step 2 depends on live Open Targets and Amass data, so a later run can differ.

## The ML score (`top 100s/ml_data_score.csv`, md5 `f38534806a15bca253036a091912d2e6`)

One out-of-fold score per gene (15,121 genes) from a classifier trained on single-cell features only. Made by a teammate; the tracked file is the input of record.

```bash
python scripts/ml_score/bio_hack.py      # streams the atlas; pseudobulk + Welch t-test DE + per-cell-type expression
python scripts/ml_score/ml_features.py   # feature table: 18 DE columns, 57 expression columns, specificity, druggable class
python scripts/ml_score/ml_rank.py       # logistic regression + gradient boosting, 5 folds x 3 repeats
```

Outputs go to `results/ml_score/`. Paths can be changed with `BIOHACK_ATLAS`, `BIOHACK_OUT` and `BIOHACK_PRIOR`. Labels come from `top 100s/prior_targets_v2.csv` (clinical >= 0.5 or genetics >= 0.5). `bio_hack.py` also writes the teammate's composite ranking; only its pseudobulk, DE and component files are used here. The composite ranking itself is covered in "The composite list" below.

Re-running these three scripts here reproduces the feature table, the labels and the logistic-regression scores (largest difference 1e-5). The gradient-boosting scores do not reproduce exactly (Spearman 0.97 with the tracked file; scikit-learn's histogram boosting is not identical across versions and machines). With the regenerated score, step 5 brings in the same 9 genes; one outgoing gene differs (IL10RB leaves, NKX2-3 stays) and some of ranks 69-95 are reordered. To get the submitted list, use the tracked file.

## What the ML step changes

Ranks 1-60 are untouched. In ranks 61-100, 9 genes change against Submission 1:

- in: SLC9A8, IL6, TNFRSF1A, STAT4, ITGAL, CXCL10, NLRP3, CCR5, PPARG
- out: NKX2-3, NR5A2, LACC1, CUL1, FUT2, IFIH1, DLD, BACH2, ADCY7

`--approved-first` (approved-drug targets moved to the top) exists as a flag and is **not** used in the final list. Checks (out-of-fold AUC, shuffled-score null, sensitivity to the thresholds) are in the step 8 output.

## The composite list (`top 100s/geneformer_top100.csv`, md5 `7219e98979016aad174e8d7302b52297`)

One of the lists fused in step 4. Made by a teammate. Despite the file name it is a weighted evidence score: DE in inflamed fibroblasts and macrophages (40%), Open Targets evidence (45%), a Geneformer knockout score (10%, can only raise a gene) and druggability (5%). Method: `scripts/composite/METHOD.md`.

All outputs go to `results/composite/`. `bio_hack.py` is the same script the ML score uses, pointed at this folder with `BIOHACK_OUT`.

| # | Command | Needs | Writes |
|---|---|---|---|
| a | `BIOHACK_OUT=results/composite python scripts/ml_score/bio_hack.py` | the atlas; **no** `ot_scores.csv` in `results/composite/` yet | `pseudobulk.pkl`, `focus_subset_for_fm.h5ad`, `all_scores.csv` (first-pass ranking that picks the knockout candidates) |
| b | `python scripts/composite/fm_prep.py`, then `fm_build.py`, then `fm_build2.py` | step a | `ibd_ko_screen.h5ad` (26,750 cells), `ibd_ko_screen2.h5ad` (34,750 cells), `ko_manifest.csv`, `ko_manifest2.csv` |
| c | `python scripts/composite/fm_finetune_prep.py` | the atlas; step b | `ft_train.h5ad`, `ft_val.h5ad` |
| d | On the Helical platform (no script): fine-tune Geneformer on the step c files, then embed both screens with the fine-tuned model. Settings and run IDs: `METHOD.md` section 4. Save the embeddings as `emb_s1.npy` and `emb_s2.npy`. | Helical credits | the two embedding files |
| e | `python scripts/composite/fm_embed_score.py screen=1 geneformer=results/composite/emb_s1.npy`, then the same with `screen=2` and `emb_s2.npy` | steps b and d | `fm_report_s1.csv`, `fm_report_s2.csv`, `fm_scores.csv` (389 genes) |
| f | `python scripts/composite/fetch_opentargets.py` | internet | `ot_scores.csv` |
| g | `BIOHACK_OUT=results/composite USE_FM=1 TAG=v5_ot_finetuned_2screens python scripts/ml_score/bio_hack.py` | steps a, e and f | `submission_top100_v5_ot_finetuned_2screens.csv` |
| h | `python scripts/composite/check_reproduction.py` | step g | prints the comparison with the tracked list; exit code 0 only if identical |

Step a must run before step f. With `ot_scores.csv` present, step a ranks with Open Targets and picks different knockout candidates.

If step 1 of the ML score has been run, `cp results/ml_score/pseudobulk.pkl results/ml_score/focus_subset_for_fm.h5ad results/composite/` skips the pass over the atlas in step a.

`scripts/composite/eval_method.py` is the teammate's hide-the-evidence check. It needs the step g outputs.

### Reproducing the list from the tracked inputs

The two inputs that cannot be regenerated from the atlas are tracked in `reference_inputs/composite/`, both from the teammate who built the list:

- `fm_scores.csv` (md5 `4c66eb76b8fb6a2ee07be3d747ec3359`): the knockout score for 389 genes, the output of steps d and e.
- `ot_scores.csv` (md5 `a13d38b1009ae5622962b7af89ecc491`): their Open Targets download of 28 Nov 2026, the output of step f.

```bash
mkdir -p results/composite
cp reference_inputs/composite/*.csv results/composite/
BIOHACK_OUT=results/composite USE_FM=1 TAG=v5_ot_finetuned_2screens python scripts/ml_score/bio_hack.py
python scripts/composite/check_reproduction.py
```

With `USE_FM=1` and no `fm_scores.csv`, `bio_hack.py` runs without the knockout score and does not stop. The check script prints a warning in that case.

### What was checked (29 Nov 2026, macOS, Python 3.11, anndata 0.12.19, numpy 2.4.6, pandas 2.3.3, scipy 1.17.1)

- The commands above give `top 100s/geneformer_top100.csv` exactly (same 100 genes, same order, same md5).
- Steps a-c reproduce every number in `METHOD.md`: DE gene counts per contrast, 26,750 and 34,750 screen cells, 5,999 training cells from 232 donors and 1,285 validation cells from 58 donors. The 389 genes in the rebuilt screen manifests are the same 389 genes as in `fm_scores.csv`.
- `eval_method.py` reproduces the table in `METHOD.md` section 7 (hidden drug targets found: 3, 7, 8; hidden genetic targets: 6, 18, 24; knockout model AUC 0.55 and 0.58).
- A fresh Open Targets fetch on 29 Nov 2026 (step f) is not identical to the tracked file (12,145 rows against 12,144; the first differences seen were literature scores for AGRN and CYSLTR2; the full difference was not listed). It gives the same top 100.
- Without the knockout score the list has 93 of the 100 genes, with ranks 1-8 identical.
- **Steps d and e were not re-run.** The Helical fine-tuning and embedding runs are in the teammate's account. `fm_embed_score.py` was only run on a random matrix to confirm it executes. A new fine-tune would not be expected to give identical scores, so `fm_scores.csv` is the input of record.

## Folders

| Path | Contents |
|---|---|
| `scripts/` | the pipeline, one script per step above |
| `scripts/ml_score/` | the teammate's three scripts that make the ML score |
| `scripts/composite/` | the teammate's scripts that make `geneformer_top100.csv` (with `scripts/ml_score/bio_hack.py`) |
| `scripts/dev_pertubation/` | Geneformer knockout screen (makes `model_top100.csv`) |
| `top 100s/` | tracked input lists, the ML score, and the final list |
| `reference_inputs/` | snapshots of fetched files: LIANA consensus ligand-receptor table, KEGG hsa05321, Open Targets and knockout scores for the composite list |
| `results/` | local outputs, not in git |
