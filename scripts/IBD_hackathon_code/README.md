# IBD target ranking: code

All code written for the Helical track (Imperial BioHack, 28–29 Nov 2026).

**Recommended submission:** `SUBMISSION_BEST_top100.csv` with `RATIONALE_BEST.md` (both on the Desktop).

## What is in each folder

| Folder | What it does |
|---|---|
| `1_my_pipeline_v5/` | The composite ranking (`SUBMISSION_FINAL_top100.csv`, called `readme2` / `geneformer_top100.csv` in the fusion). |
| `2_ml_score/` | The machine-learned data score: a classifier trained on single-cell features only. |
| `3_improved_combined_list/` | The recommended list: the team's `combine_rankings.py` with two additions, and the script that checks the result. |
| `4_tests_i_ran/` | Earlier checks (hide-the-evidence tests, pathway coverage, crosstalk). The knockout re-scoring check is now in `1_my_pipeline_v5/knockout_screen/`. |

## The recommended list (folder 3)

It starts from the team's original fusion top 100 and makes two changes.

**1. Five genes are replaced.**

| Out | In | Why the new gene is the safer pick |
|---|---|---|
| CUL1 | CYLD | Same genetic evidence, plus animal-model evidence and 3 IBD pathways |
| IFIH1 | CIITA | Stronger genetic evidence; adds antigen presentation |
| IL27 | SYK | Stronger genetic and literature evidence; druggable kinase in macrophages |
| LITAF | ATG16L1 | Stronger evidence of every type; adds autophagy, which had no gene in the list |
| CXCL1 | IL6 | Phase 2 trial and stronger literature evidence; 10 IBD pathways |

Each new gene is at least as strong as the gene it replaces on every evidence type (clinical, genetic, animal model, literature), in pathway membership and in Open Targets rank. SYK, CIITA, CYLD and IL6 are also in the top 10% of the ML score. ATG16L1 is not; it is included to fill the autophagy gap.

**2. The 100 genes are re-ordered.** Approved-drug targets come first. After that, genes with more independent types of evidence (clinical trial, genetic, experimental) come first. Ties are broken by the prior score.

So against the original list: 5 genes are replaced, and the other 95 are the same genes in a different order.

### How it was checked

There is no access to the hidden list, so the new list was compared with the original under 11 different guesses of what the hidden list contains (Open Targets top 100/200/300, the prior's top 100/200, clinical targets, genetic targets, experimental targets).

- **Hits in the top 100:** the new list has the same number or more under all 11 guesses (for example 62 against 60 for the Open Targets top 100).
- **Ordering:** hits sit nearer the top under all five families of guesses (average precision, for example 0.79 against 0.72 for clinical targets).
- **Biology coverage:** about the same. Autophagy goes from 0 genes to 1 and KEGG IBD pathway genes from 18 to 19. Four independent pathway libraries give mixed results (two slightly up, two slightly down).

These checks reuse the same public evidence the list is built from, so they show the list is a safe change, not how many points it will score.

### To make it on the team's computer

1. Copy `combine_rankings_patched.py` into `scripts/`, next to `combine_rankings.py`.
2. Run it the same way as the original, with the same options:
   `python scripts/combine_rankings_patched.py`

It writes the same three output files as the original (`combined_top100.csv`, `combined_all.csv`, `validation.md`), so save the old ones first if you want to keep them. Every change is marked `ADDED` in the script. To switch the changes off, set `SWAPS = []` and `ORDER_BY_EVIDENCE = False`.

Tested: on the older prior (`prior_targets_v2.csv`, with ADORA1, ADORA2A, ADORA2B, ADORA3, PTGS1, PTGS2 and GUCY2C marked as excluded to approximate the newer prior) the script gives exactly `SUBMISSION_BEST_top100.csv`. With the newer prior, a swap is skipped if its outgoing gene is not in the top 100 or its incoming gene already is. The `--de-gate` option was not tested, because the file it reads is not on this computer.

### The earlier ML tie-breaker version (not recommended as the main list)

`SUBMISSION_2_fallback.csv` used the ML score to re-pick ranks 61–100: 10 genes were replaced and 58 others changed rank. It finds more targets when evidence is hidden, but against the 11 guesses above it has fewer hits under 8 and more under 2, because it replaced genes with strong genetic evidence. It remains in the script as an option (`TAIL_WEIGHTS = {"ml": 0.25, "exp": 0.25}`, needs `ml_data_score.csv` in `results/combined/inputs/`).

### Other files in folder 3

- `best_list.py`: builds the recommended list on this laptop and prints every check above. It uses `robust_common.py`, `base.py` and `kegg_sets.py`.
- `ml_data_score.csv`: the ML score for every gene.

## Folder 1: composite ranking, in run order

| Script | Step |
|---|---|
| `bio_hack.py` | Streams the atlas, sums counts per donor and cell group, runs the Welch t-test, scores and ranks. |
| `fetch_opentargets.py` | Downloads Open Targets evidence for Crohn's disease, ulcerative colitis and IBD. |
| `knockout_screen/fm_prep.py`, `fm_build.py`, `fm_build2.py` | Build the two knockout-screen files that were embedded on Helical. |
| `knockout_screen/fm_finetune_prep.py` | Builds the training and validation files for fine-tuning Geneformer. |
| `knockout_screen/fm_embed_score.py` | Scores the knockouts from the embeddings (shift toward healthy, z against random genes). |
| `knockout_screen/fm_rescore.py` | Check: re-scores the same embeddings three ways (moved here from `4_tests_i_ran/`). |
| `eval_method.py` | Hide-the-evidence check of the composite ranking. |

Final command: `USE_FM=1 TAG=v5_ot_finetuned_2screens python bio_hack.py`

## Folder 2: ML score

1. `ml_features.py` builds the feature table: DE statistics per cell group, expression in all 57 cell labels, specificity, druggable class.
2. `ml_rank.py` trains logistic regression and gradient boosting. Every gene is scored by models that never saw its label (5 folds × 3 repeats). It writes `ml_data_score.csv`.

The labels are the known targets in the prior (clinical ≥ 0.5 or genetics ≥ 0.5). The features contain no prior knowledge.

## What you need to re-run the scripts

- `combine_rankings_patched.py` needs nothing beyond what the original `combine_rankings.py` already uses.
- The other scripts read from `~/Desktop/`, `~/biohack_out/` and `~/combine_lab/`, so the paths need changing on another computer.
- Folder 1 needs the atlas file (`IBDverse_TI_atlas_300k_cells.h5ad`) and Python with anndata, numpy, pandas and scipy. The Helical embedding and fine-tuning steps were run on the platform, not by these scripts.
- Folders 2, 3 (`best_list.py`) and 4 also need scikit-learn or the KEGG, OmniPath and Enrichr pathway files, which are not included.
