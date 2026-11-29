# Ranking v2: a seven-question target-discovery pipeline

**Status:** design spec plus a sprint plan (see "Sprint plan" at the end). **Readers:** the team, and any agent building submission 2.
**Goal:** the same or better hit recovery as submission 1 (61.22, rank 1), produced by a **generic system** whose ranking logic comes from the data and the foundation models rather than from Open Targets or hand-written gene lists. Every gene keeps a readable answer to each of the seven questions.

**Known facts (Sunday morning):**
- **Submission 1** (the list actually scored) is `Submission_1_actually_submited.csv`. Its method (weighted RRF of prior, DE, J's list and the knockout, plus a corroboration rule) is described in `EXPLANATION.txt`.
- **One submission is left;** the best of the two counts.
- **Submission 1 found 28 hidden targets** (0.7 points each; the hidden list is about 50 genes). **97 of its 100 genes have human evidence H ≥ 0.5.**

## Why v2

Leaderboard, submission 1: Overlap 19.6/35 (28 of ~50 hidden genes), Ranking quality 10.2/15, Functional 21.4/25 (6/7 categories), **Rationale 10/25** (Data 3, Model 2, **Ranking logic 1**, Filter 3, **Example target 1**).

Feedback from Helical:
- Rationale is graded on an honest methodology description and one well-argued example target.
- Lists built mostly from Open Targets score low, because they "don't offer much on top of what Open Targets gives you".
- Pharma wants a system "not heavily injected with tailored biases".

The submission-1 method fails that last test. Running it on a new disease would mean rewriting about 25 drug- or gene-specific corrections, and three choices were tuned on known targets:
- `w_data` was picked to keep the KEGG hits;
- the foundation-model configuration was picked on positive-control targets;
- a whole version was rejected because it demoted IL23A.

## Scoring constraints (from `Helical Participant Brief.pdf`): these come first

The method serves the score. Rationale is where we lose the most points, but it is only 25 of 100, and our lead comes from hit recovery.

| Block | Pts | What the brief says | What it means for the design |
|---|---|---|---|
| Overlap | 35 | Top 100 vs a hidden list drawing on **genetic, clinical and experimental evidence**; every hit counts the same | Human evidence (genetics, clinical, animal/experimental) must stay a **first-class input**. Using it is not a bias; hand-tuning it is. Never lose a hit to look "less Open Targets" |
| Ranking quality | 15 | Hits near the top score more, and so do the most important targets; "do you filter for the right targets?" | Approved and late-stage targets sit at the very top. Filters remove non-targets (artefacts, co-medication), never real targets |
| Functional | 25 | Coverage of IBD biology; we are at 6/7 categories | Each major IBD theme needs some genes, including those outside the focus cells (barrier, autophagy/microbial sensing, T-cell, trafficking) |
| Rationale | 25 | Data use, model use, ranking logic, avoiding certain genes, one example target | The seven questions and the honest write-up |
| Baseline | n/a | Beat the DE baseline (11.72) | Already far above |

- **Submissions:** two in total, and the best one counts. A second submission can only help, so the safe floor is the submission-1 list with a better rationale.
- **Deadline:** **Sunday 12:00 London time.** Every stage below has a time box, and the sprint plan at the end of this file overrides the full build when time is short.

### Overlap control: anchor on submission 1 (binding)

We cannot see which of submission 1's genes were the 28 hits, so every gene we swap out risks losing one. Interpretability is gained by **explaining** genes, not by changing many of them.

1. **Open Targets stays.** The human-evidence block `H` (clinical, genetics, animal, literature from Open Targets and Amass) is the same kind of evidence the hidden list is built from. Dropping it would cost overlap.
   - What changes is how it is used: generic rules instead of hand corrections (Q4), and an explicit split between what Open Targets says (`H`) and what our data and models add (`A`, Q1–Q3).
2. **Membership is anchored.** The v2 top 100 starts from submission 1's 100 genes. A swap is allowed only when the incoming gene's v2 score beats the outgoing gene's by more than 0.05. Candidates:
   - **Outgoing:** a gene among submission 1's 30 lowest v2 scores.
   - **Incoming:** a gene outside submission 1 that is in the unconstrained v2 top 100 and passes Q4.
   - **At most 10 swaps,** taken greedily, best gain first. The swaps and their reasons are listed in the Q7 report.
3. **Order is free.** The final 100 are ordered by the v2 score: approved and Phase 3 targets first, then the data and models order the rest. This is where ranking quality (15 points) can rise with no overlap risk.
4. **The unconstrained v2 list is still built and reported** for comparison. Last night's v2-lite shared only 77 genes with submission 1. Its proxies were equal (approved 18 vs 17, Phase 3+ 37 vs 37, genetics-only 51 vs 50, KEGG 17 vs 18), with a better approved NDCG (0.81 vs 0.73). Because 23 swaps is a blind risk on the hidden list, the anchored list is the default submission.

## Design rules (fixed before any result is seen)

1. **Only the config is disease-specific.** `config.yaml` holds the disease ontology IDs, the atlas path, the condition column and its levels, and the focus cell types. No IBD gene or drug list is written in code. The only fixed lists are generic artefact patterns (mito, ribosomal, Ig, Hb, unannotated) and a published, disease-agnostic dissociation signature.
2. **Known targets are labels or evaluation, never tuning.**
   - Q5 learns from clinical targets with cross-fitting.
   - Evaluation sets (`eval/`) are read only by the Q7 report.
   - No weight, threshold, model or version is chosen by looking at known-target positions.
3. **Parameters live in `config.yaml`** and are set before the run. Each later change is logged with its reason in `out/pipeline/CHANGELOG.md`.
4. **Evidence is symmetric but bounded.**
   - Data and model evidence can lower a gene as well as raise it, and this is reported.
   - The bound protects overlap: atlas and model evidence **reorders** genes that have strong human evidence (±20% of their score) but cannot push them out of the top 100.
   - Atlas and model evidence can also bring in genes with no human evidence.
5. **The donor is the unit of replication** (binding EDA findings: donor effect ≈ 14× condition; sample-series confound V = 0.94, so every condition result also needs the within-CD contrast).
6. **Every exclusion has a generic rule and a logged reason** (`out/pipeline/exclusions.csv`). Artefacts remove **data credit**; they never erase independent human evidence such as genetics.

## Layout and data contract

```
config.yaml                      disease-specific inputs + all parameters
src/pipeline/
  q1_where/   q2_what/   q3_drives/   q4_targetable/
  q5_rank/    q6_coverage/          q7_evidence/
  common.py                      gene ID mapping (Ensembl <-> symbol, "-1" suffix fix), I/O
out/pipeline/
  q1_gene.parquet ... q4_gene.parquet   one row per gene (Ensembl ID + symbol), features in [0,1] or signed
  q5_scores.parquet, submission_v2.csv, report/
eval/                            frozen evaluation sets, read only by q7
```

- **Gene-level tables:** every stage writes a table keyed on the Ensembl ID, with a `reason_*` column per flag. Stages never read each other's internals, only these tables.
- **Runtime limits:** all scripts are re-runnable from the repo root, seed 0, at most two memory-heavy processes at a time.

## Q1. Where is the disease? (cell states)

| | |
|---|---|
| **Inputs** | `out/DataAnalysis/data/focus_subset.h5ad`, `q3_substates.parquet`, the raw atlas (`backed="r"`) for the 57 labels |
| **Reuse** | EDA `31_substates.py` (states), J's per-label CPM specificity (`bio_hack.py`), J's fine-tuned Geneformer |

**Methods**
1. **Disease-enriched states by rule**, replacing the hand-picked `SUBSTATES` list. A state is disease-enriched if its donor-level share is up with *r* > 0.2 and q < 0.05 in **both** contrasts: Healthy vs CD_inflamed **and** CD_uninflamed vs CD_inflamed (`q3_*_substate_tests.csv`).
2. **State marker score.** Donor-aware logFC of each gene in each disease state vs the rest of its compartment; take the maximum over disease states.
3. **Cell-type specificity:**
   - max mean CPM in the focus labels ÷ mean CPM over all atlas labels, computed on the raw atlas;
   - also record the label where the gene is highest. This is what lets Q4 recognise targets that live outside the focus cells (endothelium for MADCAM1, T cells for IL23R).
4. **Foundation-model check (Helical): already done. Reuse `reports/helical/ASSETS.md` and do not re-run it.**
   - **Model selection criterion, with no target labels:** separation of healthy vs inflamed on held-out donors **and** of CD_uninflamed vs CD_inflamed.
   - **Confound test:** if a model separates only Healthy vs inflamed, it has learned the sample series. Report it and do not use it.
   - **Done on 2026-11-29:** within-CD fine-tuned Geneformer `gf12L_IBD_withinCD_fibromacro_4class` v1.
     - On 21 unseen CD donors: cell AUC 0.60 and donor AUC 0.68 in fibroblasts, against 0.55 and 0.62 zero-shot.
     - Healthy donors fall on the uninflamed side, so the confound test passes.
     - Embeddings: `out/RankingV2/helical/emb_*`. Metrics: `reports/helical/model_quality.csv`.

**Output:** `q1_gene.parquet` with `state_marker`, `specificity`, `top_label`, `top_label_compartment`; also `q1_states.csv` and `q1_model_selection.csv`.

## Q2. What changes? (expression, regulators, communication)

| | |
|---|---|
| **Inputs** | Pseudobulk counts in `out/Ranking/pseudobulk/`, EDA tables `q3_progeny_*`, `q3_collectri_*` |
| **Reuse** | [10_pseudobulk_de.py](../src/ranking/10_pseudobulk_de.py) (QC, both contrasts, replication, ambient, pooled-macrophage rule) |

**Methods**
1. **DESeq2, as in v1, with three changes:**
   - add `chip_version` to the design, as the EDA recommends (13/18 chip-b donors are CD_inflamed);
   - keep **signed** effects. Direction is a feature, not a filter: ITGB7, the vedolizumab target, goes down;
   - add donor-level DE in other compartments for genes whose `top_label` (Q1) is outside the focus cells. This uses the raw atlas; the non-focus labels were subsampled, so it is valid as a donor-level test only, and is flagged.
2. **Regulators (decoupler):**
   - CollecTRI TF activity and PROGENy pathway activity at donor level, in both contrasts;
   - a gene-level feature `regulator_activity` for TFs;
   - a feature `upstream_of_active_pathway` for receptors and kinases in an active PROGENy pathway.
3. **Communication (LIANA; `pip install liana`, add it to `requirements.txt`):**
   - `rank_aggregate` by sample, myeloid ↔ fibroblast;
   - donor-level change of each interaction, inflamed vs uninflamed;
   - features `lr_ligand_score` and `lr_receptor_score`.
4. **Data-credit masks** (the gene stays in, it just gets no expression credit):
   - dissociation signature;
   - ambient-suspect genes in fibroblasts;
   - composition-only markers. These go to a separate feature, `disease_population_marker`, because the influx of cells is itself disease biology.

**Output:** `q2_gene.parquet` with `de_primary`, `de_within_cd`, `de_replicates`, `n_groups_up`, `n_groups_down`, `regulator_activity`, `upstream_of_active_pathway`, `lr_*`, `disease_population_marker`, and the masks.

## Q3. What drives it? (causal evidence)

| | |
|---|---|
| **Inputs** | J's `fm_scores.csv` and reports (389 genes, 2 screens), Devanshi's `score_knockouts.py` and `rank_perturbations.py`, Open Targets genetics |
| **Helical budget** | Montana's account, about 30 credits left (J's credits and files are not needed) |

**Methods**
0. **Already built, reuse first** (`reports/helical/ASSETS.md`): a knockout screen with the within-CD fine-tuned model and zero-shot Geneformer.
   - **Scope:** 219 rule-selected genes, 15 matched nulls, held-out donors, axis inflamed → uninflamed.
   - **Fibroblasts:** 41 of 118 genes with z > 2, against 0 of 15 nulls; zero-shot agrees (Spearman 0.64).
   - **Macrophages:** 4 of 119.
   - **Files:** `reports/helical/ko_scores*.csv` and `screen_genes.csv`. Use only pairs whose `source` is `de` or `progeny`; positive controls would leak the label.
   - **Next, if credits and time allow:** scGPT on the same screen dataset `a4fc26b5` (about 0.65 credits), for a two-model consensus.
1. **In-silico knockout score**, reusing J's fine-tuned screens:
   - z against matched nulls;
   - the artefact filter from `rank_perturbations.py` (rank-encoding artefacts, `low_power`);
   - **per-donor averaging** before the gene score, so large donors do not dominate.
   - **Known leak:** J's candidates came from the v1 ranking (DE + prior), so the prior leaked into candidate choice. State this in the report.
2. **Optional screen 3** (≤ about 25k cells, one run only):
   - candidates chosen by a **generic rule**: up in both contrasts, **or** a LIANA receptor or ligand, **or** upstream of an active pathway, **and** detected in ≥ 10% of cells of a disease-enriched state;
   - minus genes already screened.
3. **Human genetics** (Open Targets genetic association, GWAS credible sets / L2G). This is the human causal anchor, so it lives here, as an input to Q5, and not in a separate "prior".
4. **Report the knockout honestly:** AUC against held-out labels (from Q5's folds) and the positive-control z. Both are **reported, not used for selection**.

**Output:** `q3_gene.parquet` with `ko_z`, `ko_low_power`, `ko_screened`, `genetics`.

## Q4. Is it targetable and safe? (generic filters)

| | |
|---|---|
| **Inputs** | Open Targets GraphQL (free): target tractability, safety liabilities, essentiality, known drugs with stop reasons; ChEMBL ATC classes (free) |
| **Reuse** | hdray's `opentargets_ibd.py`, `merge_prior_evidence_v2.py` (stage weights, mechanism confidence, family-size rule) |

**Each hand-made correction gets a generic replacement**

| Submission 1 | v2 rule |
|---|---|
| `MISLINKS`, `NON_IBD_CLINICAL_DRUGS`, the 8 co-medication regex classes, VDR, PTGS1/2 | **Therapeutic-class rule.** Collect the ATC level-2 classes of drugs *approved* for the config disease, computed automatically. A trial gives clinical credit only if its drug falls in one of those classes. Caffeine, laxatives, PPIs, statins, vitamins and NSAIDs drop out with no list |
| Thalidomide → CUL4A/DDB1/RBX1 | Mechanisms whose target is a protein complex give credit only to the direct binder; keep the existing > 6-gene family rule |
| IL17A/IL17RA excluded by hand | **Negative clinical evidence.** Trials stopped for lack of efficacy or for safety give a negative feature `clinical_negative`, with stop-reason categories from Open Targets |
| `REG_OVERRIDES` / `REG_UPGRADES` | One regulatory source queried for **every** drug, or else Open Targets as is. No per-drug edits |
| J's curated GWAS and clinical lists | Removed |
| J's druggability by gene-name pattern | Open Targets tractability buckets (small molecule, antibody) |

**Other rules**
- **Safety features:** common-essential gene (DepMap via Open Targets), Open Targets safety liabilities, ubiquitous expression (Q1 specificity). These are features with a logged reason, not silent drops.
- **Hard exclusions:** only the generic artefact patterns.

**Output:** `q4_gene.parquet` with `clinical` (after the class rule), `clinical_negative`, `tractable_sm`, `tractable_ab`, `essential`, `safety_flags`, `hard_exclude`.

**Check before use:** confirm that the Open Targets / ChEMBL fields for ATC codes and stop reasons are available. If one is missing, write the fallback down rather than adding a hand list.

## Q5. How to rank? (learned, cross-fitted, symmetric)

**Model**
- **Labels:** genes with `clinical` ≥ Phase 2 after the Q4 class rule. This is generic, computed from the config disease.
- **Features:** everything from Q1 to Q4 **except** `clinical` itself, so the model must learn what a target looks like in the data.
- **Learner:** an L2 logistic regression (`C = 0.1`, balanced classes, standardised features).
  - 5-fold **cross-fitting**: each gene is scored by a model that never saw its label;
  - 20 seeds, giving a mean `p_target` and its spread.
  - **LightGBM is reported only, not used:** with about 93 positives it overfit last night (out-of-fold AUROC 0.57 vs 0.84 for logistic). This was decided on training-label CV, not on evaluation sets.
  - **CPU only:** the whole fit takes under 2 minutes; a GPU brings nothing at this size.
- **Per-question contributions:** the logistic coefficients × standardised features, summed per question (Q1, Q2, Q3, Q4). This gives each gene a readable "which question carries it" breakdown; SHAP is optional.
- **Sparse features:** bound `ko_z` before fitting (percentile among screened genes, 0 if not screened). As a raw z on 215 of 35k genes, its tiny negative coefficient crushed strongly screened genes (OSMR fell from rank 29 to 90 last night).

**Final score** (weights set in the config before evaluation). The hidden list is built from genetic, clinical and experimental evidence, so all three enter explicitly through a human-evidence block `H`. The atlas and model block `A` modulates `H` and lets new genes in:

```
H = 1 − Π_k (1 − w_k · e_k)        e ∈ {clinical, genetics, animal/experimental, literature}
                                    w = 0.90, 0.80, 0.20, 0.20 (prior v2 weights, kept as they are)
A = rank_pct(p_target)             cross-fitted, from Q1–Q4 features without clinical
score = H · (0.8 + 0.4 · A)  +  0.3 · A · (1 − H)  −  0.2 · clinical_negative
```

- **Hits are protected:** an approved target (H ≈ 0.9) keeps a score of at least 0.72 even with A = 0. A gene with no human evidence reaches at most 0.30, and one with H = 0.3 at most 0.57. The score rises monotonically with H for any A.
- **Ranking is still decided by the data:** among genes with similar human evidence, the data and model order them, up or down by 20%.
- **New targets:** a gene with weak human evidence and strong `A` can enter the bottom of the list. Their number is reported. Q7 also reports how many approved targets fall below rank 100; this must be 0.
- **Ranking quality:** clinical stage dominates `H`, so approved and Phase 3 targets fill the top ranks.
- **Corroboration rule** (hdray's, kept): a gene with `clinical` = 0 and `genetics` < 0.5 needs support from ≥ 2 independent questions among Q1/Q2, Q3 knockout, and Q2 regulators/LIANA.

**Output:** `q5_scores.parquet` (every gene, all components, SHAP values).

## Q6. Is the list complete? (coverage)

1. **Diversity re-rank** with maximal marginal relevance on the top 300:
   - λ = 0.8, fixed in the config;
   - similarity = Helical gene-embedding cosine if available, else GO-term Jaccard.
   - **Overlap guard:** MMR may only swap genes with H < 0.5, and only in ranks 61–100. Genes with strong human evidence never leave for diversity's sake.

   This replaces hand-made pathway labels.
2. **Missing category check:** we cover 6 of the jury's 7 categories. For each major IBD theme in the enrichment report (including epithelial barrier, autophagy/intracellular microbial sensing, T-cell differentiation and fibrosis), count the genes in the top 100. If a theme has fewer than 3 genes, the guard-respecting MMR pulls in its best-scored genes.
3. **Coverage report:** Enrichr enrichment of the final 100 (KEGG, Reactome, GO BP) against the expressed-gene background. Themes are named from the enriched terms, not from a manual `THEMES` dict.

**Output:** `submission_v2.csv` (`rank,gene`, exactly 100 rows), `q6_coverage.csv`.

## Q7. Can we show it? (evaluation and rationale material)

**Evaluation sets** (frozen in `eval/`, never read before this step)
- KEGG hsa05321;
- regulatory-approved IBD targets (hdray's RegulatoryCore set);
- genetics-only positives that are not clinical labels.

**Reports**
1. **Does the system add anything beyond Open Targets?**
   - out-of-fold AUROC of `p_target` on clinical labels and on KEGG;
   - versus the same model trained on DE features only;
   - versus a random baseline.
2. **Ablations:** recall@100 and NDCG with each question removed in turn.
3. **Sensitivity:** weights × U(0.5, 1.5), 1,000 draws, giving top-100 stability (reuse hdray's code).
4. **Movement table:** genes promoted or demoted against an Open Targets-only ranking, and why (SHAP).
5. **Head-to-head:** submission 1, v1, the DE baseline and v2 on the same evaluation sets.
6. **Evidence cards:** one per top-100 gene, with each question's verdict and numbers.
7. **Automatic example-target pick:** the highest-ranked gene with `clinical` < 0.5 that passes Q1 (disease state), Q2 (both contrasts), Q3 (`ko_z` > 2, not low power) and Q4 (tractable, no safety flag). Write the OSMR card as well. Note that J's knockout does not recover OSMR; say so and explain it (the ligand comes from another cell).

**Decision rule for submitting** (set now). Run `python src/ranking_v2/compare.py --submitted Submission_1_actually_submited.csv --v2 <list>` for the anchored list and for the unconstrained list. The proxies are:
- recall@100 on regulatory-approved targets;
- recall@100 on Phase 3+ targets;
- recall@100 on genetics-only positives;
- NDCG@100 on approved targets (proxy for ranking quality).

The choice:
1. **Default:** submit the **anchored list** if it loses at most 1 gene on each recall and does not lower NDCG. By construction it should, since it has at most 10 swaps and is reordered.
2. **Unconstrained list:** submit it instead only if it **beats** the anchored list on at least two recalls and loses on none.
3. **Otherwise:** submit submission 1's list, reordered by the v2 score with no swaps, plus the new rationale.

Whichever list is chosen, the rationale gains, and the overlap stays close to the 28 hits already banked.

## Rationale outline (25 pts; one or two sentences per item)

| Criterion | Content | Source |
|---|---|---|
| Data use | Confound and within-CD contrast, donor-level statistics, ambient, composition, replication, regulators, communication | Q1, Q2 |
| Model use | Model benchmark (zero-shot Geneformer, zero-shot scGPT, fine-tuned Geneformer) chosen by a label-free criterion, confound test, knockout with nulls, its honest AUC, cross-fitted learner | Q1, Q3, Q5 |
| Ranking logic | Seven questions, a generic config, known targets used only as labels or evaluation, symmetric evidence, sensitivity | Q5, Q7 |
| Expression filter | Artefacts remove data credit only; class rule; negative clinical evidence; what the DE baseline ranked high and why it was dropped | Q2, Q4 |
| Example target | The automatically picked card + OSMR | Q7 |

## Sprint plan (Sunday; overrides any earlier plan)

**Hard stop: 10:45 London.** The team submits right after and records the video. The machine clock is Paris time (London + 1 h): check `date` and convert. If a step overruns its box, take its fallback, note it in `PROGRESS_7Q.md`, and move on.

**Reuse, do not rewrite.** Last night's v2-lite code is on branch `montana/ranking-v2`. Bring each file over with `git checkout montana/ranking-v2 -- <path>`, then split its outputs per question. Its outputs on disk (`out/RankingV2/`) are still valid inputs.

| File on `montana/ranking-v2` | Feeds |
|---|---|
| `src/ranking_v2/05_annotations.py` (ChEMBL ATC, Open Targets mechanisms, OmniPath ligand-receptor; cached in `out/RankingV2/cache/`) | Q2, Q4 |
| `src/ranking_v2/10_features.py` (DE both contrasts, disease states by rule, CollecTRI/PROGENy, ligand-receptor, specificity, knockout) | Q1, Q2, Q3 |
| `src/ranking_v2/15_human_evidence.py` (H with the ATC class rule, complex rule, IL-17 negative flag) | Q3 genetics, Q4 |
| `src/ranking_v2/20_score.py` (cross-fitted logistic A, score formula) | Q5 |
| `src/ranking_v2/30_select.py` (corroboration, expression filter, approved guarantee, MMR guard, themes) | Q5, Q6 |
| `src/ranking_v2/40_report.py` (ablations, sensitivity, movement, cards) | Q7 |
| `src/ranking_v2/compare.py` (decision rule; already on this branch) | Q7 |
| `src/ranking_v2/helical/` + `reports/helical/` (already on this branch) | Q1, Q3 |

**Agents (binding, the PC crashes otherwise):** at most **3 agents alive at once**, the main agent included, and at most **2 of them writing or running code at the same time**. Only one memory-heavy Python process per agent. The split:

| Agent | Role | Codes? | Works on |
|---|---|---|---|
| Main | Orchestrates, updates `PROGRESS_7Q.md`, applies the decision rule, commits | runs only `compare.py` and quick checks | all steps, sequencing |
| Sub-agent A | Pipeline: Q1–Q5 tables, scores, anchored and free lists (`src/pipeline/run_7q.py`) | yes | 09:35 → 10:10 |
| Sub-agent B | Q6–Q7: theme counts, report, cards, example target (`src/pipeline/report_7q.py`), reading A's output tables | yes, starts once A has written `q5_scores.csv` | 10:10 → 10:25 |

- While A codes, the main agent does not run heavy code; B may draft its script against the column contract below but only runs it after A finishes. Never more than A and B coding together.
- The rationale (10:25 → 10:40) is written by the main agent, no extra agent.
- **Column contract A → B:** `q1_gene.csv` … `q4_gene.csv` keyed on `gene`, each with `q<k>_score` in [0, 1], `q<k>_pass` (bool) and `reason_q<k>`; `q5_scores.csv` with `gene, score, H, A, A_spread, p_logistic, label, contrib_q1 … contrib_q4, in_submission1, in_anchored, in_free`.
- 10:40 → 10:45: main agent commits and writes the verdict in `PROGRESS_7Q.md`. Nothing new starts after 10:40.
- Each sub-agent gets a self-contained brief: files to read, exact outputs, the time box and its fallback.

| London time | Step | Output | Fallback |
|---|---|---|---|
| 09:25 → 09:35 | Read this spec, `EXPLANATION.txt` and `reports/helical/ASSETS.md`; check out the files above | — | — |
| 09:35 → 10:10 (A) | **Q1–Q4 as four tables**, each with a readable score in [0, 1] and a pass/fail flag. Q1 = disease-state marker + specificity. Q2 = DE in both contrasts + regulators + ligand-receptor. Q3 = knockout percentile + genetics. Q4 = clinical after rules + artefact/expression flags. Bound `ko_z` as Q5 says | `out/pipeline/q1_gene.csv` … `q4_gene.csv` | reuse `features.csv` columns as they are |
| 09:35 → 10:10 (A, same script) | **Q5:** the cross-fitted logistic model, the score formula, per-question contributions; **anchored selection** (≤ 10 swaps) and the unconstrained list | `out/pipeline/q5_scores.csv`, `submissions/submission_v2_anchored.csv`, `submissions/submission_v2_free.csv` | submission 1's list reordered by score, no swaps |
| 10:10 → 10:25 (B) | **Q6** theme counts; **Q7** comparisons with submission 1 (both lists), report, **Q1–Q7 card per top-100 gene**, example target (OSMR: Q1 F2 marker, Q2 both contrasts + OSM→OSMR, Q3 knockout z 6.7 + genetics 0.73, Q4 receptor with an antibody in trials) | `out/pipeline/report.md`, `reports/pipeline_7q/cards.csv` | cards for the top 30 only |
| 10:25 → 10:40 (main) | **Rationale** (≤ 450 words, structured by the seven questions) for the chosen list; update `MORNING.md` with the verdict and the exact files to submit | `reports/pipeline_7q/rationale.md` | adapt `reports/ranking_v2/rationale_v2.md` from branch `montana/ranking-v2` |

**Out of scope today:**
- LIANA (OmniPath pairs crossed with DE already give ligand-receptor);
- a new knockout screen;
- DE in non-focus compartments;
- the `config.yaml` refactor (keep constants at the top of each script).

Optional, only if ahead of schedule: scGPT embedding of the screen dataset `a4fc26b5` on Helical (about 0.65 credits), for a two-model knockout consensus.

## How to launch (any Claude account on this PC)

**Before launching:**
1. Same PC, folder `D:\BioHack`, branch `montana/pipeline-7-questions` (`git checkout montana/pipeline-7-questions`).
2. Auto mode on.
3. Helical is needed only for the optional scGPT step. If you use it, run `/mcp` → `plugin:helical-platform:helical` → Authenticate with Montana's Helical account.

**Launch line** (in a new conversation):

> Exécute la section "Sprint plan" de prompts/ranking_v2_pipeline.md. Lis d'abord tout le fichier, EXPLANATION.txt et reports/helical/ASSETS.md. Heure limite 10:45 London. Respecte la règle des agents (max 3 agents, max 2 qui codent en même temps).

**Resume:** if `PROGRESS_7Q.md` exists at the repo root, continue from its "Next action". Update it before and after every step, and commit after each step on this branch. Never push to `main`, never submit, never invent a number.

**Inputs that must exist on disk** (git-ignored, on Montana's PC):
- `out/RankingV2/` (features, human evidence, cache, helical);
- `out/Ranking/` (DE tables, validation sets);
- `out/DataAnalysis/` (EDA tables and data);
- `results/prior_evidence/v2/prior_targets_v2.csv`.
