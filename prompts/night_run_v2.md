# Night run: build submission-2 material while the team sleeps

You are the **lead agent**. Work autonomously and never stop to ask questions: the user is asleep. When a step fails or overruns its time box, take its fallback, write the choice in `MORNING.md`, and move on.

**Hard stop: 07:45 London time** (the machine clock is Paris time, +1 h, so 08:45 on the clock). Everything below must be finished, committed and summarised by then. The hackathon closes at 12:00 London time, and the team needs the morning to decide and submit.

## Resume protocol (the run may stop mid-way and be resumed by another Claude account)

Usage limits may cut this run off. A fresh session, possibly on another account, must be able to continue with no loss.

**On start:**
- If `PROGRESS.md` exists at the repo root, you are **resuming**.
- Run `git fetch` and check out `montana/ranking-v2`, pulling if the remote is ahead.
- Read `PROGRESS.md` and `out/RankingV2/helical/runs.md`.
- Skip every step marked done and continue from the first one that is not. Do not redo or overwrite finished work.

**While working:**
- Keep `PROGRESS.md` up to date at all times. **Update it before and after every step, not at the end.** It holds:
  - one line per step: `todo | in progress (started HH:MM) | done | failed → fallback`;
  - output files;
  - key numbers;
  - the exact next action.
- **Commit and push** `montana/ranking-v2` after every finished step, with `PROGRESS.md` included. A stop then loses at most one step.
- **Helical runs:** write the run ID, settings, dataset ID and credits into `out/RankingV2/helical/runs.md` **immediately after triggering**, before waiting on the run. Copy the same lines into `PROGRESS.md`, because `out/` is git-ignored.
  - A resumed session polls these runs with `getRunDetails`; it never re-triggers them.
  - Before any new trigger, check `listPendingConfirmations` and `listDagRuns` (`state: running`) so nothing is billed twice.
- **Large intermediate files** go to `out/RankingV2/` (git-ignored, stays on this machine). Make each script re-runnable, so a resumed session can rebuild anything missing.

## 0. Read first (≤ 10 min)

1. `prompts/ranking_v2_pipeline.md`: the design spec. Its "Scoring constraints", "Design rules", Q5 formula, Q6 guard and decision rule are **binding**.
2. `Helical Participant Brief.pdf`: scoring (overlap 35, ranking quality 15, functional 25, rationale 25).
3. `out/DataAnalysis/README.md`: binding EDA findings, summarised in section 2 of `prompts/ranking_v1.md`.
4. `out/Ranking/README.md` and `submissions/submission_v1_method.md`: what v1 does.
5. `.claude/CLAUDE.md`: code style (minimal comments) and environment.

**Context the files do not hold**
- **Leaderboard:** we are 1st with 61.22 (Overlap 19.6, Ranking 10.19, Functional 21.43 = 6/7 categories, Rationale 10 = Data 3, Model 2, Ranking logic 1, Filter 3, Example 1). **One submission is left**, and the best counts.
- **Helical feedback:**
  - grading is on an honest methodology and one well-explained example target;
  - lists mostly built from Open Targets score low on rationale;
  - pharma wants a system "not heavily injected with tailored biases".
- **The submitted (submission-1) CSV is not on disk yet.** It is probably hdray's `results/combined/combined_top100.csv` from `scripts/combine_rankings.py`: an RRF of prior, DE, J's list and the knockout, plus a corroboration rule. The submitted rationale is reproduced in section 6.
- **Teammate J's method** (code not pushed; her list is `submissions/submission_top100_v5_ot_finetuned_2screens_J.csv`):
  - Welch DE;
  - Open Targets;
  - specificity across 57 atlas labels;
  - Geneformer fine-tuned on 4 classes (fibro/macro × Healthy/Inflamed; 5,999 training cells, 58 held-out donors);
  - two knockout screens on 389 genes with 15 matched nulls.
  - **Model quality** (nearest-centroid separation fibro/macro; positive-control mean z fibro/macro):

    | Model | Separation | Positive-control z |
    |---|---|---|
    | Geneformer zero-shot | 0.66 / 0.59 | −0.44 / −0.06 |
    | scGPT zero-shot | 0.64 / 0.67 | 0.05 / 0.52 |
    | Geneformer fine-tuned | 0.77 / 0.63 | 1.53 / 0.76 |

  - Knockout AUC vs known targets: 0.55 (clinical), 0.58 (genetic).
  - The knockout does not recover TNF or OSMR.
  - IL17A/IL17RA were excluded because blocking them worsened Crohn's disease in trials.

## 1. Rules

- **Branch:** create `montana/ranking-v2` from `montana/data-analysis`. Commit `prompts/ranking_v2_pipeline.md` and this file first.
- **Commits and push:** commit and push after each milestone (see the resume protocol). Never push to `main` or anyone else's branch.
- **Never edit:**
  - `IBDverse_TI_atlas_300k_cells.h5ad` (open it with `backed="r"` only);
  - teammates' files (`scripts/`, other branches);
  - `src/ranking/` (v1 stays reproducible).
- **New code** goes in `src/ranking_v2/`, as numbered scripts runnable from the repo root with `.venv\Scripts\python.exe`, seed 0.
- **Outputs** go to `out/RankingV2/` (git-ignored, under `out/`). Small final CSVs go to `submissions/` with a `v2` in the name.
- **Code style:** minimal comments, no docstrings on small functions, no banners.
- **Memory:** at most two memory-heavy Python processes at once; never densify a full cells × genes matrix.
- **Sub-agents:** at most 2 in total. Use one, in the background, for the Helical track (section 4). Give it a self-contained prompt: copy sections 1 and 4, the relevant EDA rules, its time box, its exact output files, and the instruction to return files, key numbers, failures and fallbacks used.
- **Submissions:** never submit anything to the hackathon.

## 2. Priorities (do them in this order; each must leave a usable result)

| # | Deliverable | Time box | Fallback |
|---|---|---|---|
| P1 | `src/ranking_v2/` v2-lite list + `compare.py` | 2:00 | Simplify `A` to the logistic-regression baseline only |
| P2 | Rationale v2 (`submissions/rationale_v2.md`) | 1:00 | Write it for the submission-1 list (section 6) |
| P3 | Q7 report + example-target card | 0:45 | Ablation and movement table only |
| P4 | Helical track (background sub-agent, started first) | until 07:00 | Use J's numbers only |
| P5 | Deck skeleton (Slides artifact) | 0:15 | Slide outline in `MORNING.md` |
| P6 | `MORNING.md` + final commit + push | 0:15 | **Never skip** |

**Start P4 first,** because Helical runs take wall-clock time. Then do P1 → P6 while it runs.

## 3. P1: v2-lite list (`src/ranking_v2/`)

**Local inputs:**
- `results/prior_evidence/v2/prior_targets_v2.csv` (`c_clinical`, `c_genetics`, `c_animal`, `c_literature`, `exclude_reason`);
- `out/Ranking/data_score.csv`, `out/Ranking/ranking_all_candidates.csv`, `out/Ranking/hard_excluded.csv`;
- `out/Ranking/pseudobulk/` (DE tables);
- `out/Ranking/validation/` (`kegg_ibd.csv`, `approved_ibd_targets.csv`, `controls.csv`);
- EDA tables: `q3_collectri_tests.csv`, `q3_progeny_tests.csv`, `q3_*_markers.csv`, `q3_*_substate_tests.csv`, `genefilter_gene_table.csv`;
- `out/DataAnalysis/data/focus_subset.h5ad`.

**Scripts:**
1. **`10_features.py`**: one row per gene, from Q1/Q2 features:
   - DE effect in both contrasts, signed;
   - replication; `n_groups_up` / `n_groups_down`;
   - sub-state marker score, with disease-enriched states **chosen by rule**: share up in both contrasts, *r* > 0.2, q < 0.05;
   - TF activity for TFs (CollecTRI);
   - a flag for receptors and kinases in an active PROGENy pathway (use PROGENy's model weights from `q3_progeny_net.csv`);
   - cell-type specificity from `focus_subset.h5ad` (focus labels vs the reference cells);
   - the Helical knockout z if P4 delivered one, else whether the gene is in J's v5 list. Mark which, and **never** use it as a label.

   Data-credit masks (genes stay in): stress, ambient-in-fibroblasts, composition-only. Genetics is never masked.
2. **`20_score.py`**: the Q5 formula from the spec, **exactly**:
   - `H` = noisy-OR with weights 0.90/0.80/0.20/0.20;
   - `A` = rank percentile of a cross-fitted `p_target`;
   - `score = H·(0.8+0.4·A) + 0.3·A·(1−H)`. There is no `clinical_negative` input tonight, so it is 0.

   `p_target`:
   - labels = `c_clinical ≥ 0.45`;
   - features = everything from `10_features` except clinical;
   - L2 logistic regression **and** LightGBM; 5-fold cross-fitting × 20 seeds; average the two out-of-fold rank percentiles;
   - also save the logistic coefficients and SHAP values.

   Hard exclusions:
   - the generic artefact patterns;
   - the existing `exclude_reason` co-medication classes (documented as a limitation: not yet replaced by the ATC rule);
   - IL17A and IL17RA, through a "negative clinical outcome" flag (documented; it is the one hand-coded outcome tonight).
3. **`30_select.py`**: the top 300, the Q6 MMR guard (λ 0.8; swaps only in ranks 61–100 and only genes with H < 0.5; similarity = GO-BP Jaccard via gseapy libraries), and the missing-theme check (barrier, autophagy/microbial sensing, T-cell, trafficking, fibrosis, IL-10, JAK-STAT, TNF/NF-κB; fewer than 3 genes in a theme → pull in its best guard-respecting genes). Writes `submissions/submission_v2.csv` (`rank,gene`, exactly 100 unique rows) and `out/RankingV2/v2_detail.csv`.
4. **`compare.py [--submitted path/to/submission1.csv]`**: the decision rule from the spec.
   - **Reference:** the given CSV, or by default the union of `submissions/submission_v1_Montana.csv` and J's v5 list, scored as "union recall".
   - **Prints:**
     - recall@100 on approved targets;
     - recall@100 on genetics-only positives (`c_genetics ≥ 0.5` and `c_clinical < 0.45`);
     - NDCG@100 on approved targets;
     - KEGG hits;
     - the number of approved targets below rank 100 (must be 0);
     - genes gained and lost against the reference;
     - the verdict: **SUBMIT v2** or **KEEP submission 1 + rationale v2**.
   - **Writes:** `out/RankingV2/compare_report.md`.
   - **Check:** it must run in under 1 minute; the team runs it in the morning.

**Sanity checks** (write the results to the report):
- 100 unique genes;
- no hard-excluded gene;
- TNF, IL23A, IL12B, JAK1, ITGA4, ITGB7 present, and where;
- out-of-fold AUROC of `p_target` on the clinical labels **and on KEGG genes not used as labels**.

## 4. P4: Helical track (background sub-agent; the user approved spending credits, cap 20 credits)

**Load first:** the `helical-platform:check-credits` skill, then the skill for each run type (`compute-embeddings`, `fine-tune-model`, `in-silico-perturbation`), and follow them. Price every run with `listModels` before triggering it.

**Goal, in order of value; stop at the first item that cannot finish by 07:00:**
1. **Within-CD fine-tune: the methodological upgrade.**
   - Fine-tune Geneformer on **CD_uninflamed vs CD_inflamed** fibroblasts and macrophages, so the labels share one sample series and the confound cannot leak.
   - Cells: about 6k, at most 50 per donor per label, no `contam:`/`lowQ:` sub-clusters, raw counts with Ensembl IDs (`var['gene_ids']`), split by donor (GroupKFold-style held-out donors).
   - Report held-out-donor separation.
2. **Confound test of the healthy-vs-inflamed direction.** Embed held-out Healthy, CD_uninflamed and CD_inflamed cells with the new model. Report where CD_uninflamed falls.
3. **Knockout screen with that model.**
   - **Candidates by the generic rule** in the spec (Q3): up in both contrasts, or ligand/receptor, or upstream of an active pathway, **and** detected in ≥ 10% of a disease-enriched state's cells. About 150–250 genes, plus 15 expression-matched nulls.
   - **Axis:** inflamed → uninflamed.
   - **Scoring:** reuse the logic of `scripts/dev_pertubation/score_knockouts.py` (read it, copy it to `src/ranking_v2/`, do not edit the original); average per donor.
   - **Report positive controls** (TNF, JAK1, OSMR, IL23A, IL1B, TNFSF15) **as a result only, never for selection.**

**Outputs:** `out/RankingV2/helical/` with `ko_scores.csv` (gene, `ko_z`, `low_power`, `n_cells`, `n_donors`), `model_quality.csv` and `runs.md` (run IDs, credits, settings).

**Confirmations:** if a run needs a confirmation that the agent cannot resolve, or a step fails twice, stop the track and record it in `runs.md`. P1 then uses J's numbers.

## 5. P3: Q7 report and example target (`out/RankingV2/report.md`)

1. **Ablations:** recall@100 on approved targets and KEGG with each feature family removed (DE, sub-states, regulators, knockout, genetics, animal/literature).
2. **Sensitivity:** formula constants × U(0.5, 1.5), 500 draws, giving top-100 stability.
3. **Movement table:** v2 vs an `H`-only ranking. Genes promoted or demoted most, with their top SHAP features.
4. **What the DE baseline put on top and why v2 dropped it** (`out/Ranking/pseudobulk/baseline_top100.csv`).
5. **Example target:**
   - **Automatic pick:** the highest-ranked gene with `c_clinical < 0.45` that passes the disease-state, both-contrast and tractability-proxy checks (and `ko_z > 2` if P4 delivered).
   - **Also an OSMR card,** with numbers from the EDA: OSMR in 31% → 51% of fibroblasts, *r* +0.60, within-CD +0.41; OSM *r* +0.65, within-CD +0.53; anti-TNF non-response link.
   - **Each card** holds the Q1–Q4 evidence and numbers.

## 6. P2: Rationale v2 (`submissions/rationale_v2.md`, about half a page, ≤ 450 words)

Structure, one short paragraph each:
1. **Approach:** a seven-question system, with only the disease and the atlas in its config.
2. **Data use:** donor level; confound V = 0.94 and the within-CD contrast; replication; ambient; composition.
3. **Model use:** model benchmark with a label-free selection; within-CD fine-tune if P4 delivered; knockout with nulls; honest AUC; cross-fitted ranker.
4. **Ranking logic:** `H` × `A`, symmetric but bounded, known targets used only as labels or evaluation, sensitivity.
5. **Filtering:** artefacts remove data credit only; co-medication classes; negative clinical outcome (IL17A); what the DE baseline ranked high.
6. **Example target:** the best card.
7. **Limitations:** one line.

Use only numbers produced tonight or already in the repo. **Never invent a number;** write `[TBD]` where one is missing. Write a second variant, `rationale_v2_for_submission1.md`, for the case where the team keeps the submission-1 list.

**Submitted rationale of submission 1, for reference** (scored 10/25):
- *"Known biology carries the most weight: Open Targets … plus Amass."*
- Donor-level DESeq2 on fibroblasts and four macrophage groups; replication in both cohorts.
- *"Geneformer in-silico knockouts … used inside a teammate's composite ranking, and as a second screen that only breaks ties, because it agreed with no other evidence."*
- One strong genetic or clinical line is enough (TNF #4, ITGB7 #19). Data-only hits need two independent analyses (NAMPT, GBP1, HIF1A kept out).
- Left out: co-medication targets (ATP4A/B, FDPS, XDH, AGTR1), VDR, PTGS2, SOCS3, and drug links with no IBD biology.
- 17 approved targets, 20 Phase 3; 66 with genetics; 60 up in focus cells; 18/66 KEGG; themes JAK-STAT, IL-12/23, TNF/NF-κB, trafficking, innate sensing, IL-10/TGF-β, barrier, fibrosis.
- **No example target was given.**

## 7. P5: Deck skeleton

Call the Artifact tool with `action: "quickstart"` and `intent: "slides"`, then build a private 8-slide deck that follows the outline in the spec:
1. Problem and answer
2. The system
3. Data use
4. Model use
5. Ranking logic
6. Filters
7. Example target
8. Results and limits

Use `[TBD]` for morning numbers, and upload 2–3 EDA figures from `out/DataAnalysis/figures/` (`q2_confound_within_cd_scatter.png`, `q4_heatmap_rank_biserial.png`, `q3_progeny_heatmap.png`). If the Artifact tool fails, write the outline in `MORNING.md`.

## 8. P6: `MORNING.md` (repo root; commit it)

- **Status table:** P1–P6, done or partial or failed, with each fallback used.
- **Morning commands**, copy-paste ready:
  ```
  .venv\Scripts\python.exe src\ranking_v2\compare.py --submitted <path to submission-1 CSV>
  ```
  and what to do with each verdict.
- **Key numbers:** recall, NDCG, AUROC, Helical model quality, credits spent.
- **Open questions** for the team.
- **Deck link** and files to review.

Then push `montana/ranking-v2`.
