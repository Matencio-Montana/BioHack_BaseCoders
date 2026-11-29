# PROGRESS_7Q

Hard stop 10:45 London; max 3 agents, max 2 coding at once (machine clock = Paris, London + 1 h).

- 09:26 London: read spec, EXPLANATION.txt, ASSETS.md. v2-lite scripts checked out from `montana/ranking-v2` and committed (`src/ranking_v2/*.py`, `reports/ranking_v2/rationale_v2*.md`).
- 09:32: sprint plan updated (10:45 stop, agent split). Nothing in `src/pipeline/` or `out/pipeline/` yet.

Facts checked on disk (use them, do not re-explore):
- `out/RankingV2/features.csv`: 35k genes x 36 feature columns (specificity `pct_*`, `de_primary_*`, `de_within_cd_*`, `both_contrasts_up/down`, `state_up/down_lfc`, `tf_activity_*`, `n_active_footprints`, `lr_receptor/ligand_score`, `ko_z` (raw z, 0 if low power/artefact/not screened), `ko_screened`). `max_pct_*` are percentages.
- `out/RankingV2/human_evidence.csv`: `H, c_clinical, c_clinical_raw, c_genetics, c_animal, c_literature, clinical_negative, drug, stage`. Only 2 genes have `clinical_negative = 1`.
- `out/RankingV2/scores.csv` = last night's run with raw `ko_z` (not bounded). OSMR: score 0.878, H 0.79, A 0.66, ko_z 6.74, genetics 0.73.
- No tractability column exists; Q4 "tractable" must use a stated proxy (any drug at any stage) or be omitted, said honestly.
- `src/ranking_v2/20_score.py` (cross-fit logistic, score formula, artefact regex) and `30_select.py` (corroboration, not-expressed filter, approved guarantee, MMR, themes; GO cache in `out/RankingV2/cache/go_bp_2023.json`) are the code to reuse.
- `compare.py --submitted Submission_1_actually_submited.csv --v2 <list>` overwrites `out/RankingV2/compare_report.md`: save stdout per list.

- `features.csv` `ko_z` already keeps only (gene, cell type) pairs with `source` in {de, progeny}; low power and artefacts set to 0.
- 09:35 London: sub-agent A launched (`src/pipeline/run_7q.py`, Q1–Q5, box → 10:10). Sub-agent B launched in draft-only mode (`src/pipeline/report_7q.py`, runs after A, box → 10:25). Main runs `compare.py` once A finishes.

- 09:42 London: A done (full version, no fallback; 60 s run + ablation). 93 positives, OOF AUROC 0.842; ablation: DE-only 0.718, no Q4 0.757, no Q1 0.863, no Q2 0.872. 10 swaps used (`out/pipeline/swaps.csv`); A added an "approved incoming first" rule (NCBP2), logged in `out/pipeline/CHANGELOG.md`. OSMR rank 29 (score 0.998, H 0.79, A 0.97, ko_z 6.74).
- 09:44: `compare.py` → `out/pipeline/compare_{anchored,free,reordered}.txt`. Anchored vs submission 1: approved 18 vs 17, Phase 3+ 38 vs 37, genetics-only 50 vs 50, approved NDCG 0.813 vs 0.732, KEGG 16 vs 18 (lost IL13, IL1B, STAT1; gained IFNG). Free: 18 / 37 / 51, NDCG 0.813, overlap 78. Reordered: 17 / 37 / 50, NDCG 0.792.
- **Decision rule → ANCHORED list** (passes default; free loses 1 Phase 3+ vs anchored, so it does not beat it on two recalls with no loss).
- B's first run (09:41) happened while A was running → void; B told to re-run on final tables (box 10:25).

- 09:48: B done (re-run on final tables; 100 cards; example target = OSMR by the automatic rule, runner-up NFKBIA; no theme < 3 genes; sensitivity median 83 vs free / 78 vs anchored; A on unlabeled KEGG 0.858 vs H alone 0.954).
- 09:50: rationale `reports/pipeline_7q/rationale.md` (445 words) and `MORNING.md` written.
- Optional scGPT step skipped: the Helical MCP is not authenticated in this session.

**VERDICT: submit `submissions/submission_v2_anchored.csv` + `reports/pipeline_7q/rationale.md`** (rule default; risk: KEGG 16 vs 18, PTPN2/IL1B/IL13 out). Zero-risk alternative: `submission_v2_sub1_reordered.csv`. See `MORNING.md`.

Next action: none; the team submits and records the video.
