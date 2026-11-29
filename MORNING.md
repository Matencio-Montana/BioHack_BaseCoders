# Morning brief: submission 2

Branch `montana/ranking-v2` (pushed). Live status: `PROGRESS.md`. Hackathon closes **12:00 London**. One submission left; the best of the two counts.

## Status

| Step | Status | Where |
|---|---|---|
| v2 list + comparison script | done | `submissions/submission_v2.csv` (copy: `reports/ranking_v2/submission_v2.csv`), `src/ranking_v2/` |
| Rationale v2 (444 words) | draft, `[TBD]` for Helical numbers | `reports/ranking_v2/rationale_v2.md` |
| Rationale for the submission-1 list | draft | `reports/ranking_v2/rationale_v2_for_submission1.md` |
| Q7 report | done | `reports/ranking_v2/report.md` |
| Deck (8 slides, private) | done, `[TBD]` on the Model and Example slides | https://claude.ai/artifact/K4jG8wrU2Pxjky5HBN7SLf |
| Helical (within-Crohn's fine-tune + knockout) | see section "Helical" below | `out/RankingV2/helical/runs.md` |

## Do this first (5 min)

1. Get the **submission-1 CSV** (the list that scored 61.22) from hdray. It is probably `results/combined/combined_top100.csv` from `scripts/combine_rankings.py`.
2. Run:
   ```
   .venv\Scripts\python.exe src\ranking_v2\compare.py --submitted <path to submission-1 CSV>
   ```
3. Read the verdict line:
   - **SUBMIT v2** → submit `submissions/submission_v2.csv` + `reports/ranking_v2/rationale_v2.md`.
   - **KEEP submission 1 + rationale v2** → submit the submission-1 CSV + `reports/ranking_v2/rationale_v2_for_submission1.md` (fill the OSMR rank from that CSV).

   **The rule:** v2 must lose at most 1 hit on each recall proxy (approved targets, Phase 3+, genetics-only) and keep the approved-target NDCG within 0.02. This rule is fixed in `prompts/ranking_v2_pipeline.md`.

Without the CSV, `compare.py` compares v2 with your v1 and J's v5 and takes the best of the two **on each metric**, which is a stricter bar than any single list. Tonight's result:

| | approved | Phase 3+ | genetics-only | KEGG | approved NDCG |
|---|---|---|---|---|---|
| v2 | 18 | 37 | 51 | 16 | 0.81 |
| v1 Montana | 17 | 32 | 42 | 15 | 0.75 |
| v5 J | 11 | 16 | 54 | 15 | 0.42 |

v2 beats v1 on everything and J on everything except genetics-only (−3). So the strict rule says KEEP. The real decision is against the submission-1 CSV.

## Key numbers (for the rationale and the video)

- **Target-likeness model A** (cross-fitted logistic, 93 clinical labels):
  - out-of-fold AUROC 0.85;
  - 0.86 on KEGG IBD genes never used as labels;
  - LightGBM 0.57, dropped because it overfits.
- **Atlas vs human evidence alone:** the atlas brings in 11 genes (TNFAIP3, TNFRSF1A, IRF1, GATA3, CCR5, TLR4, BANK1, IFIH1, IL1R2, JAZF1, RASGRP1). Ablations barely change the hit proxies; human evidence carries membership by design.
- **Stability:** with formula constants ±50%, the median top-100 overlap is 98.
- **Generic clinical rules:** the ATC class rule removed credit from 81 genes, with the same effect as the teammates' hand exclusions. The complex rule halved credit for 4 genes (thalidomide → CRBN, CUL4A, DDB1, RBX1). IL17A/IL17RA are the one hand-coded flag.
- **Coverage:** 9 of 9 IBD themes are covered, each by ≥ 5 genes.
- **Example target:** OSMR (v2 rank 29). The automatic pick found no gene with clinical < 0.45 that passes every check (OSMR's clinical score is exactly 0.45).

## Helical

The within-Crohn's fine-tune succeeded: model `gf12L_IBD_withinCD_fibromacro_4class`, 0.83 credits. The knockout screen and confound test results are in `out/RankingV2/helical/` (see `runs.md`). This section is updated at the end of the night run.

## Decisions taken tonight (say them honestly in the rationale)

- **`A` excludes human-evidence features** (genetics, animal, literature), so it measures only what the atlas says.
- **`A` uses logistic regression only.** LightGBM's cross-validated AUROC was 0.57. This was decided on training-label CV, not on evaluation sets.
- **Two rules added after the first run:**
  - the approved/Phase 3 guarantee, because S1PR5 had fallen out and the spec says approved targets must stay;
  - the expression filter, whose 0.25% threshold was set after seeing that it removes MC2R.
- **`submissions/` is git-ignored** (your `.gitignore`). Tracked copies of all deliverables are in `reports/ranking_v2/`.

## Open questions for the team

- Which list scored 61.22? (CSV needed.)
- J: push `bio_hack.py` / `fm_*.py` and `fm_scores.csv` if the team wants her knockout numbers too.
- Does the video have a length limit?
