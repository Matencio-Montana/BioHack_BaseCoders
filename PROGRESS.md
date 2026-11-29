# Night run v2: progress

Branch `montana/ranking-v2`. Prompt: `prompts/night_run_v2.md`. Hard stop 07:45 London (08:45 Paris clock).
Started 04:32 Paris clock.

| Step | Status | Outputs / notes |
|---|---|---|
| Setup (branch, prompts) | done 04:32 | commit 07c9e09 |
| P4 Helical track (background sub-agent) | in progress (started 04:35) | `out/RankingV2/helical/`; run IDs below |
| P1 v2-lite list + compare.py | done 04:47 | `src/ranking_v2/` 05→10→15→20→30, `compare.py`. `submissions/submission_v2.csv` (git-ignored folder; tracked copy in `reports/ranking_v2/`). Logistic A: OOF AUROC 0.847 on clinical labels, 0.859 on unlabeled KEGG genes. LightGBM 0.57 (overfits 93 positives), so A = logistic only. Provisional compare vs v1 and J v5 (no submission-1 CSV yet): approved 18 vs 17/11, phase3+ 37 vs 32/16, genetics-only 51 vs 42/54, approved NDCG 0.81 vs 0.75/0.42 → strict best-of rule says KEEP (genetics-only −3 vs J); decide with the real CSV |
| P2 rationale v2 | todo | `submissions/rationale_v2.md`, `submissions/rationale_v2_for_submission1.md` |
| P3 Q7 report + example target | in progress (started 04:50) | `out/RankingV2/report.md` |
| P5 deck skeleton | todo | Slides artifact |
| P6 MORNING.md + push | todo | |

## Helical runs (copied from out/RankingV2/helical/runs.md)

- Run 1: `mcp-2026-11-29T03-42-19-080Z-2ebpcs`, finetuning gf-12L-40M-i2048 -> `gf12L_IBD_withinCD_fibromacro_4class` (train 80ff7252, val 1a7c2f11), 0.83 credits, approved 04:42 clock

## Next action

Finish `40_report.py` (running), then P2 rationale (`reports/ranking_v2/rationale_v2.md` + `rationale_v2_for_submission1.md`, copies in `submissions/`). When the Helical sub-agent delivers `out/RankingV2/helical/ko_scores_best.csv`, re-run 10 → 15 → 20 → 30 → 40 → compare.