# Night run v2: progress

Branch `montana/ranking-v2`. Prompt: `prompts/night_run_v2.md`. Hard stop 07:45 London (08:45 Paris clock).
Started 04:32 Paris clock.

| Step | Status | Outputs / notes |
|---|---|---|
| Setup (branch, prompts) | done 04:32 | commit 07c9e09 |
| P4 Helical track (background sub-agent) | in progress (started 04:35) | `out/RankingV2/helical/`; run IDs below |
| P1 v2-lite list + compare.py | done 04:47 | `src/ranking_v2/` 05→10→15→20→30, `compare.py`. `submissions/submission_v2.csv` (git-ignored folder; tracked copy in `reports/ranking_v2/`). Logistic A: OOF AUROC 0.847 on clinical labels, 0.859 on unlabeled KEGG genes. LightGBM 0.57 (overfits 93 positives), so A = logistic only. Provisional compare vs v1 and J v5 (no submission-1 CSV yet): approved 18 vs 17/11, phase3+ 37 vs 32/16, genetics-only 51 vs 42/54, approved NDCG 0.81 vs 0.75/0.42 → strict best-of rule says KEEP (genetics-only −3 vs J); decide with the real CSV |
| P2 rationale v2 | draft done 04:52 | `reports/ranking_v2/rationale_v2.md` (664 words, trim to ~450 once Helical numbers are in) and `rationale_v2_for_submission1.md` (531 words); copies in `submissions/` |
| P3 Q7 report + example target | done 04:50 | `out/RankingV2/report.md` (copy `reports/ranking_v2/report.md`): sensitivity median overlap 98/100; atlas brings in 11 genes vs H-only; ablations barely move proxies; auto example pick = none (OSMR misses by clinical = 0.45 exactly) → OSMR card |
| P5 deck skeleton | done 04:55 | Slides artifact https://claude.ai/artifact/K4jG8wrU2Pxjky5HBN7SLf (private), 8 slides, [TBD] on model/example slides; sources in `reports/ranking_v2/deck/project/` |
| P6 MORNING.md + push | todo | |

## Helical runs (copied from out/RankingV2/helical/runs.md)

- Run 1: `mcp-2026-11-29T03-42-19-080Z-2ebpcs`, finetuning gf-12L-40M-i2048 -> `gf12L_IBD_withinCD_fibromacro_4class` (train 80ff7252, val 1a7c2f11), 0.83 credits, approved 04:42 clock

## Next action

Wait for the Helical sub-agent (fine-tune done; confound test + knockout screen running). Then: re-run 10 → 15 → 20 → 30 → 40 → compare, fill [TBD] in rationale_v2.md, trim it, update deck slides model/example, write MORNING.md, push.