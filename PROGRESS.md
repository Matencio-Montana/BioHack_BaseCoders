# Night run v2: progress

Branch `montana/ranking-v2`. Prompt: `prompts/night_run_v2.md`. Hard stop 07:45 London (08:45 Paris clock).
Started 04:32 Paris clock.

| Step | Status | Outputs / notes |
|---|---|---|
| Setup (branch, prompts) | done 04:32 | commit 07c9e09 |
| P4 Helical track (background sub-agent) | done, partial (sub-agent stalled ~05:05 clock) | fine-tune OK; held-out separation AUC 0.51 (not separating); knockout fibro 41/118 z>2 vs 0/15 nulls, OSMR z 6.7; integrated as ko_z feature (rule-selected genes only); 2.55 credits |
| P1 v2-lite list + compare.py | done 04:47 | `src/ranking_v2/` 05→10→15→20→30, `compare.py`. `submissions/submission_v2.csv` (git-ignored folder; tracked copy in `reports/ranking_v2/`). Logistic A: OOF AUROC 0.847 on clinical labels, 0.859 on unlabeled KEGG genes. LightGBM 0.57 (overfits 93 positives), so A = logistic only. Provisional compare vs v1 and J v5 (no submission-1 CSV yet): approved 18 vs 17/11, phase3+ 37 vs 32/16, genetics-only 51 vs 42/54, approved NDCG 0.81 vs 0.75/0.42 → strict best-of rule says KEEP (genetics-only −3 vs J); decide with the real CSV |
| P2 rationale v2 | draft done 04:52 | `reports/ranking_v2/rationale_v2.md` (664 words, trim to ~450 once Helical numbers are in) and `rationale_v2_for_submission1.md` (531 words); copies in `submissions/` |
| P3 Q7 report + example target | done 04:50 | `out/RankingV2/report.md` (copy `reports/ranking_v2/report.md`): sensitivity median overlap 98/100; atlas brings in 11 genes vs H-only; ablations barely move proxies; auto example pick = none (OSMR misses by clinical = 0.45 exactly) → OSMR card |
| P5 deck skeleton | done 04:55 | Slides artifact https://claude.ai/artifact/K4jG8wrU2Pxjky5HBN7SLf (private), 8 slides, [TBD] on model/example slides; sources in `reports/ranking_v2/deck/project/` |
| P6 MORNING.md + push | done 09:25 clock (past the 08:45 hard stop: the agent's clock reading was wrong overnight) | `MORNING.md` |

## Helical runs (copied from out/RankingV2/helical/runs.md)

- Run 1: `mcp-2026-11-29T03-42-19-080Z-2ebpcs`, finetuning gf-12L-40M-i2048 -> `gf12L_IBD_withinCD_fibromacro_4class` (train 80ff7252, val 1a7c2f11), 0.83 credits, approved 04:42 clock, succeeded 04:47
- Run 2: `mcp-2026-11-29T03-50-23-912Z-659bny`, embedding with fine-tuned `gf12L_IBD_withinCD_fibromacro_4class` v1 on KO screen dataset a4fc26b5 (30,958 cells), 0.52 credits, approved 04:50 clock
- Run 3: `mcp-2026-11-29T03-50-24-758Z-kexaaz`, embedding with zero-shot gf-12L-40M-i2048 on a4fc26b5, 0.52 credits, approved 04:50 clock (runs 2 and 3 succeeded 04:55)
- Run 4: `mcp-2026-11-29T03-58-38-690Z-bfn05x`, embedding with fine-tuned model on train set 80ff7252 (6,100 cells), 0.34 credits, approved 04:58 clock
- Run 5: `mcp-2026-11-29T03-58-39-544Z-o5nes2`, embedding with zero-shot gf-12L-40M-i2048 on train set 80ff7252, 0.34 credits, approved 04:58 clock

## Next action

Team: run `compare.py --submitted <submission-1 CSV>` and follow `MORNING.md`.