# Night run v2: progress

Branch `montana/ranking-v2`. Prompt: `prompts/night_run_v2.md`. Hard stop 07:45 London (08:45 Paris clock).
Started 04:32 Paris clock.

| Step | Status | Outputs / notes |
|---|---|---|
| Setup (branch, prompts) | done 04:32 | commit 07c9e09 |
| P4 Helical track (background sub-agent) | in progress (started 04:35) | `out/RankingV2/helical/`; run IDs below |
| P1 v2-lite list + compare.py | in progress (started 04:36) | `05_annotations.py` done (128 drugs, 77 with ATC; 3,657 ligand-receptor pairs), `10_features.py` done (33.8k genes x 36 features; disease states by rule F2 F3 F12 M6 M13), `15_human_evidence.py` done (ATC rule stripped 81 genes, complex rule 4, IL17A/IL17RA negative), `20_score.py` running, `30_select.py` + `compare.py` written |
| P2 rationale v2 | todo | `submissions/rationale_v2.md`, `submissions/rationale_v2_for_submission1.md` |
| P3 Q7 report + example target | todo | `out/RankingV2/report.md` |
| P5 deck skeleton | todo | Slides artifact |
| P6 MORNING.md + push | todo | |

## Helical runs (copied from out/RankingV2/helical/runs.md)

- Run 1: `mcp-2026-11-29T03-42-19-080Z-2ebpcs`, finetuning gf-12L-40M-i2048 -> `gf12L_IBD_withinCD_fibromacro_4class` (train 80ff7252, val 1a7c2f11), 0.83 credits, approved 04:42 clock

## Next action

Finish `20_score.py`, run `30_select.py` and `compare.py`, then P2 rationale. Order to re-run P1: 05 -> 10 -> 15 -> 20 -> 30 -> compare.
