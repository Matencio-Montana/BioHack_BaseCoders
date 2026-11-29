# PROGRESS_7Q

Hard stop 10:45 London; max 3 agents, max 2 coding at once (machine clock = Paris, London + 1 h).

- 09:26 London: T0. Read spec, EXPLANATION.txt, ASSETS.md. Checked out v2-lite scripts from `montana/ranking-v2`.
- Q1–Q5 built in one script `src/pipeline/run_7q.py` from `out/RankingV2/features.csv` + `human_evidence.csv` (fallback "reuse features.csv columns" for Q1–Q4; no LIANA, no new DE, per sprint scope).

Next action: run `src/pipeline/run_7q.py`, then compare.py on both lists.
