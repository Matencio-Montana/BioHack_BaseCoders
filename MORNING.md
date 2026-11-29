# Submission 2: what to submit (Sunday 29 Nov, written 09:50 London)

**Verdict (pre-set decision rule in `prompts/ranking_v2_pipeline.md`, Q7): submit the ANCHORED list.**

| Submit | File |
|---|---|
| Ranked list (100 rows, `rank,gene`) | `submissions/submission_v2_anchored.csv` (git-ignored; on Montana's PC) |
| Rationale (≤ 450 words, seven questions, example target OSMR) | `reports/pipeline_7q/rationale.md` |

## Why this list (all numbers from `out/pipeline/compare_*.txt` and `out/pipeline/report.md`)

| List | Overlap with sub. 1 | Approved | Phase 3+ | Genetics-only | KEGG | Approved NDCG |
|---|---|---|---|---|---|---|
| Submission 1 | 100 | 17 | 37 | 50 | 18 | 0.732 |
| **Anchored** | 90 | **18** | **38** | 50 | 16 | **0.813** |
| Free | 78 | 18 | 37 | 51 | 16 | 0.813 |
| Sub. 1 reordered | 100 | 17 | 37 | 50 | 18 | 0.792 |

- **Anchored passes the default rule:** it loses nothing on approved, Phase 3+ or genetics-only, and its NDCG is higher.
- **Free is not chosen:** compared with anchored it is one Phase 3+ target worse, so it does not beat anchored on two recalls without losing one.
- **The 10 swaps** (`out/pipeline/swaps.csv`):
  - In: IMPDH1, NCBP2, EGFR, SH2B3, IRF5, IRF8, ALOX5AP, IFNG, CIITA, PDGFB.
  - Out: CXCL1, STAT1, IL13, PTPN2, TNFSF11, IL1B, IL27, RIPK2, CUL1, IL7R.

## Known risk (the team decides)

- **KEGG drops from 18 to 16.** IL13, IL1B and STAT1 leave; IFNG comes in. KEGG is not one of the decision-rule proxies.
- **Some outgoing genes are plausible hidden hits.** PTPN2 has genetics 0.86 but A 0.02; RIPK2, IL27 and IL1B also leave. This is the blind risk of the 10 swaps.
- **Zero-overlap-risk alternative:** `submissions/submission_v2_sub1_reordered.csv`. It has submission 1's exact 100 genes, reordered by the v2 score (NDCG 0.792 vs 0.732), and the same rationale applies. In that case, change the Q5 sentence about the swaps.

## For teammates mixing with their own model

- **Method and how to mix:** `reports/pipeline_7q/METHODS.md`.
- **All 35,121 genes:** `out/pipeline/v2_gene_scores_for_mixing.csv`, with columns `score`, `H` and `A`. Fuse your prediction with `A`; `H` is Open Targets, so add it only once.

## Supporting material

- **Per-gene cards (Q1–Q7):** `reports/pipeline_7q/cards.md`, `cards.csv`.
- **Example target:** `reports/pipeline_7q/example_target.md`. OSMR is the automatic pick, and NFKBIA is the runner-up.
- **Full report:** `out/pipeline/report.md`, which covers model AUROC, ablation, sensitivity, movement and GO enrichment.
- **Code:**
  - `src/pipeline/run_7q.py` (Q1–Q5 and the three lists);
  - `src/pipeline/report_7q.py` (Q6–Q7);
  - the decision rule is `src/ranking_v2/compare.py`.
