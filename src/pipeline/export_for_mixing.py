"""Slim per-gene table of the v2 pipeline for teammates who fuse it with their own model.

Usage (from repo root): python src/pipeline/export_for_mixing.py
Output: out/pipeline/v2_gene_scores_for_mixing.csv
"""
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "out/pipeline"
HE = ROOT / "out/RankingV2/human_evidence.csv"

COLUMNS = ["gene", "ensembl_id", "rank_score", "rank_A", "score", "H", "A", "A_spread", "p_logistic", "label",
           "c_clinical", "c_genetics", "c_animal", "c_literature", "clinical_negative", "drug", "stage",
           "ko_z", "ko_pct", "ko_screened", "contrib_q1", "contrib_q2", "contrib_q3", "contrib_q4",
           "q1_pass", "q2_pass", "q3_pass", "q4_pass", "hard_exclude", "not_expressed", "fails_corroboration",
           "eligible", "in_submission1", "rank_anchored"]


def main():
    t = pd.read_csv(OUT / "q5_scores.csv", low_memory=False)
    ids = pd.read_csv(HE, usecols=["gene", "ensembl_id"]).drop_duplicates("gene")
    t = t.merge(ids, on="gene", how="left")
    t["rank_score"] = t["score"].rank(ascending=False, method="first").astype(int)
    t["rank_A"] = t["A"].rank(ascending=False, method="first").astype(int)
    t["hard_exclude"] = t["hard_exclude"].fillna("")
    t = t[COLUMNS].sort_values("rank_score")
    t.round(4).to_csv(OUT / "v2_gene_scores_for_mixing.csv", index=False)
    print(f"{len(t)} genes, eligible {int(t['eligible'].sum())}, with Ensembl id {int(t['ensembl_id'].notna().sum())}")


if __name__ == "__main__":
    main()
