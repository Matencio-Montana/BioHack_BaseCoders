"""Rank in-silico knockout results and compare them with the DESeq2 baseline.

Reads the per-screen scores written by score_knockouts.py (it does not rerun it), plus
pertubation_candidates.csv and the pseudobulk baseline_top100.csv, and writes:

  model_vs_deseq.csv                    every scored gene, with model rank, DE rank, tier
  model_top100_<screen>.csv             top 100 per screen, with scores and tier
  model_top100.csv                      top 100 pooled across screens (rank, gene), same
                                        format as baseline_top100.csv
  model_top100_detail.csv               the pooled top 100 with scores
  model_vs_deseq_top100_overlap.csv     genes in both the model and DESeq2 top 100

Ranking
  model_score = min(z_null, z_direction). A gene only ranks high if its knockout moves
  cells further than the null (random-gene) knockouts AND points them toward healthy.
  Genes are excluded if they are low_power, or flagged as likely rank-encoding artifacts:
  very highly / broadly expressed genes whose removal reshuffles the whole Geneformer rank
  encoding (a fixed list, plus n_expr >= 85 with mean_move_size > 0.4).

Tiers
  A: strong      z_null > 2 and z_direction > 2
  B: suggestive  z_null > 1.5 and z_direction > 1.5
  none           everything else (within the range that null genes reach)

Usage
  python scripts/rank_perturbations.py
  python scripts/rank_perturbations.py --top 50 --out-dir results/perturbation
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom, spearmanr

# screen name in scores_<screen>.csv -> cell_type label in pertubation_candidates.csv
SCREENS = {"Fibroblasts": "Fibroblasts", "Macrophages_CD163_hi": "Macrophages"}

ARTIFACT_GENES = {"B2M", "FTH1", "SAT1", "ACTB", "FTL", "TMSB4X", "S100A11"}
ARTIFACT_MIN_EXPR = 85        # n_expr out of 100 cells
ARTIFACT_MIN_MOVE = 0.4       # mean_move_size
TIER_A, TIER_B = 2.0, 1.5


def score_screen(scores: pd.DataFrame, cands: pd.DataFrame) -> pd.DataFrame:
    m = scores.merge(
        cands[["gene", "best_std_effect", "max_log2fc", "stress_gene", "replicated_any"]],
        left_on="perturbation", right_on="gene", how="left",
    ).drop(columns="gene")
    m = m[~m["low_power"]].copy()

    m["model_score"] = np.minimum(m["z_null"], m["z_direction"])
    m["housekeeping_flag"] = m["perturbation"].isin(ARTIFACT_GENES) | (
        (m["n_expr"] >= ARTIFACT_MIN_EXPR) & (m["mean_move_size"] > ARTIFACT_MIN_MOVE)
    )
    m["model_rank"] = m["model_score"].rank(ascending=False)
    m["de_rank"] = m["best_std_effect"].rank(ascending=False)
    m["rank_product"] = np.sqrt(m["model_rank"] * m["de_rank"])

    strong = (m["z_null"] > TIER_A) & (m["z_direction"] > TIER_A)
    sugg = (m["z_null"] > TIER_B) & (m["z_direction"] > TIER_B)
    m["tier"] = np.select(
        [strong & ~m["housekeeping_flag"], sugg & ~m["housekeeping_flag"], m["housekeeping_flag"]],
        ["A: strong", "B: suggestive", "artifact?"],
        "none",
    )
    return m


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--scores-dir", default="results/perturbation")
    ap.add_argument("--candidates", default="pertubation_candidates.csv")
    ap.add_argument("--baseline", default="results/pseudobulk/baseline_top100.csv")
    ap.add_argument("--out-dir", default="results/perturbation")
    ap.add_argument("--top", type=int, default=100)
    args = ap.parse_args()

    scores_dir, out_dir = Path(args.scores_dir), Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    cands = pd.read_csv(args.candidates)
    n = args.top

    per_screen = []
    for screen, cell_type in SCREENS.items():
        f = scores_dir / f"scores_{screen}.csv"
        if not f.exists():
            print(f"skip {screen}: {f} not found")
            continue
        # drop score_knockouts.py's own rank (by z_null alone); we re-rank below
        scores = pd.read_csv(f).drop(columns=["rank"], errors="ignore")
        m = score_screen(scores, cands[cands["cell_type"] == cell_type])
        m.insert(0, "screen", screen)
        per_screen.append(m)

        rho = spearmanr(m["model_score"], m["best_std_effect"], nan_policy="omit")
        print(f"{screen}: {len(m)} genes | model_score vs DESeq2 effect rho={rho.statistic:+.3f} "
              f"(p={rho.pvalue:.2g}) | tiers {m['tier'].value_counts().to_dict()}")

        top = (m[~m["housekeeping_flag"] & m["model_score"].notna()]
               .sort_values("model_score", ascending=False).head(n)
               .rename(columns={"perturbation": "gene"}))
        top.insert(0, "rank", range(1, len(top) + 1))
        top[["rank", "gene", "model_score", "z_null", "z_direction", "shift_frac_of_gap", "n_expr",
             "tier", "de_rank", "best_std_effect"]].round(4).to_csv(
            out_dir / f"model_top{n}_{screen}.csv", index=False)

    allm = pd.concat(per_screen)
    allm[["screen", "perturbation", "n_expr", "shift_frac_of_gap", "z_null", "z_direction",
          "model_score", "model_rank", "best_std_effect", "max_log2fc", "de_rank", "rank_product",
          "stress_gene", "housekeeping_flag", "tier"]].sort_values(["screen", "model_rank"]).to_csv(
        out_dir / "model_vs_deseq.csv", index=False)

    # Pooled top N across screens; a gene screened in both keeps its better score.
    best = (allm[~allm["housekeeping_flag"] & allm["model_score"].notna()]
            .sort_values("model_score", ascending=False).drop_duplicates("perturbation"))
    top = best.head(n).rename(columns={"perturbation": "gene", "screen": "group"})
    top.insert(0, "rank", range(1, len(top) + 1))
    top[["rank", "gene"]].to_csv(out_dir / f"model_top{n}.csv", index=False)
    top[["rank", "gene", "group", "z_null", "z_direction", "model_score", "shift_frac_of_gap",
         "n_expr", "best_std_effect", "de_rank", "tier"]].to_csv(
        out_dir / f"model_top{n}_detail.csv", index=False)

    # Overlap with DESeq2 baseline. Universe = genes actually screened (all already DE
    # candidates), so a genome-wide universe would overstate significance.
    base = pd.read_csv(args.baseline)
    universe = best["perturbation"].nunique()
    base_in = base[base["gene"].isin(best["perturbation"])]
    ov = top.merge(base, on="gene", suffixes=("_model", "_deseq"))
    k = len(ov)
    expected = len(top) * len(base_in) / universe
    p = hypergeom.sf(k - 1, universe, len(base_in), len(top))
    ov.to_csv(out_dir / f"model_vs_deseq_top{n}_overlap.csv", index=False)

    print(f"\npooled top {n}: {top['group'].value_counts().to_dict()} | "
          f"score at #{len(top)}: {top['model_score'].iloc[-1]:.2f}")
    print(f"overlap with DESeq2 top list: {k} (expected by chance {expected:.1f}, "
          f"hypergeometric p={p:.3g}; universe {universe} screened genes)")
    print(ov[["gene", "rank_model", "rank_deseq", "group", "model_score", "tier"]]
          .sort_values("rank_model").round(2).to_string(index=False))


if __name__ == "__main__":
    main()
