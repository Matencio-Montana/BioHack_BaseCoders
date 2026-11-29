"""Part 1 of the ranking combination: inspect the 4 input rankings before combining.

Inputs (read only):
  prior    results/combined/prior_ibd/prior_targets_ibd.csv   Open Targets + Amass (v2, mis-links removed), full ranking
  de       results/pseudobulk/baseline_ranked_all.csv         pseudobulk DESeq2, sig-up genes only
  fm_ko    results/combined/inputs/model_top100.csv           Geneformer knockout screen on DE candidates
                                                              (scripts/rank_perturbations.py), top 100
  readme2  results/combined/inputs/geneformer_top100.csv      composite submission (readme-2.md): own DE +
                                                              Open Targets + fine-tuned Geneformer boost, top 100
  v1       results/combined/inputs/submission_v1_Montana.csv  submission v1 = prior (+) DE, top 100

Output: results/combined/inspection/  (overlap tables, sanity-check positions, report.md)
"""
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

REPO = Path(__file__).resolve().parents[1]
RES = REPO / "results"
OUT = RES / "combined" / "inspection"

CD_APPROVED = ["TNF", "IL12B", "IL23A", "ITGA4", "ITGB7", "JAK1", "NR3C1", "DHFR"]
CD_RISK = ["NOD2", "ATG16L1", "IRGM", "IL23R", "TNFSF15"]
UC_APPROVED = ["S1PR1", "S1PR5"]   # ozanimod / etrasimod (UC only)


def md(df, index=True):
    """Markdown table without the optional tabulate dependency."""
    d = df.reset_index() if index else df
    head = "| " + " | ".join(map(str, d.columns)) + " |"
    sep = "|" + "---|" * len(d.columns)
    body = ["| " + " | ".join("" if pd.isna(v) else (f"{v:g}" if isinstance(v, float) else str(v))
                              for v in r) + " |" for r in d.itertuples(index=False)]
    return "\n".join([head, sep] + body)


def load_rankings():
    pr = pd.read_csv(RES / "combined/prior_ibd/prior_targets_ibd.csv")
    pr = pr[pr["rank"].notna()].rename(columns={"symbol": "gene"})
    de = pd.read_csv(RES / "pseudobulk/baseline_ranked_all.csv")
    ko = pd.read_csv(RES / "combined/inputs/model_top100.csv")
    r2 = pd.read_csv(RES / "combined/inputs/geneformer_top100.csv")
    v1 = pd.read_csv(RES / "combined/inputs/submission_v1_Montana.csv")
    out = {}
    for name, d in [("prior", pr), ("de", de), ("fm_ko", ko), ("readme2", r2), ("v1", v1)]:
        d = d.sort_values("rank").drop_duplicates("gene")
        out[name] = pd.Series(np.arange(1, len(d) + 1), index=d["gene"].values, name=name)
    return out, pr


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    R, pr = load_rankings()
    names = list(R)
    lines = ["# Part 1: input inspection", ""]

    lines += ["## Sizes", "", "| ranking | genes |", "|---|---|"]
    lines += [f"| {n} | {len(R[n])} |" for n in names]

    rows = []
    for a, b in combinations(names, 2):
        shared = R[a].index.intersection(R[b].index)
        rho = spearmanr(R[a][shared], R[b][shared]).statistic if len(shared) > 2 else np.nan
        ta, tb = set(R[a].index[:100]), set(R[b].index[:100])
        # Same comparison restricted to each pair's top 100 (fair for the top-N lists)
        s100 = sorted(ta & tb)
        rho100 = spearmanr(R[a][s100], R[b][s100]).statistic if len(s100) > 2 else np.nan
        rows.append({"a": a, "b": b, "n_shared": len(shared), "spearman_shared": rho,
                     "top100_shared": len(ta & tb), "jaccard_top100": len(ta & tb) / len(ta | tb),
                     "spearman_within_top100_shared": rho100})
    ov = pd.DataFrame(rows)
    ov.round(3).to_csv(OUT / "pairwise_overlap.csv", index=False)
    lines += ["", "## Pairwise overlap", "", md(ov.round(3), index=False)]

    # Where do the top-100-list genes sit in the full prior ranking?
    lines += ["", "## Prior rank of genes in each top-100 list", ""]
    cand = set(pd.read_csv(REPO / "pertubation_candidates.csv")["gene"])
    for n in ["de", "fm_ko", "readme2", "v1"]:
        top = R[n].index[:100]
        prk = R["prior"].reindex(top)
        lines.append(f"- {n}: in pertubation_candidates.csv (DE-derived knockout pool): {len(set(top) & cand)}; "
                     f"in DE ranked list: {len(set(top) & set(R['de'].index))}")
        lines.append(f"- {n}: median prior rank {prk.median():.0f}; "
                     f"in prior top 100: {(prk <= 100).sum()}, top 300: {(prk <= 300).sum()}, "
                     f"top 1000: {(prk <= 1000).sum()}, not ranked: {prk.isna().sum()}")

    # Sanity-check positions
    genes = CD_APPROVED + UC_APPROVED + CD_RISK
    pos = pd.DataFrame({n: R[n].reindex(genes) for n in names})
    pos.insert(0, "class", ["CD-approved"] * len(CD_APPROVED) + ["UC-approved"] * len(UC_APPROVED)
               + ["CD risk gene"] * len(CD_RISK))
    pos.to_csv(OUT / "known_target_positions.csv")
    lines += ["", "## Known CD targets / risk genes (rank; blank = absent)", "",
              md(pos)]

    (OUT / "report.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
