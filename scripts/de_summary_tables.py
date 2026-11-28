"""Build full-length DE tables from the per-group outputs of pseudobulk_de.py (no re-run).

Writes to results/pseudobulk/:
  baseline_ranked_all.csv  -- same ranking logic as baseline_top100, without the 100 cut
                              (up in CD_inflamed vs Healthy, padj < 0.05, replicates in both
                              cohorts, not excluded; pooled-macrophage hits must also hit a subtype)
  de_gene_summary.csv      -- one row per gene tested in any group: per-group log2FC / padj /
                              replicates / std_effect, plus best-group score and flags.
                              Intended for merging with the prior-evidence ranking.

Usage:
  python scripts/de_summary_tables.py [--dir results/pseudobulk]
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

PADJ = 0.05
GROUPS = ["Fibroblasts", "Macrophages_all", "Macrophages_CD163_hi",
          "Macrophages_CD163_lo", "Macrophages_ITGA4", "Macrophages_CCL3_4_CXCL9_10"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default="results/pseudobulk")
    d = Path(ap.parse_args().dir)

    tabs = {}
    for g in GROUPS:
        f = d / f"de_{g}__CD_inflamed_vs_Healthy.csv"
        if f.exists():  # groups with too few donors were skipped by pseudobulk_de.py
            t = pd.read_csv(f, index_col=0)
            t["exclude_reason"] = t["exclude_reason"].fillna("")
            tabs[g] = t
    print("Groups found:", list(tabs))

    # ---------------- candidates (same rule as pseudobulk_de.py)
    cands = {}
    for g, t in tabs.items():
        r = t[(t.padj < PADJ) & (t.log2FoldChange > 0) & (t.exclude_reason == "")]
        if "replicates" in r:
            r = r[r.replicates.astype(bool)]
        cands[g] = r
    subtype_hits = set().union(*(set(r.index) for g, r in cands.items()
                                 if g.startswith("Macrophages_") and g != "Macrophages_all"))
    if "Macrophages_all" in cands:
        p = cands["Macrophages_all"]
        cands["Macrophages_all"] = p[p.index.isin(subtype_hits)]

    allc = pd.concat([r[["std_effect", "stat", "log2FC_shrunk", "padj", "stress_gene"]]
                      .assign(group=g) for g, r in cands.items()]).reset_index(names="gene")
    allc["n_groups_hit"] = allc.groupby("gene")["gene"].transform("size")
    best = (allc.sort_values("std_effect", ascending=False)
            .drop_duplicates("gene").reset_index(drop=True))
    best.insert(0, "rank", np.arange(1, len(best) + 1))
    best.to_csv(d / "baseline_ranked_all.csv", index=False)

    # sanity check: first 100 must match the existing top-100 file
    top = d / "baseline_top100.csv"
    if top.exists():
        same = list(pd.read_csv(top).gene) == list(best.gene.head(100))
        print("Top 100 identical to baseline_top100.csv:", same)

    # ---------------- per-gene wide summary (all tested genes)
    wide = []
    for g, t in tabs.items():
        cols = {"log2FoldChange": "log2FC", "padj": "padj", "std_effect": "std_effect"}
        w = t[list(cols)].rename(columns=lambda c: f"{cols[c]}__{g}")
        w[f"replicates__{g}"] = t["replicates"].astype("boolean") if "replicates" in t else pd.NA
        wide.append(w)
    summ = pd.concat(wide, axis=1)
    flags = pd.concat([t[["exclude_reason", "stress_gene"]] for t in tabs.values()])
    flags = flags[~flags.index.duplicated()]
    summ = summ.join(flags)
    summ["n_groups_tested"] = summ.filter(like="log2FC__").notna().sum(axis=1)
    summ["n_groups_sig_up"] = sum(((summ[f"padj__{g}"] < PADJ) & (summ[f"log2FC__{g}"] > 0))
                                  .astype(int) for g in tabs)
    # Signed best effect: the largest |std_effect| across groups, keeping its sign
    se = summ.filter(like="std_effect__")
    idx = se.abs().fillna(-1).to_numpy().argmax(axis=1)
    summ["best_std_effect"] = se.to_numpy()[np.arange(len(se)), idx]
    summ["best_group"] = [c.split("__")[1] for c in se.columns[idx]]
    summ["baseline_rank"] = best.set_index("gene")["rank"].reindex(summ.index)
    summ = summ.sort_values("best_std_effect", ascending=False)
    summ.index.name = "gene"
    summ.to_csv(d / "de_gene_summary.csv")

    print(f"baseline_ranked_all.csv: {len(best)} candidate genes")
    print(f"de_gene_summary.csv: {len(summ)} genes x {summ.shape[1]} columns")


if __name__ == "__main__":
    main()
