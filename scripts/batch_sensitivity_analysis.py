"""Batch sensitivity check for the pseudobulk DE results.

Re-runs CD_inflamed vs Healthy for each focus group on the existing per-donor counts
(results/pseudobulk/counts_*.parquet), leaving out donors from a suspect batch:
  no_V3    drop donors with bead_version == V3
  no_lot   drop donors with enzyme_lot_BLP == SLBZ4589
  no_both  drop either
Same design and run_deseq as pseudobulk_de.py. No cohort-replication filter here: dropped
donors may cluster in one cohort, so replication could fail for non-batch reasons.

Fewer donors means less power, so judge by direction and effect size, not padj.

Usage:
  python scripts/batch_sensitivity_analysis.py IBDverse_TI_atlas_300k_cells.h5ad SUBMISSION.csv \
      [--indir results/pseudobulk] [--outdir results/pseudobulk_batch_check]
"""
import argparse
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from pseudobulk_de import DESIGN, PADJ, run_deseq  # noqa: E402

TEST, REF = "CD_inflamed", "Healthy"
LOT = "SLBZ4589"


def compare(orig, new, genes):
    """Metrics for `genes` (original hits): original vs re-run unshrunk log2FC."""
    o = orig.loc[genes, "log2FoldChange"]
    n = new["log2FoldChange"].reindex(genes)
    tested = n.notna()
    o, n2 = o[tested], n[tested]
    if len(o) == 0:
        return {"n_genes": len(genes), "n_tested": 0}
    return {
        "n_genes": len(genes),
        "n_tested": int(tested.sum()),
        "pct_still_up": round(100 * (n2 > 0).mean(), 1),
        "spearman_log2FC": round(o.corr(n2, method="spearman"), 3) if len(o) > 2 else np.nan,
        "pct_keep_half_effect": round(100 * (n2 >= 0.5 * o).mean(), 1),
        "pct_still_padj_sig": round(100 * (new["padj"].reindex(o.index) < PADJ).mean(), 1),
        "median_ratio_new_over_orig": round((n2 / o).median(), 2),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("h5ad")
    ap.add_argument("submission")
    ap.add_argument("--indir", default="results/pseudobulk")
    ap.add_argument("--outdir", default="results/pseudobulk_batch_check")
    args = ap.parse_args()
    indir, outdir = Path(args.indir), Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    obs = ad.read_h5ad(args.h5ad, backed="r").obs
    donors = (obs.drop_duplicates("individual_id").set_index("individual_id")
              [["condition", "cohort", "bead_version", "enzyme_lot_BLP"]].astype(str))
    donors.index = donors.index.astype(str)
    is_v3 = donors["bead_version"] == "V3"
    is_lot = donors["enzyme_lot_BLP"] == LOT
    drops = {"no_V3": is_v3, "no_lot": is_lot, "no_both": is_v3 | is_lot}
    removed = pd.DataFrame({
        run: donors[m].groupby("condition").size() for run, m in drops.items()
    }).fillna(0).astype(int)
    print("Donors removed per run (all donors):\n", removed.to_string())
    removed.to_csv(outdir / "donors_removed.csv")

    s1 = pd.read_csv(args.submission)["gene"].str.strip().tolist()

    summary, per_gene = [], []
    for cfile in sorted(indir.glob("counts_*.parquet")):
        g = cfile.stem[len("counts_"):]
        ofile = indir / f"de_{g}__{TEST}_vs_{REF}.csv"
        if not ofile.exists():
            print(f"{g}: no original DE table, skipped")
            continue
        orig = pd.read_csv(ofile, index_col=0)
        counts = pd.read_parquet(cfile)
        meta = pd.read_csv(indir / f"meta_{g}.csv", index_col=0)
        meta.index = meta.index.astype(str)
        counts.index = counts.index.astype(str)

        hit = (orig.padj < PADJ) & (orig.log2FoldChange > 0) & orig.exclude_reason.isna()
        if "replicates" in orig:
            hit &= orig.replicates.fillna(False).astype(bool)
        all_hits = orig.index[hit]
        s1_hits = [x for x in s1 if x in set(all_hits)]

        for run, mask in drops.items():
            keep = ~meta.index.isin(donors.index[mask])
            res, n_per = run_deseq(counts.loc[keep], meta.loc[keep], DESIGN, REF, TEST)
            if res is None:
                print(f"{g} {run}: skipped (too few donors {n_per.to_dict()})")
                continue
            res.to_csv(outdir / f"de_{g}__{run}.csv")
            base = {"group": g, "run": run, "n_healthy": int(n_per.get(REF, 0)),
                    "n_inflamed": int(n_per.get(TEST, 0))}
            summary.append({**base, "gene_set": "S1 genes with DE support", **compare(orig, res, s1_hits)})
            summary.append({**base, "gene_set": "all original hits", **compare(orig, res, list(all_hits))})
            print(summary[-2], "\n", summary[-1], flush=True)
            for x in s1_hits:
                o = orig.loc[x, "log2FoldChange"]
                n = res["log2FoldChange"].get(x, np.nan)
                per_gene.append({
                    "gene": x, "group": g, "run": run, "log2FC_orig": round(o, 3),
                    "log2FC_new": round(n, 3) if pd.notna(n) else np.nan,
                    "ratio": round(n / o, 2) if pd.notna(n) else np.nan,
                    "padj_new": res["padj"].get(x, np.nan),
                    "sign_flip": bool(pd.notna(n) and n <= 0),
                    "lost_half": bool(pd.notna(n) and n < 0.5 * o),
                    "not_tested": bool(pd.isna(n)),
                })

    pd.DataFrame(summary).to_csv(outdir / "summary.csv", index=False)
    pg = pd.DataFrame(per_gene)
    pg["flag"] = pg.sign_flip | pg.lost_half
    pg.to_csv(outdir / "s1_per_gene.csv", index=False)

    # One row per S1 gene: flagged if it fails in ANY run in a group; say in how many of its
    # hit groups, and whether it fails in every group where it was a hit.
    gg = pg.groupby(["gene", "group"]).agg(flag=("flag", "any"), sign_flip=("sign_flip", "any"),
                                           min_ratio=("ratio", "min")).reset_index()
    flags = gg.groupby("gene").agg(
        n_hit_groups=("group", "size"), n_groups_flagged=("flag", "sum"),
        any_sign_flip=("sign_flip", "any"), worst_ratio=("min_ratio", "min"),
        flagged_groups=("group", lambda s: ";".join(s[gg.loc[s.index, "flag"]])),
    ).reset_index()
    flags["flag_any_group"] = flags.n_groups_flagged > 0
    flags["flag_all_groups"] = flags.n_groups_flagged == flags.n_hit_groups
    order = {x: i for i, x in enumerate(s1)}
    flags.insert(0, "s1_rank", flags.gene.map(order) + 1)
    flags.sort_values("s1_rank").to_csv(outdir / "s1_flags.csv", index=False)
    print("\nFlagged S1 genes:\n", flags[flags.flag_any_group].sort_values("s1_rank").to_string(index=False))
    print("\nS1 genes with DE support:", len(flags), "| not tested in some run:",
          sorted(pg[pg.not_tested].gene.unique()))


if __name__ == "__main__":
    main()
