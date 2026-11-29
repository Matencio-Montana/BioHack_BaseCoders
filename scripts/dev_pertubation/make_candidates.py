"""Build candidate gene lists for the in silico knockout screen from the DE results.

Usage (from the repo folder, venv active):
    python make_candidates.py [--results results/pseudobulk] [--out pertubation_candidates.csv]
                              [--per-group 250] [--max-per-cell-type 500]
                              [--extra TNF,JAK1,...] [--drop-stress] [--no-subtype-rule]

For each DE table of CD_inflamed vs Healthy, keeps genes that are significantly UP,
expressed (baseMean), and not on the exclusion list, then takes the strongest ones per
group by standardised effect. Groups are merged into two cell types (Fibroblasts,
Macrophages). Genes seen in more groups and replicating across cohorts rank first.

Rules matching the updated DE script:
  - Pooled-macrophage (Macrophages_all) genes only count if they are also an up-hit in
    at least one macrophage subtype (replicating, when replication was run), because part
    of the pooled signal is a change in cell mix, not in-cell expression.
  - Genes flagged `stress_gene` are kept but marked (column `stress_gene`), so they can be
    down-weighted later. Use --drop-stress to remove them from the pool.

The knockout screen asks "does removing this gene make diseased cells look healthier?",
so only genes that are UP in disease are candidates. This is a wider pool than the
baseline top 100: the final top 100 is chosen AFTER the screen, from the pool.
"""
import argparse
import glob
import os

import pandas as pd

TRUE_STRINGS = {"true", "1", "yes", "y"}


def load(path: str) -> pd.DataFrame:
    d = pd.read_csv(path, index_col=0)
    d.index.name = "gene"
    group = os.path.basename(path).split("__")[0].removeprefix("de_")
    d["group"] = group
    d["cell_type"] = "Fibroblasts" if group.startswith("Fibroblasts") else "Macrophages"
    if "exclude_reason" not in d:
        d["exclude_reason"] = ""
    d["exclude_reason"] = d["exclude_reason"].fillna("")
    d["has_rep"] = "replicates" in d
    d["replicated"] = d["replicates"].fillna(False).astype(bool) if "replicates" in d else False
    if "stress_gene" in d:
        d["stress_gene"] = d["stress_gene"].map(lambda v: str(v).strip().lower() in TRUE_STRINGS)
    else:
        d["stress_gene"] = False
    return d.reset_index()


def is_hit(d: pd.DataFrame, args) -> pd.Series:
    return (
        (d["padj"] < args.padj)
        & (d["log2FoldChange"] > 0)
        & (d["baseMean"] >= args.min_basemean)
        & (d["exclude_reason"] == "")
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", default="results/pseudobulk")
    ap.add_argument("--out", default="pertubation_candidates.csv")
    ap.add_argument("--padj", type=float, default=0.05)
    ap.add_argument("--min-basemean", type=float, default=5.0)
    ap.add_argument("--per-group", type=int, default=250)
    ap.add_argument("--max-per-cell-type", type=int, default=500)
    ap.add_argument("--extra", default="", help="comma-separated genes to always include")
    ap.add_argument("--drop-stress", action="store_true", help="remove stress_gene-flagged genes")
    ap.add_argument("--no-subtype-rule", action="store_true",
                    help="do not require pooled-macrophage hits to appear in a subtype")
    args = ap.parse_args()

    files = sorted(glob.glob(os.path.join(args.results, "de_*__CD_inflamed_vs_Healthy.csv")))
    if not files:
        raise SystemExit(f"No DE tables found in {args.results}")
    frames = [load(f) for f in files]

    # Up-hits in any macrophage subtype (replicating when replication was run)
    sub_hits = set()
    for d in frames:
        g = d["group"].iloc[0]
        if g.startswith("Macrophages_") and g != "Macrophages_all":
            h = d[is_hit(d, args)]
            if d["has_rep"].iloc[0]:
                h = h[h["replicated"]]
            sub_hits |= set(h["gene"])

    picked = []
    for f, d in zip(files, frames):
        keep = d[is_hit(d, args)]
        if args.drop_stress:
            keep = keep[~keep["stress_gene"]]
        if d["group"].iloc[0] == "Macrophages_all" and not args.no_subtype_rule:
            before = len(keep)
            keep = keep[keep["gene"].isin(sub_hits)]
            print(f"Macrophages_all: {len(keep)} of {before} pooled hits also hit in a subtype")
        keep = keep.nlargest(args.per_group, "std_effect")
        print(f"{os.path.basename(f)}: {len(keep)} genes kept")
        picked.append(keep)
    pool = pd.concat(picked, ignore_index=True)

    lfc = "log2FC_shrunk" if "log2FC_shrunk" in pool else "log2FoldChange"
    agg = (
        pool.groupby(["cell_type", "gene"])
        .agg(
            n_groups=("group", "nunique"),
            groups=("group", lambda s: ";".join(sorted(set(s)))),
            replicated_any=("replicated", "max"),
            stress_gene=("stress_gene", "max"),
            best_std_effect=("std_effect", "max"),
            max_log2fc=(lfc, "max"),
        )
        .reset_index()
    )
    agg = agg.sort_values(
        ["cell_type", "n_groups", "replicated_any", "best_std_effect"],
        ascending=[True, False, False, False],
    )
    agg = agg.groupby("cell_type", group_keys=False).head(args.max_per_cell_type)

    extra = [g.strip() for g in args.extra.split(",") if g.strip()]
    if extra:
        rows = [
            {"cell_type": ct, "gene": g, "n_groups": 0, "groups": "extra",
             "replicated_any": False, "stress_gene": False,
             "best_std_effect": float("nan"), "max_log2fc": float("nan")}
            for ct in ("Fibroblasts", "Macrophages") for g in extra
        ]
        agg = pd.concat([agg, pd.DataFrame(rows)], ignore_index=True)
        agg = agg.drop_duplicates(["cell_type", "gene"], keep="first")

    agg.to_csv(args.out, index=False)
    print(f"\nWrote {args.out}")
    print(agg.groupby("cell_type")["gene"].nunique().to_string())
    print(f"stress-flagged genes in pool: {int(agg['stress_gene'].sum())}")
    print(f"unique genes overall: {agg['gene'].nunique()}")


if __name__ == "__main__":
    main()
