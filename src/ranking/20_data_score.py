"""Per-gene data-support score c_data from the pseudobulk DE tables and substate markers.

Usage (from repo root): python src/ranking/20_data_score.py
"""
import re
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DE_DIR = ROOT / "out/Ranking/pseudobulk"
TABLES = ROOT / "out/DataAnalysis/tables"
OUT = ROOT / "out/Ranking/data_score.csv"

PRIMARY = "CD_inflamed_vs_Healthy"
WITHIN_CD = "CD_inflamed_vs_CD_uninflamed"
PADJ_PRIMARY = 0.05
PADJ_WITHIN_CD = 0.1
POOLED = "Macrophages_all"
CONFIRMING_SUBTYPES = ["Macrophages_CD163_lo", "Macrophages_CD163_hi", "Macrophages_ITGA4"]
SUBSTATES = ["F2", "F3", "M6", "M10", "M12", "M13"]
TOP_MARKERS = 30
SUBSTATE_BONUS = 0.15
SINGLE_CONTRAST_WEIGHT = 0.6
WITHIN_CD_ONLY_WEIGHT = 0.5
KEY_GENES = ["OSM", "OSMR", "JAK2", "IL1B", "CXCL8", "TREM1", "TNF", "IL23A", "ITGA4", "JAK1", "CHI3L1", "MMP3"]


def load_de(contrast):
    tables = {}
    for f in sorted(DE_DIR.glob(f"de_*__{contrast}.csv")):
        group = f.stem[3:].split("__")[0]
        tables[group] = pd.read_csv(f, index_col=0)
    return tables


def passing(tables, padj, need_replication):
    hits = {}
    for g, res in tables.items():
        ok = (res["padj"] < padj) & (res["log2FoldChange"] > 0) & ~res["ambient_suspect"].astype(bool)
        if need_replication:
            ok &= res["replicates"].fillna(False).astype(bool) if "replicates" in res else False
        hits[g] = res.loc[ok, "std_effect"]
    # Pooled macrophages carry the resident -> monocyte-derived composition shift,
    # so a pooled hit only counts if a macrophage subtype confirms it.
    if POOLED in hits:
        confirmed = set().union(*(set(hits[s].index) for s in CONFIRMING_SUBTYPES if s in hits))
        hits[POOLED] = hits[POOLED][hits[POOLED].index.isin(confirmed)]
    return hits


def best_over_groups(hits):
    long = pd.concat([s.rename("effect").to_frame().assign(group=g) for g, s in hits.items()])
    long = long.rename_axis("gene").reset_index()
    best = long.sort_values("effect", ascending=False).drop_duplicates("gene").set_index("gene")
    groups = long.groupby("gene")["group"].agg(lambda x: ";".join(sorted(x)))
    return best["effect"], best["group"], groups


def substate_markers():
    markers = pd.concat([pd.read_csv(TABLES / "q3_fibroblast_markers.csv"),
                         pd.read_csv(TABLES / "q3_myeloid_markers.csv")])
    markers["substate_id"] = markers["subcluster"].str.split(" ").str[0]
    m = markers[markers["substate_id"].isin(SUBSTATES) & (markers["logfoldchanges"] > 0)]
    m = m.sort_values("rank").groupby("subcluster").head(TOP_MARKERS)
    return m.groupby("gene")["substate_id"].agg(lambda x: ";".join(sorted(set(x), key=SUBSTATES.index)))


def pct_rank(s):
    return s.rank(pct=True, method="average")


def main():
    prim, wcd = load_de(PRIMARY), load_de(WITHIN_CD)
    if not prim:
        raise SystemExit(f"No primary DE tables in {DE_DIR}")
    print(f"Primary groups: {sorted(prim)}\nWithin-CD groups: {sorted(wcd)}")

    all_tables = list(prim.values()) + list(wcd.values())
    subs = substate_markers()
    genes = pd.Index(sorted(set().union(*(set(t.index) for t in all_tables)) | set(subs.index)), name="gene")
    df = pd.DataFrame(index=genes)

    hp = passing(prim, PADJ_PRIMARY, need_replication=True)
    hw = passing(wcd, PADJ_WITHIN_CD, need_replication=False)
    for g in hp:
        print(f"  primary {g}: {len(hp[g])} sig-up replicating (non-ambient{', subtype-confirmed' if g == POOLED else ''})")
    for g in hw:
        print(f"  within-CD {g}: {len(hw[g])} sig-up padj<{PADJ_WITHIN_CD}")

    df["de_primary"], df["best_group_primary"], df["groups_primary"] = [s.reindex(genes) for s in best_over_groups(hp)]
    if hw and any(len(s) for s in hw.values()):
        df["de_within_cd"], df["best_group_within_cd"], df["groups_within_cd"] = [s.reindex(genes) for s in best_over_groups(hw)]
    else:
        df["de_within_cd"], df["best_group_within_cd"], df["groups_within_cd"] = np.nan, np.nan, np.nan
    df["both_contrasts"] = df["de_primary"].notna() & df["de_within_cd"].notna()

    df["substate_marker"] = df.index.isin(subs.index)
    df["substates"] = subs.reindex(genes)
    df["best_group"] = df["best_group_primary"].fillna(df["best_group_within_cd"])

    gf = pd.read_csv(TABLES / "genefilter_gene_table.csv").set_index("gene")
    df["gene_filter_keep"] = gf["keep"].reindex(genes).fillna(False).astype(bool)
    de_excl = pd.concat([t["exclude_reason"].fillna("") for t in all_tables], axis=1).reindex(genes).fillna("")
    de_excl = de_excl.apply(lambda r: ";".join(sorted({v for v in r if v})), axis=1)
    gf_reason = gf["reason"].reindex(genes).fillna("")
    df["exclude_reason"] = [";".join(sorted(set(filter(None, f"{a};{b}".split(";")))))
                            for a, b in zip(gf_reason, de_excl)]
    de_stress = pd.concat([t["stress_gene"].astype(bool) for t in all_tables], axis=1).reindex(genes).fillna(False).any(axis=1)
    df["stress_gene"] = de_stress | gf["flag_stress"].reindex(genes).fillna(False).astype(bool)
    df["composition_marker"] = gf["flag_composition_marker"].reindex(genes).fillna(False).astype(bool)

    c = pd.Series(0.0, index=genes)
    has_p = df["de_primary"].notna()
    c[has_p] = pct_rank(df.loc[has_p, "de_primary"]) * np.where(df.loc[has_p, "both_contrasts"], 1.0, SINGLE_CONTRAST_WEIGHT)
    # Within-CD only: clean contrast (no series confound) but no healthy comparison, so damped.
    wcd_only = ~has_p & df["de_within_cd"].notna()
    c[wcd_only] = WITHIN_CD_ONLY_WEIGHT * pct_rank(df.loc[wcd_only, "de_within_cd"]) * SINGLE_CONTRAST_WEIGHT
    c = (c + SUBSTATE_BONUS * df["substate_marker"]).clip(upper=1.0)
    excluded = (df["exclude_reason"] != "") | df["stress_gene"] | df["composition_marker"] | ~df["gene_filter_keep"]
    c[excluded] = 0.0
    df["c_data"] = c.round(4)
    df["data_tier"] = np.select(
        [excluded, df["both_contrasts"], has_p, wcd_only, df["substate_marker"]],
        ["excluded", "primary+within_cd", "primary_only", "within_cd_only", "substate_marker_only"], "none")

    cols = ["de_primary", "de_within_cd", "both_contrasts", "substate_marker", "best_group", "best_group_within_cd",
            "gene_filter_keep", "exclude_reason", "stress_gene", "composition_marker", "c_data",
            "data_tier", "groups_primary", "groups_within_cd", "substates"]
    df = df[cols].sort_values(["c_data", "de_primary"], ascending=False)
    df.reset_index().to_csv(OUT, index=False)

    print(f"\nGenes: {len(df):,}; c_data > 0: {(df.c_data > 0).sum():,}; de_primary: {has_p.sum():,}; "
          f"de_within_cd: {df.de_within_cd.notna().sum():,}; both_contrasts: {df.both_contrasts.sum():,}; "
          f"substate_marker: {df.substate_marker.sum():,}; excluded (with any DE/marker support): "
          f"{(excluded & (has_p | df.de_within_cd.notna() | df.substate_marker)).sum():,}")
    print(df["data_tier"].value_counts().to_string())
    pd.set_option("display.width", 200)
    print("\nTop 30 by c_data:")
    print(df.head(30)[["c_data", "de_primary", "de_within_cd", "both_contrasts", "substate_marker", "best_group", "substates"]].to_string())
    rank = df["c_data"].rank(ascending=False, method="min")
    print("\nKey genes:")
    key = df.reindex(KEY_GENES)[["c_data", "de_primary", "de_within_cd", "both_contrasts", "substate_marker",
                                 "best_group", "groups_within_cd", "exclude_reason", "gene_filter_keep"]]
    key.insert(0, "rank", rank.reindex(KEY_GENES))
    print(key.to_string())
    print(f"\nWrote {OUT}")


if __name__ == "__main__":
    main()
