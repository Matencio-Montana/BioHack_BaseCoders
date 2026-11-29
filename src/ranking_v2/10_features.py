"""Per-gene atlas and model features (block A) for the v2 ranking. No gene list is hand-written here.

Usage (from repo root): python src/ranking_v2/10_features.py
Output: out/RankingV2/features.csv, out/RankingV2/q1_states.csv
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

ROOT = Path(__file__).resolve().parents[2]
DE = ROOT / "out/Ranking/pseudobulk"
TAB = ROOT / "out/DataAnalysis/tables"
DATA = ROOT / "out/DataAnalysis/data"
OUT = ROOT / "out/RankingV2"
KO = OUT / "helical/ko_scores_best.csv"
LR = OUT / "cache/ligrec_pairs.csv"

PRIMARY = "CD_inflamed_vs_Healthy"
WITHIN = "CD_inflamed_vs_CD_uninflamed"
GROUPS = ["Fibroblasts", "Macrophages_CD163_hi", "Macrophages_CD163_lo", "Macrophages_ITGA4"]
WITHIN_ONLY = ["Monocytes_S100A8_9", "Monocytes_SOD2"]
PADJ_PRIMARY, PADJ_WITHIN = 0.05, 0.1
STATE_R, STATE_Q, STATE_P_WITHIN = 0.2, 0.05, 0.05
PATHWAY_R = 0.3
FOOTPRINT_TOP = 100
LR_MIN_PCT = 0.10


def load_de(group, contrast):
    f = DE / f"de_{group}__{contrast}.csv"
    if not f.exists():
        return None
    t = pd.read_csv(f, index_col=0)
    masked = t["stress_gene"].astype(bool) | t["exclude_reason"].fillna("").ne("")
    if group == "Fibroblasts":
        masked |= t["ambient_suspect"].astype(bool)
    t.loc[masked, ["std_effect", "log2FoldChange"]] = 0.0
    t.loc[masked, "padj"] = 1.0
    return t


def de_features():
    effs, ups, downs = {}, {}, {}
    for contrast, groups, padj in [(PRIMARY, GROUPS, PADJ_PRIMARY), (WITHIN, GROUPS + WITHIN_ONLY, PADJ_WITHIN)]:
        for g in groups:
            t = load_de(g, contrast)
            if t is None:
                continue
            sig = t["padj"].fillna(1) < padj
            if contrast == PRIMARY and "replicates" in t:
                sig &= t["replicates"].fillna(False).astype(bool)
            effs[(contrast, g)] = t["std_effect"].fillna(0)
            ups[(contrast, g)] = (sig & (t["log2FoldChange"] > 0)).astype(int)
            downs[(contrast, g)] = (sig & (t["log2FoldChange"] < 0)).astype(int)
    eff, up, down = (pd.DataFrame(d).fillna(0) for d in (effs, ups, downs))
    f = pd.DataFrame(index=eff.index)
    for contrast, tag in [(PRIMARY, "primary"), (WITHIN, "within_cd")]:
        cols = [c for c in eff.columns if c[0] == contrast]
        f[f"de_{tag}_max"] = eff[cols].max(axis=1)
        f[f"de_{tag}_min"] = eff[cols].min(axis=1)
        f[f"n_up_{tag}"] = up[cols].sum(axis=1)
        f[f"n_down_{tag}"] = down[cols].sum(axis=1)
    both_up = pd.Series(False, index=eff.index)
    both_down = pd.Series(False, index=eff.index)
    for g in GROUPS:
        if (PRIMARY, g) in up and (WITHIN, g) in up:
            both_up |= (up[(PRIMARY, g)] > 0) & (up[(WITHIN, g)] > 0)
            both_down |= (down[(PRIMARY, g)] > 0) & (down[(WITHIN, g)] > 0)
    f["both_contrasts_up"] = both_up.astype(int)
    f["both_contrasts_down"] = both_down.astype(int)
    return f


def within_cd_state_tests(props):
    rows = []
    for s in [c for c in props.columns if c not in ("individual_id", "condition", "cohort")]:
        a = props.loc[props["condition"] == "CD_uninflamed", s].dropna()
        b = props.loc[props["condition"] == "CD_inflamed", s].dropna()
        u, pval = mannwhitneyu(b, a, alternative="two-sided")
        rows.append({"subcluster": s, "r_within": 2 * u / (len(a) * len(b)) - 1, "p_within": pval,
                     "n_uninfl": len(a), "n_infl": len(b)})
    return pd.DataFrame(rows)


def substate_features():
    out = []
    for comp in ["fibroblast", "myeloid"]:
        tests = pd.read_csv(TAB / f"q3_{comp}_substate_tests.csv")
        tests = tests[(tests["cohort"] == "All") & (tests["group_b"] == "CD_inflamed")]
        props = pd.read_csv(TAB / f"q3_{comp}_substate_donor_props.csv")
        props.columns = list(props.columns[:-2]) + ["condition", "cohort"]
        w = within_cd_state_tests(props).merge(tests, on="subcluster")
        w["disease"] = ((w["rank_biserial"] > STATE_R) & (w["q"] < STATE_Q)
                        & (w["r_within"] > STATE_R) & (w["p_within"] < STATE_P_WITHIN))
        w["depleted"] = ((w["rank_biserial"] < -STATE_R) & (w["q"] < STATE_Q)
                         & (w["r_within"] < -STATE_R) & (w["p_within"] < STATE_P_WITHIN))
        w["compartment"] = comp
        out.append(w)
    states = pd.concat(out)
    states.to_csv(OUT / "q1_states.csv", index=False)
    markers = pd.concat([pd.read_csv(TAB / f"q3_{c}_markers.csv") for c in ["fibroblast", "myeloid"]])
    markers = markers[markers["pvals_adj"] < 0.05]
    dis = markers[markers["subcluster"].isin(states.loc[states["disease"], "subcluster"])]
    dep = markers[markers["subcluster"].isin(states.loc[states["depleted"], "subcluster"])]
    f = pd.DataFrame({"state_up_lfc": dis.groupby("gene")["logfoldchanges"].max(),
                      "state_down_lfc": dep.groupby("gene")["logfoldchanges"].max()})
    return f.clip(lower=0).fillna(0), states


def regulator_features():
    t = pd.read_csv(TAB / "q3_collectri_tests.csv")
    t = t[(t["cohort"] == "All") & (t["group_b"] == "CD_inflamed") & (t["q"] < 0.05)]
    tf_up = t.groupby("feature")["rank_biserial"].max().clip(lower=0)
    tf_down = (-t.groupby("feature")["rank_biserial"].min()).clip(lower=0)
    p = pd.read_csv(TAB / "q3_progeny_tests.csv")
    p = p[(p["cohort"] == "All") & (p["group_b"] == "CD_inflamed") & (p["q"] < 0.05) & (p["rank_biserial"] > PATHWAY_R)]
    active = sorted(set(p["feature"]))
    net = pd.read_csv(DATA / "q3_progeny_net.csv")
    net = net[net["source"].isin(active) & (net["weight"] > 0)]
    top = net.sort_values("weight", ascending=False).groupby("source").head(FOOTPRINT_TOP)
    f = pd.DataFrame({"tf_activity_up": tf_up, "tf_activity_down": tf_down,
                      "n_active_footprints": top.groupby("target").size()})
    return f.fillna(0), active


def expression_features():
    g = pd.read_csv(TAB / "genefilter_gene_table.csv").set_index("gene")
    ref = [c for c in g.columns if c.startswith("pct_ref_")]
    f = g[["max_pct_focus_label", "pct_all_focus", "marker_specificity"] + ref].copy()
    f["max_pct_outside"] = g[ref].max(axis=1)
    f["focus_specificity"] = g["max_pct_focus_label"] / (g["max_pct_focus_label"] + f["max_pct_outside"] + 1e-3)
    f["disease_population_marker"] = g["flag_composition_marker"].astype(bool).astype(int)
    f["gene_filter_keep"] = g["keep"].astype(bool).astype(int)
    return f.fillna(0)


def lr_features(de, expr):
    if not LR.exists():
        return pd.DataFrame()
    pairs = pd.read_csv(LR)
    up_eff = de["de_primary_max"].clip(lower=0) * (de["n_up_primary"] > 0)
    pct = expr["max_pct_focus_label"]
    pairs["lig_up"] = pairs["ligand"].map(up_eff).fillna(0)
    pairs["rec_up"] = pairs["receptor"].map(up_eff).fillna(0)
    pairs["rec_pct"] = pairs["receptor"].map(pct).fillna(0)
    rec_score = pairs[pairs["rec_pct"] >= LR_MIN_PCT].groupby("receptor")["lig_up"].max()
    lig_score = pairs[(pairs["rec_pct"] >= LR_MIN_PCT) | (pairs["rec_up"] > 0)].groupby("ligand")["lig_up"].max()
    idx = pd.Index(pairs["ligand"]).union(pd.Index(pairs["receptor"]))
    f = pd.DataFrame({"lr_receptor_score": rec_score, "lr_ligand_score": lig_score}).reindex(idx).fillna(0)
    f["is_ligand"] = f.index.isin(pairs["ligand"]).astype(int)
    f["is_receptor"] = f.index.isin(pairs["receptor"]).astype(int)
    return f


def ko_features():
    if not KO.exists():
        return pd.DataFrame()
    # Positive controls were added to the screen because they are known targets; scoring them as a
    # feature would leak the label, so only rule-selected (gene, cell type) pairs count.
    k = pd.read_csv(KO.parent / "ko_scores.csv")
    screen = pd.read_csv(KO.parent / "screen_genes.csv")
    rule = screen.loc[screen["source"].isin(["de", "progeny"]), ["gene", "cell_type"]].drop_duplicates()
    k = k.merge(rule, on=["gene", "cell_type"])
    k = k[k["model"] == "finetuned"] if "model" in k else k
    low = k["low_power"].astype(str).str.lower().isin(["true", "1"])
    art = k["artifact_flag"].astype(str).str.lower().isin(["true", "1"])
    k["ko_z"] = k["ko_z"].where(~low & ~art, 0).fillna(0)
    best = k.groupby("gene")["ko_z"].max()
    return pd.DataFrame({"ko_z": best, "ko_screened": 1})


def base_symbol(index):
    s = pd.Series(index, index=index)
    stripped = s.str.replace(r"-1$", "", regex=True)
    return stripped.where(s.str.endswith("-1") & ~stripped.isin(index), s)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    de = de_features()
    expr = expression_features()
    sub, states = substate_features()
    reg, active = regulator_features()
    lr = lr_features(de, expr)
    ko = ko_features()
    parts = [p for p in (de, sub, reg, lr, ko) if len(p)]
    feats = expr.join(parts, how="outer").fillna(0)
    if "ko_screened" not in feats:
        feats["ko_screened"] = 0
        feats["ko_z"] = 0.0
    feats.index = base_symbol(feats.index).values
    feats = feats[~feats.index.duplicated()]
    feats.index.name = "gene"
    feats.to_csv(OUT / "features.csv")
    print(f"features {feats.shape}; knockout screened {int(feats['ko_screened'].sum())}; active pathways {active}")
    print("disease states:", list(states.loc[states["disease"], "subcluster"].str.split().str[0]))
    print("depleted states:", list(states.loc[states["depleted"], "subcluster"].str.split().str[0]))


if __name__ == "__main__":
    main()
