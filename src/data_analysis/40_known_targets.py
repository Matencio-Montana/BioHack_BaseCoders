import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (
    CONDITIONS,
    FOCUS_LABELS,
    MYELOID_LABELS,
    SEED,
    SUBSET_H5AD,
    bh,
    group_means,
    mwu_effect,
    savefig,
    savetab,
    split_group_index,
)

import h5py
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from adjustText import adjust_text
from anndata import AnnData
from anndata.io import read_elem
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.lines import Line2D
from scipy.stats import pearsonr, spearmanr

TARGETS = [
    "TNF", "IL23A", "IL12B", "IL1B", "IL6", "OSM", "OSMR", "TNFSF15", "JAK1", "JAK2",
    "TYK2", "ITGA4", "ITGB7", "MADCAM1", "S1PR1", "TREM1", "CXCL8", "CCR2", "IL11", "IL6ST",
]
DRUG_CLASS = {
    "TNF": "anti-TNF (infliximab, adalimumab, certolizumab); approved in CD",
    "IL23A": "anti-IL-23 p19 (risankizumab, mirikizumab, guselkumab) and anti-IL-12/23 p40 (ustekinumab) pathway; approved in CD",
    "IL12B": "anti-IL-12/23 p40 (ustekinumab); approved in CD",
    "IL1B": "IL-1 axis (anakinra, canakinumab); not approved in IBD",
    "IL6": "IL-6 pathway (anti-IL-6 / anti-IL-6R); investigational in CD",
    "OSM": "oncostatin M axis; marker of anti-TNF non-response, drugs in development",
    "OSMR": "oncostatin M receptor; marker of anti-TNF non-response, drugs in development",
    "TNFSF15": "anti-TL1A (tulisokibart, duvakitug, afimkibart); in clinical trials",
    "JAK1": "JAK inhibitors (upadacitinib approved in CD; tofacitinib approved in UC)",
    "JAK2": "JAK inhibitors (tofacitinib, pan-JAK; approved in UC)",
    "TYK2": "TYK2 / JAK inhibitors (e.g. deucravacitinib, investigational in IBD)",
    "ITGA4": "anti-integrin alpha4 (natalizumab; vedolizumab targets alpha4beta7); approved in CD",
    "ITGB7": "anti-integrin alpha4beta7 (vedolizumab); approved in CD",
    "MADCAM1": "MAdCAM-1, ligand of alpha4beta7 (ontamalimab, investigational)",
    "S1PR1": "S1P receptor modulators (ozanimod, etrasimod; approved in UC)",
    "TREM1": "myeloid inflammation amplifier; preclinical",
    "CXCL8": "IL-8, neutrophil-recruiting chemokine; no approved IBD drug",
    "CCR2": "monocyte recruitment receptor; no approved IBD drug",
    "IL11": "IL-11, fibrosis / inflammatory fibroblasts; preclinical",
    "IL6ST": "gp130, shared IL-6 / OSM / IL-11 receptor subunit; IL-6 pathway",
}
EXPECTED = {
    "TNF": "up in inflamed myeloid",
    "IL1B": "up in inflamed myeloid",
    "OSM": "up in inflamed myeloid",
    "TREM1": "up in inflamed myeloid",
    "CXCL8": "up in inflamed myeloid",
    "OSMR": "fibroblast receptor, up in inflamed fibroblasts",
    "IL11": "inflammatory fibroblasts, up in inflamed",
}
# myeloid-restricted genes; detection in fibroblasts indicates ambient RNA or doublets rather than fibroblast expression
AMBIENT_GENES = ["LYZ", "S100A8", "S100A9", "C1QA", "TYROBP", "TREM1", "IL1B", "CXCL8"]
POOLED = "All myeloid pooled"
TEST_LABELS = FOCUS_LABELS + [POOLED]
MIN_CELLS = 10
LOW_POWER = 10
ALPHA = 0.05
CONTRASTS = [("CD_inflamed", "Healthy"), ("CD_uninflamed", "Healthy")]
SHORT = {
    "Fibroblasts": "Fibroblasts",
    "Macrophages CD163-lo": "Mac CD163-lo",
    "Macrophages CD163-hi": "Mac CD163-hi",
    "Macrophages ITGA4+": "Mac ITGA4+",
    "Macrophages CCL3/4+ CXCL9/10+": "Mac CCL3/4+CXCL9/10+",
    "Monocytes S100A8/9+": "Mono S100A8/9+",
    "Monocytes SOD2+": "Mono SOD2+",
    POOLED: "All myeloid pooled\n(incl. composition)",
}
REF_NAMES = {
    "Myeloid": "Other myeloid (DC, mast)",
    "Mesenchymal": "Endothelial + pericytes",
}
COND_SHORT = {"Healthy": "H", "CD_uninflamed": "U", "CD_inflamed": "I"}
SEQ_CMAP = LinearSegmentedColormap.from_list("seq_blue", ["#f3f7fc", "#9dc8f7", "#338ced", "#1b64be", "#0e3d7e"])
DIV_CMAP = LinearSegmentedColormap.from_list("div_blue_red", ["#1757ac", "#6aabf1", "#efefef", "#f08a8a", "#b8292a"])
rng = np.random.default_rng(SEED)


def load_genes(genes):
    with h5py.File(SUBSET_H5AD, "r") as f:
        obs = read_elem(f["obs"])
        var = read_elem(f["var"])
        present = [g for g in genes if g in var.index]
        idx = var.index.get_indexer(present)
        X = read_elem(f["X"])[:, idx]
        counts = read_elem(f["layers"]["counts"])[:, idx]
    missing = [g for g in genes if g not in var.index]
    return AnnData(X=X, obs=obs, var=var.iloc[idx].copy(), layers={"counts": counts}), missing


def safe_mwu(a, b):
    res = mwu_effect(a, b)
    a, b = np.asarray(a, float), np.asarray(b, float)
    if np.isnan(res["p"]) and len(a) >= 3 and len(b) >= 3:
        # all donors tied (typically all zero): no evidence of a difference
        res.update(p=1.0, rank_biserial=0.0)
    return res


def dotplot(ax, pct, mean, col_labels, title, group_sep=None):
    genes = list(pct.index)
    row_max = mean.max(axis=1).replace(0, np.nan)
    scaled = mean.div(row_max, axis=0).fillna(0)
    xs, ys = np.meshgrid(np.arange(pct.shape[1]), np.arange(len(genes)))
    sizes = (pct.to_numpy() / 100) * 320
    sc = ax.scatter(
        xs.ravel(), ys.ravel(), s=sizes.ravel(), c=scaled.to_numpy().ravel(),
        cmap=SEQ_CMAP, norm=Normalize(0, 1), edgecolors="#7a7a7a", linewidths=0.3,
    )
    ax.set_xticks(range(len(col_labels)))
    ax.set_xticklabels(col_labels, rotation=60, ha="right")
    ax.set_yticks(range(len(genes)))
    ax.set_yticklabels([f"{g}  (max {row_max[g]:.2f})" if np.isfinite(row_max[g]) else f"{g}  (not detected)" for g in genes])
    ax.set_ylim(len(genes) - 0.5, -0.5)
    ax.set_xlim(-0.6, len(col_labels) - 0.4)
    ax.grid(color="#e6e6e6", linewidth=0.5)
    ax.set_axisbelow(True)
    if group_sep is not None:
        for x in group_sep:
            ax.axvline(x, color="#9c9c9c", linewidth=0.8)
    ax.set_title(title, loc="left")
    return sc


def add_dot_legends(fig, ax, sc):
    cbar = fig.colorbar(sc, ax=ax, fraction=0.025, pad=0.01)
    cbar.set_label("mean log-norm expression\n(scaled to gene's max across columns)")
    handles = [
        Line2D([], [], marker="o", linestyle="", markersize=np.sqrt(p / 100 * 320), markerfacecolor="#9c9c9c",
               markeredgecolor="#7a7a7a", label=f"{p}%")
        for p in (5, 25, 50, 75)
    ]
    ax.legend(handles=handles, title="% cells expressing", loc="upper left", bbox_to_anchor=(1.12, 1.0), frameon=False,
              labelspacing=1.2)


def donor_label_tables(focus, genes):
    keys = ["individual_id", "label"]
    mean_dl, frac_dl, n_dl = group_means(focus, genes, keys)
    cnt_mean, _, _ = group_means(focus, genes, keys, layer="counts")
    meta = split_group_index(mean_dl.index, keys)
    key = focus.obs["individual_id"].astype(str) + "||" + focus.obs["label"].astype(str)
    libsize = focus.obs["total_counts"].astype(float).groupby(key.to_numpy()).sum().reindex(mean_dl.index)
    cpm = cnt_mean.mul(n_dl, axis=0).div(libsize, axis=0) * 1e6
    donors = focus.obs[["individual_id", "condition", "cohort"]].drop_duplicates("individual_id").astype(str)
    meta = meta.merge(donors, on="individual_id", how="left").set_index(mean_dl.index)
    meta["n_cells"] = n_dl
    return meta, mean_dl, frac_dl, cpm


def run_tests(meta, mean_dl, frac_dl, cpm, genes, contrasts, cohort=None):
    rows = []
    ok = meta["n_cells"] >= MIN_CELLS
    if cohort is not None:
        ok &= meta["cohort"] == cohort
    for case, ref in contrasts:
        for label in TEST_LABELS:
            sel = ok & (meta["label"] == label)
            ia = meta.index[sel & (meta["condition"] == ref)]
            ib = meta.index[sel & (meta["condition"] == case)]
            for g in genes:
                res = safe_mwu(mean_dl.loc[ia, g], mean_dl.loc[ib, g])
                cpm_a, cpm_b = cpm.loc[ia, g].mean(), cpm.loc[ib, g].mean()
                rows.append(
                    {
                        "gene": g,
                        "label": label,
                        "contrast": f"{case}_vs_{ref}",
                        "cohort": cohort or "all",
                        "n_donors_healthy": res["n_a"],
                        "n_donors_cd": res["n_b"],
                        "median_lognorm_healthy": mean_dl.loc[ia, g].median(),
                        "median_lognorm_cd": mean_dl.loc[ib, g].median(),
                        "mean_pct_expr_healthy": 100 * frac_dl.loc[ia, g].mean(),
                        "mean_pct_expr_cd": 100 * frac_dl.loc[ib, g].mean(),
                        "mean_cpm_healthy": cpm_a,
                        "mean_cpm_cd": cpm_b,
                        "log2fc_cpm": np.log2((cpm_b + 1) / (cpm_a + 1)),
                        "U": res["U"],
                        "p": res["p"],
                        "rank_biserial": res["rank_biserial"],
                    }
                )
    df = pd.DataFrame(rows)
    df["q"] = np.nan
    for _, idx in df.groupby("contrast").groups.items():
        df.loc[idx, "q"] = bh(df.loc[idx, "p"])
    return df


def effect_heatmap(tests, genes):
    fig, axes = plt.subplots(1, 2, figsize=(15.5, 10.5), sharey=True)
    for ax, (case, ref) in zip(axes, CONTRASTS):
        sub = tests[tests["contrast"] == f"{case}_vs_{ref}"]
        r = sub.pivot(index="gene", columns="label", values="rank_biserial").reindex(index=genes, columns=TEST_LABELS)
        q = sub.pivot(index="gene", columns="label", values="q").reindex(index=genes, columns=TEST_LABELS)
        n = sub.drop_duplicates("label").set_index("label").reindex(TEST_LABELS)
        im = ax.imshow(r.to_numpy(float), cmap=DIV_CMAP, vmin=-0.8, vmax=0.8, aspect="auto")
        for i in range(len(genes)):
            for j in range(len(TEST_LABELS)):
                v = r.iat[i, j]
                if np.isnan(v):
                    ax.text(j, i, "n/a", ha="center", va="center", fontsize=7, color="#666666")
                    continue
                star = "*" if q.iat[i, j] < ALPHA else ""
                ax.text(j, i, f"{v:+.2f}{star}", ha="center", va="center", fontsize=7.5,
                        color="white" if abs(v) > 0.55 else "#191919", fontweight="bold" if star else "normal")
        ticks = []
        for l in TEST_LABELS:
            na, nb = int(n.at[l, "n_donors_healthy"]), int(n.at[l, "n_donors_cd"])
            flag = " LOW n" if min(na, nb) < LOW_POWER else ""
            ticks.append(f"{SHORT[l]}\n(H={na}, CD={nb}){flag}")
        ax.set_xticks(range(len(TEST_LABELS)))
        ax.set_xticklabels(ticks, rotation=50, ha="right", fontsize=8.5)
        ax.axvline(len(FOCUS_LABELS) - 0.5, color="#191919", linewidth=1.5)
        ax.set_yticks(range(len(genes)))
        ax.set_yticklabels(genes)
        ax.set_title(f"{case} vs {ref}", loc="left")
        ax.spines[:].set_visible(False)
    axes[0].set_ylabel("known IBD target gene")
    cbar = fig.colorbar(im, ax=axes, fraction=0.025, pad=0.02)
    cbar.set_label("rank-biserial effect (donor level)\n>0: higher in CD, <0: higher in Healthy")
    fig.suptitle(
        "Known IBD targets: donor-level Mann-Whitney effect per focus cell type\n"
        f"(* = BH q < {ALPHA} within contrast; H/CD = donors with >= {MIN_CELLS} cells; LOW n = < {LOW_POWER} donors in a group;\n"
        "last column pools all 6 myeloid labels per donor, so it also reflects shifts in myeloid composition)",
        x=0.06, ha="left", fontsize=10.5,
    )
    return fig


def replication_scatter(rep):
    fig, ax = plt.subplots(figsize=(8.2, 7.6))
    d = rep.dropna(subset=["rank_biserial_disc", "rank_biserial_rep"])
    sig = d["q_pooled"] < ALPHA
    ax.axhline(0, color="#bdbdbd", linewidth=0.8)
    ax.axvline(0, color="#bdbdbd", linewidth=0.8)
    lim = 1.0
    ax.plot([-lim, lim], [-lim, lim], color="#9c9c9c", linestyle="--", linewidth=1, label="y = x")
    ax.scatter(d.loc[~sig, "rank_biserial_disc"], d.loc[~sig, "rank_biserial_rep"], s=26, color="#b5b5b5",
               edgecolors="white", linewidths=0.6, label=f"not significant pooled (n={int((~sig).sum())})")
    ax.scatter(d.loc[sig, "rank_biserial_disc"], d.loc[sig, "rank_biserial_rep"], s=40, color="#257de0",
               edgecolors="white", linewidths=0.6, label=f"pooled BH q < {ALPHA} (n={int(sig.sum())})")
    top = d[sig].assign(a=lambda x: x["rank_biserial_pooled"].abs()).nlargest(9, "a")
    texts = [ax.text(r["rank_biserial_disc"], r["rank_biserial_rep"], f"{r['gene']} | {SHORT[r['label']].splitlines()[0]}",
                     fontsize=7.5) for _, r in top.iterrows()]
    adjust_text(texts, ax=ax, expand=(1.3, 1.6), arrowprops=dict(arrowstyle="-", color="#9c9c9c", lw=0.5))
    rho = spearmanr(d["rank_biserial_disc"], d["rank_biserial_rep"]).statistic
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_xlabel("rank-biserial effect, Discovery cohort (CD_inflamed vs Healthy)")
    ax.set_ylabel("rank-biserial effect, Replication cohort (CD_inflamed vs Healthy)")
    same = d.loc[sig, "same_sign"].mean()
    ax.set_title(f"Known targets, CD_inflamed vs Healthy: Discovery vs Replication cohort\n"
                 f"Spearman rho = {rho:.2f} over {len(d)} gene x cell-type tests; {same:.0%} of pooled hits same sign",
                 loc="left")
    ax.legend(loc="upper left", frameon=False)
    ax.set_aspect("equal")
    return fig


def gene_summary(expr_label, expr_ref, tests, rep, genes):
    rows = []
    infl = tests[tests["contrast"] == "CD_inflamed_vs_Healthy"]
    for g in genes:
        pct_f = expr_label.loc[g]
        pct_r = expr_ref.loc[g]
        t_all = infl[infl["gene"] == g].dropna(subset=["rank_biserial"])
        pooled = t_all[t_all["label"] == POOLED].iloc[0]
        t = t_all[t_all["label"] != POOLED]
        up = t[(t["q"] < ALPHA) & (t["rank_biserial"] > 0)].sort_values("rank_biserial", ascending=False)
        down = t[(t["q"] < ALPHA) & (t["rank_biserial"] < 0)].sort_values("rank_biserial")
        best = t.loc[t["rank_biserial"].abs().idxmax()]
        rr = rep[(rep["gene"] == g)].set_index("label")
        rep_ok = [l for l in up["label"] if l in rr.index and rr.at[l, "same_sign"]]
        rows.append(
            {
                "gene": g,
                "drug_class": DRUG_CLASS[g],
                "expected_biology": EXPECTED.get(g, ""),
                "top_focus_label": pct_f.idxmax(),
                "max_pct_expr_focus": round(pct_f.max(), 2),
                "top_ref_category": pct_r.idxmax(),
                "max_pct_expr_ref": round(pct_r.max(), 2),
                "n_labels_up_inflamed": len(up),
                "n_labels_down_inflamed": len(down),
                "up_inflamed": "; ".join(f"{SHORT[r.label]} (r={r.rank_biserial:+.2f}, log2FC={r.log2fc_cpm:+.2f})" for r in up.itertuples()),
                "down_inflamed": "; ".join(f"{SHORT[r.label]} (r={r.rank_biserial:+.2f}, log2FC={r.log2fc_cpm:+.2f})" for r in down.itertuples()),
                "up_labels_same_sign_both_cohorts": len(rep_ok),
                "strongest_label": best["label"],
                "strongest_r": best["rank_biserial"],
                "strongest_q": best["q"],
                "pooled_myeloid_r": pooled["rank_biserial"],
                "pooled_myeloid_log2fc": pooled["log2fc_cpm"],
                "pooled_myeloid_q": pooled["q"],
            }
        )
    return pd.DataFrame(rows)


def ambient_check(meta, mean_dl, frac_dl, cpm, genes):
    sub = meta[(meta["label"] == "Fibroblasts") & (meta["n_cells"] >= MIN_CELLS)]
    ia = sub.index[sub["condition"] == "Healthy"]
    ib = sub.index[sub["condition"] == "CD_inflamed"]
    rows = []
    for g in genes:
        res = safe_mwu(mean_dl.loc[ia, g], mean_dl.loc[ib, g])
        rows.append({"gene": g, "label": "Fibroblasts", "n_donors_healthy": res["n_a"], "n_donors_cd": res["n_b"],
                     "mean_pct_expr_healthy": 100 * frac_dl.loc[ia, g].mean(),
                     "mean_pct_expr_cd": 100 * frac_dl.loc[ib, g].mean(),
                     "log2fc_cpm": np.log2((cpm.loc[ib, g].mean() + 1) / (cpm.loc[ia, g].mean() + 1)),
                     "rank_biserial": res["rank_biserial"], "p": res["p"]})
    df = pd.DataFrame(rows)
    df["q"] = bh(df["p"])
    return df


def main():
    t0 = time.time()
    adata, missing = load_genes(TARGETS + [g for g in AMBIENT_GENES if g not in TARGETS])
    genes = [g for g in TARGETS if g not in missing]
    missing = [g for g in missing if g in TARGETS]
    print(f"loaded {adata.n_obs:,} cells x {adata.n_vars} genes in {time.time() - t0:.0f}s; missing targets: {missing or 'none'}")
    savetab(pd.DataFrame({"gene": TARGETS, "present": [g not in missing for g in TARGETS],
                          "ensembl_id": [adata.var.at[g, "gene_ids"] if g in adata.var_names else "" for g in TARGETS]}),
            "q4_known_targets_presence")

    obs = adata.obs
    is_focus = obs["is_focus"].to_numpy()
    obs["dot_group"] = np.where(is_focus, obs["label"].astype(str), "ref: " + obs["category"].astype(str))
    mean_g, frac_g, n_g = group_means(adata, genes, "dot_group")
    ref_groups = sorted(g for g in mean_g.index if g.startswith("ref: "))
    cols = FOCUS_LABELS + ref_groups
    col_names = [SHORT[c] for c in FOCUS_LABELS] + [REF_NAMES.get(c[5:], c[5:]) + " [ref]" for c in ref_groups]
    pct = 100 * frac_g.loc[cols].T
    mean = mean_g.loc[cols].T

    focus = adata[is_focus].copy()
    mean_lc, frac_lc, n_lc = group_means(focus, genes, ["label", "condition"])
    lc_cols = [f"{l}||{c}" for l in FOCUS_LABELS for c in CONDITIONS]
    lc_cols = [c for c in lc_cols if c in mean_lc.index]

    expr_rows = []
    for grp in cols:
        for g in genes:
            expr_rows.append({"group": grp.removeprefix("ref: "), "group_type": "reference_category" if grp.startswith("ref: ") else "focus_label",
                              "condition": "all", "n_cells": int(n_g[grp]), "gene": g,
                              "pct_expressing": 100 * frac_g.at[grp, g], "mean_lognorm": mean_g.at[grp, g]})
    for grp in lc_cols:
        label, cond = grp.split("||")
        for g in genes:
            expr_rows.append({"group": label, "group_type": "focus_label", "condition": cond, "n_cells": int(n_lc[grp]),
                              "gene": g, "pct_expressing": 100 * frac_lc.at[grp, g], "mean_lognorm": mean_lc.at[grp, g]})
    expr = pd.DataFrame(expr_rows)
    savetab(expr, "q4_known_targets_expression")

    fig, ax = plt.subplots(figsize=(13, 9.5))
    sc = dotplot(ax, pct, mean, col_names,
                 "Where are known IBD targets expressed? Focus cell types (left) vs reference lineages (right, [ref])",
                 group_sep=[len(FOCUS_LABELS) - 0.5])
    add_dot_legends(fig, ax, sc)
    ax.set_xlabel("cell type (focus labels: all cells; reference: up to 300 sampled cells per non-focus label, pooled by lineage)")
    ax.set_ylabel("gene (max = highest mean log-norm expression across columns)")
    savefig(fig, "q4_dotplot_known_targets")

    pct_lc = 100 * frac_lc.loc[lc_cols].T
    mean_lc_t = mean_lc.loc[lc_cols].T
    lc_names = [f"{SHORT[c.split('||')[0]]} | {COND_SHORT[c.split('||')[1]]}" for c in lc_cols]
    fig, ax = plt.subplots(figsize=(16, 9.5))
    sc = dotplot(ax, pct_lc, mean_lc_t, lc_names,
                 "Known IBD targets by focus cell type and condition (H = Healthy, U = CD_uninflamed, I = CD_inflamed)",
                 group_sep=[i * 3 - 0.5 for i in range(1, len(FOCUS_LABELS))])
    add_dot_legends(fig, ax, sc)
    ax.set_xlabel("focus cell type | condition (pooled cells; see donor-level tests for statistics)")
    ax.set_ylabel("gene (max = highest mean log-norm expression across columns)")
    savefig(fig, "q4_dotplot_known_targets_by_condition")

    myeloid = focus[focus.obs["label"].isin(MYELOID_LABELS).to_numpy()].copy()
    myeloid.obs["label"] = POOLED
    all_genes = list(adata.var_names)
    tables = [donor_label_tables(focus, all_genes), donor_label_tables(myeloid, all_genes)]
    meta, mean_dl, frac_dl, cpm = (pd.concat(parts) for parts in zip(*tables))
    ambient = ambient_check(meta, mean_dl, frac_dl, cpm, [g for g in AMBIENT_GENES if g in all_genes])
    savetab(ambient, "q4_ambient_check_fibroblasts")
    long = pd.concat(
        [meta.assign(gene=g, mean_lognorm=mean_dl[g], pct_expressing=100 * frac_dl[g], cpm=cpm[g]) for g in genes],
        ignore_index=True,
    )
    savetab(long, "q4_known_targets_donor_means")

    tests = run_tests(meta, mean_dl, frac_dl, cpm, genes, CONTRASTS)
    tests.insert(2, "drug_class", tests["gene"].map(DRUG_CLASS))
    savetab(tests, "q4_known_targets_donor_tests")
    savefig(effect_heatmap(tests, genes), "q4_heatmap_rank_biserial")

    cohort_tests = pd.concat(
        [run_tests(meta, mean_dl, frac_dl, cpm, genes, CONTRASTS[:1], cohort=c) for c in ("Discovery", "Replication")]
    )
    pooled = tests[tests["contrast"] == "CD_inflamed_vs_Healthy"].set_index(["gene", "label"])
    disc = cohort_tests[cohort_tests["cohort"] == "Discovery"].set_index(["gene", "label"])
    repl = cohort_tests[cohort_tests["cohort"] == "Replication"].set_index(["gene", "label"])
    cols_keep = ["n_donors_healthy", "n_donors_cd", "rank_biserial", "log2fc_cpm", "p", "q"]
    rep = pd.concat(
        [pooled[cols_keep].add_suffix("_pooled"), disc[cols_keep].add_suffix("_disc"), repl[cols_keep].add_suffix("_rep")],
        axis=1,
    ).reset_index()
    rep["same_sign"] = np.sign(rep["rank_biserial_disc"]) == np.sign(rep["rank_biserial_rep"])
    rep["replicated_p05"] = rep["same_sign"] & (rep["p_disc"] < ALPHA) & (rep["p_rep"] < ALPHA)
    savetab(rep, "q4_known_targets_replication")

    d = rep.dropna(subset=["rank_biserial_disc", "rank_biserial_rep"])
    nonzero = d[(d["rank_biserial_disc"] != 0) | (d["rank_biserial_rep"] != 0)]
    sig_pooled = d[d["q_pooled"] < ALPHA]
    sig_disc = d[d["q_disc"] < ALPHA]
    summary = pd.DataFrame(
        [
            ("n gene x label tests with both cohorts testable", len(d)),
            ("Spearman rho (Discovery vs Replication effects)", spearmanr(d["rank_biserial_disc"], d["rank_biserial_rep"]).statistic),
            ("Pearson r (Discovery vs Replication effects)", pearsonr(d["rank_biserial_disc"], d["rank_biserial_rep"]).statistic),
            ("Spearman rho excluding all-tied tests", spearmanr(nonzero["rank_biserial_disc"], nonzero["rank_biserial_rep"]).statistic),
            ("n pooled hits (BH q < 0.05)", len(sig_pooled)),
            ("fraction of pooled hits with same sign in both cohorts", sig_pooled["same_sign"].mean()),
            ("n Discovery hits (BH q < 0.05 within Discovery)", len(sig_disc)),
            ("fraction of Discovery hits with same sign in Replication", sig_disc["same_sign"].mean()),
            ("fraction of Discovery hits with p < 0.05 and same sign in Replication",
             (sig_disc["same_sign"] & (sig_disc["p_rep"] < ALPHA)).mean()),
            ("n Replication hits (BH q < 0.05 within Replication)", int((d["q_rep"] < ALPHA).sum())),
        ],
        columns=["metric", "value"],
    )
    savetab(summary, "q4_replication_summary")
    savefig(replication_scatter(rep), "q4_replication_scatter")

    expr_label = 100 * frac_g.loc[FOCUS_LABELS].T
    expr_ref = (100 * frac_g.loc[ref_groups].T).rename(columns=lambda c: c[5:])
    gsum = gene_summary(expr_label, expr_ref, tests, rep, genes)
    savetab(gsum, "q4_known_targets_summary")

    with pd.option_context("display.width", 250, "display.max_columns", 30, "display.max_colwidth", 80):
        print(summary.to_string(index=False))
        print(gsum[["gene", "top_focus_label", "max_pct_expr_focus", "top_ref_category", "max_pct_expr_ref",
                    "n_labels_up_inflamed", "n_labels_down_inflamed", "up_inflamed"]].to_string(index=False))
        print(gsum[["gene", "down_inflamed", "strongest_label", "strongest_r", "pooled_myeloid_r", "pooled_myeloid_log2fc",
                    "pooled_myeloid_q"]].to_string(index=False))
        print(ambient.round(3).to_string(index=False))
        n_cd = meta[meta["n_cells"] >= MIN_CELLS].groupby(["label", "condition"]).size().unstack()
        print(n_cd)
    print(f"done in {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
