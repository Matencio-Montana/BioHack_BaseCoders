import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (
    CONDITIONS,
    FOCUS_LABELS,
    MYELOID_LABELS,
    SUBSET_H5AD,
    bh,
    group_means,
    mwu_effect,
    savefig,
    savetab,
)

import h5py
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.sparse as sp
from anndata import AnnData
from anndata.io import read_elem

TARGETS = [
    "TNF", "IL23A", "IL12B", "IL1B", "IL6", "OSM", "OSMR", "TNFSF15", "JAK1", "JAK2",
    "TYK2", "ITGA4", "ITGB7", "MADCAM1", "S1PR1", "TREM1", "CXCL8", "CCR2", "IL11", "IL6ST",
]
STRESS_GENES = [
    "FOS", "FOSB", "JUN", "JUNB", "JUND", "EGR1", "IER2", "IER3", "ATF3", "ZFP36", "DUSP1",
    "HSPA1A", "HSPA1B", "HSPA8", "HSP90AA1", "DNAJB1", "HSPH1",
    "EGR2", "EGR3", "NR4A1", "IER5", "HSPA6", "HSPE1", "HSPD1", "HSPB1", "DNAJA1", "BAG3",
]
UNANNOTATED_RE = r"^[A-Z]{1,2}\d{5,6}\.\d+$|^LINC\d+|-AS\d+$|^MIR\d+|^SNOR[AD]\d+|^ENSG\d+|-DT$"
# 2% of cells in one label x condition group: low enough to keep sparse, inflammation-induced cytokines
# (IL11, IL12B are ~1-3% in inflamed cells), high enough to drop genes no pseudo-bulk test can resolve
PCT_THRESHOLD = 2.0
MIN_GROUP_CELLS = 100
# donor support: >= 2 expressing cells of one focus label in >= 5 donors, so no single donor drives a gene
MIN_DONORS = 5
MIN_EXPR_CELLS = 2
MIN_CELLS_PER_DONOR = 10
CELL_GROUPS = {
    "Monocytes (both labels)": ["Monocytes S100A8/9+", "Monocytes SOD2+"],
    "Macrophages (all 4 labels)": ["Macrophages CD163-lo", "Macrophages CD163-hi", "Macrophages ITGA4+",
                                   "Macrophages CCL3/4+ CXCL9/10+"],
}
UBIQ_PCT = 80.0
UBIQ_MIN_REF = 6
MARKER_SPECIFICITY = 50.0
ALPHA = 0.05
SWEEP = [0.5, 1, 2, 5, 10, 20]
DONOR_SWEEP = [3, 5, 10, 20, 50]
SHORT = {
    "Fibroblasts": "fibro",
    "Macrophages CD163-lo": "mac_cd163lo",
    "Macrophages CD163-hi": "mac_cd163hi",
    "Macrophages ITGA4+": "mac_itga4",
    "Macrophages CCL3/4+ CXCL9/10+": "mac_ccl34_cxcl910",
    "Monocytes S100A8/9+": "mono_s100a89",
    "Monocytes SOD2+": "mono_sod2",
}
EXCLUSION_ORDER = ["low_expression", "mt", "ribo", "mito_ribo", "hb", "stress", "unannotated", "ubiquitous",
                   "composition_marker"]


def load_x():
    with h5py.File(SUBSET_H5AD, "r") as f:
        obs = read_elem(f["obs"])
        var = read_elem(f["var"])
        X = read_elem(f["X"])
    return X, obs, var


def indicator(keys):
    codes, uniques = pd.factorize(pd.Series(keys).astype(str))
    ind = sp.csr_matrix((np.ones(len(codes), np.float32), (codes, np.arange(len(codes)))), shape=(len(uniques), len(codes)))
    return ind, pd.Index(uniques)


def group_pct(ind, uniques, B):
    n = np.asarray(ind.sum(axis=1)).ravel()
    hits = np.asarray((ind @ B).todense())
    return pd.DataFrame(100 * hits / n[:, None], index=uniques), pd.Series(n, index=uniques)


def composition_test(adata, markers):
    rows = []
    obs = adata.obs
    donors = obs[["individual_id", "condition"]].drop_duplicates("individual_id").set_index("individual_id")["condition"].astype(str)
    mye = adata[obs["label"].isin(MYELOID_LABELS).to_numpy()].copy()
    genes = sorted(set(markers.index))
    pooled_mean, _, pooled_n = group_means(mye, genes, "individual_id")
    pooled_mean = pooled_mean[pooled_n >= MIN_CELLS_PER_DONOR]
    unit = mye.obs["label"].astype(str)
    for name, labels in CELL_GROUPS.items():
        mye.obs[name] = np.where(unit.isin(labels), name, "other")
    group_cols = ["label"] + list(CELL_GROUPS)
    unit_means = []
    for col in group_cols:
        m, _, n = group_means(mye, genes, ["individual_id", col])
        unit_means.append(m[n >= MIN_CELLS_PER_DONOR])
    lab_mean = pd.concat(unit_means)
    lab_donor = lab_mean.index.str.split("||", regex=False).str[0]
    lab_label = lab_mean.index.str.split("||", regex=False).str[1]
    for g, label in markers.items():
        cond = donors.reindex(pooled_mean.index)
        pooled = mwu_effect(pooled_mean.loc[cond == "Healthy", g], pooled_mean.loc[cond == "CD_inflamed", g])
        sel = lab_label == label
        cond_l = donors.reindex(lab_donor[sel]).to_numpy()
        vals = lab_mean.loc[sel, g].to_numpy()
        within = mwu_effect(vals[cond_l == "Healthy"], vals[cond_l == "CD_inflamed"])
        rows.append({"gene": g, "marker_of": label,
                     "pooled_n_healthy": pooled["n_a"], "pooled_n_inflamed": pooled["n_b"],
                     "pooled_rank_biserial": pooled["rank_biserial"], "pooled_p": pooled["p"],
                     "within_n_healthy": within["n_a"], "within_n_inflamed": within["n_b"],
                     "within_rank_biserial": within["rank_biserial"], "within_p": within["p"]})
    df = pd.DataFrame(rows)
    df["pooled_q"] = bh(df["pooled_p"])
    df["within_q"] = bh(df["within_p"])
    # within-label q is NaN when < 3 healthy donors: then the per-cell change cannot be shown, so treat as not significant
    df["composition_driven"] = (df["pooled_q"] < ALPHA) & (df["pooled_rank_biserial"] > 0) & ~(df["within_q"] < ALPHA)
    return df


def threshold_figure(pct_lc_max, pct_label_max, donors_max, base_excl, chosen, targets):
    fig, axes = plt.subplots(1, 2, figsize=(14, 5.6))
    grid = np.logspace(-1, np.log10(60), 80)
    ax = axes[0]
    series = [
        ("max % over focus label x condition (chosen rule)", pct_lc_max, "#257de0", "-"),
        ("max % over focus labels (conditions pooled)", pct_label_max, "#f47230", "-"),
        ("chosen rule, after category exclusions", pct_lc_max[~base_excl], "#257de0", "--"),
    ]
    for name, vals, color, ls in series:
        ax.plot(grid, [(vals >= t).sum() for t in grid], color=color, linestyle=ls, linewidth=2, label=name)
    ax.axvline(PCT_THRESHOLD, color="#191919", linewidth=1)
    ax.text(PCT_THRESHOLD * 1.08, 0.6, f"chosen: {PCT_THRESHOLD:g}%\n{chosen:,} genes kept",
            transform=ax.get_xaxis_transform(), va="top", fontsize=9)
    tv = pct_lc_max.reindex(targets).sort_values()
    ax.scatter(tv.clip(lower=0.1), np.full(len(tv), 1000), marker="|", s=120, color="#c8463d",
               label="known control targets (position = their max %)")
    for g, v in tv.items():
        if v < 6:
            ax.annotate(g, (max(v, 0.1), 1000), xytext=(0, 9), textcoords="offset points",
                        fontsize=7, rotation=90, ha="center", va="bottom", color="#7a1f1a")
    ax.set_ylim(0, None)
    ax.set_xscale("log")
    ax.set_xlabel("minimum % of cells expressing (counts > 0) in at least one group, log scale")
    ax.set_ylabel("number of genes passing")
    ax.set_title("Genes passing a minimum-expression threshold", loc="left")
    ax.legend(frameon=False, fontsize=8.5, loc="upper right")
    ax.grid(color="#e6e6e6", linewidth=0.5)
    ax = axes[1]
    ks = np.arange(1, 151)
    ax.plot(ks, [(donors_max >= k).sum() for k in ks], color="#00b894", linewidth=2,
            label=f">= {MIN_EXPR_CELLS} expressing cells in >= k donors (best focus label)")
    ax.plot(ks, [((donors_max >= k) & (pct_lc_max >= PCT_THRESHOLD)).sum() for k in ks], color="#257de0", linewidth=2,
            linestyle="--", label=f"same, and passing the {PCT_THRESHOLD:g}% rule")
    ax.axvline(MIN_DONORS, color="#191919", linewidth=1)
    ax.text(MIN_DONORS + 2, ax.get_ylim()[1] * 0.95, f"chosen: >= {MIN_DONORS} donors", va="top", fontsize=9)
    ax.set_xlabel("k = minimum number of donors")
    ax.set_ylabel("number of genes passing")
    ax.set_title(f"Donor support: genes detected in >= {MIN_EXPR_CELLS} cells of one label in >= k donors", loc="left")
    ax.legend(frameon=False, fontsize=8.5)
    ax.grid(color="#e6e6e6", linewidth=0.5)
    fig.suptitle("Gene filter: how many genes survive each minimum-expression rule (33,538 genes in total)",
                 x=0.01, ha="left", fontsize=11)
    return fig


def removal_figure(flags, keep):
    flagged = flags.sum()
    remaining = np.ones(len(flags), bool)
    seq = {}
    for c in EXCLUSION_ORDER:
        hit = flags[c].to_numpy() & remaining
        seq[c] = hit.sum()
        remaining &= ~flags[c].to_numpy()
    names = {
        "low_expression": f"low expression (< {PCT_THRESHOLD:g}% or < {MIN_DONORS} donors)",
        "mt": "mitochondrial (MT-)", "ribo": "ribosomal (RPL/RPS)", "mito_ribo": "mito-ribosomal (MRPL/MRPS)",
        "hb": "hemoglobin", "stress": "dissociation / stress", "unannotated": "unannotated / lncRNA-like",
        "ubiquitous": "ubiquitous (>= 80% everywhere)", "composition_marker": "composition-driven marker",
    }
    fig, axes = plt.subplots(1, 2, figsize=(14, 5.2), sharey=True)
    y = np.arange(len(EXCLUSION_ORDER))
    for ax, vals, title, color in [
        (axes[0], [flagged[c] for c in EXCLUSION_ORDER], "Genes flagged by each filter (overlapping)", "#9dc8f7"),
        (axes[1], [seq[c] for c in EXCLUSION_ORDER], "Genes removed when filters are applied in this order", "#2370cd"),
    ]:
        ax.barh(y, vals, color=color, height=0.65)
        for yi, v in zip(y, vals):
            ax.text(v, yi, f" {v:,}", va="center", fontsize=9)
        ax.set_xscale("symlog", linthresh=10)
        ax.set_xlabel("number of genes (symlog scale)")
        ax.set_title(title, loc="left")
        ax.grid(axis="x", color="#e6e6e6", linewidth=0.5)
        ax.set_xlim(0, max(vals) * 4)
    axes[0].set_yticks(y)
    axes[0].set_yticklabels([names[c] for c in EXCLUSION_ORDER])
    axes[0].invert_yaxis()
    fig.suptitle(f"Gene filter summary: {len(flags):,} genes -> {int(keep.sum()):,} kept", x=0.01, ha="left", fontsize=11)
    return fig


def main():
    t0 = time.time()
    X, obs, var = load_x()
    print(f"loaded X {X.shape} in {time.time() - t0:.0f}s")
    B = sp.csr_matrix((np.ones_like(X.data), X.indices, X.indptr), shape=X.shape)
    genes = var.index
    is_focus = obs["is_focus"].to_numpy()
    label = obs["label"].astype(str).to_numpy()
    cond = obs["condition"].astype(str).to_numpy()

    ind, uni = indicator(np.where(is_focus, label, "__ref__"))
    pct_label, n_label = group_pct(ind, uni, B)
    pct_label = pct_label.loc[FOCUS_LABELS].T.set_axis(genes)

    ind, uni = indicator(np.where(is_focus, np.char.add(np.char.add(label.astype(str), "||"), cond.astype(str)), "__ref__"))
    pct_lc, n_lc = group_pct(ind, uni, B)
    lc_ok = [g for g in uni if g != "__ref__" and n_lc[g] >= MIN_GROUP_CELLS]
    pct_lc = pct_lc.loc[lc_ok].T.set_axis(genes)
    print("label x condition groups used:", len(lc_ok), "of", len(uni) - 1)

    ind, uni = indicator(np.where(is_focus, "focus", "ref: " + obs["category"].astype(str).to_numpy()))
    pct_cat, _ = group_pct(ind, uni, B)
    focus_row = ind[uni.get_loc("focus")]
    n_focus = focus_row.sum()
    mean_focus = np.asarray((focus_row @ X).todense()).ravel() / n_focus
    ref_cols = sorted(c for c in uni if c.startswith("ref: "))
    pct_ref = pct_cat.loc[ref_cols].T.set_axis(genes).rename(columns=lambda c: c[5:])
    pct_focus_all = pct_cat.loc["focus"].to_numpy()

    focus_idx = np.flatnonzero(is_focus)
    dl_keys = pd.Series(obs["individual_id"].astype(str).to_numpy()[focus_idx] + "||" + label[focus_idx])
    codes, uni_dl = pd.factorize(dl_keys)
    ind_dl = sp.csr_matrix((np.ones(len(codes), np.float32), (codes, focus_idx)), shape=(len(uni_dl), X.shape[0]))
    n_dl = np.asarray(ind_dl.sum(axis=1)).ravel()
    hits_dl = (ind_dl @ B).tocsr()
    hits_dl.data = (hits_dl.data >= MIN_EXPR_CELLS).astype(np.float32)
    dl_label = pd.Index(uni_dl).str.split("||", regex=False).str[1]
    lab_codes = pd.Index(FOCUS_LABELS).get_indexer(dl_label)
    ind_lab = sp.csr_matrix((np.ones(len(lab_codes), np.float32), (lab_codes, np.arange(len(lab_codes)))),
                            shape=(len(FOCUS_LABELS), len(lab_codes)))
    donors_per_label = pd.DataFrame(np.asarray((ind_lab @ hits_dl).todense()).T, index=genes, columns=FOCUS_LABELS)
    del hits_dl, B
    print(f"aggregations done in {time.time() - t0:.0f}s")

    table = pd.DataFrame(index=genes)
    table["gene_id"] = var["gene_ids"].to_numpy()
    for lab in FOCUS_LABELS:
        table[f"pct_{SHORT[lab]}"] = pct_label[lab].to_numpy()
    table["max_pct_focus_label"] = pct_label.max(axis=1).to_numpy()
    table["top_focus_label"] = pct_label.idxmax(axis=1).to_numpy()
    table["max_pct_focus_label_condition"] = pct_lc.max(axis=1).to_numpy()
    table["top_focus_label_condition"] = pct_lc.idxmax(axis=1).str.replace("||", " | ", regex=False).to_numpy()
    table["pct_all_focus"] = pct_focus_all
    table["mean_lognorm_focus"] = mean_focus
    for c in pct_ref.columns:
        table[f"pct_ref_{c.replace(' ', '_')}"] = pct_ref[c].to_numpy()
    table["max_donors_expr"] = donors_per_label.max(axis=1).to_numpy()
    table["top_label_donors_expr"] = donors_per_label.idxmax(axis=1).to_numpy()

    pct_sorted = np.sort(pct_label.to_numpy(), axis=1)
    table["marker_specificity"] = pct_sorted[:, -1] - pct_sorted[:, -2]
    sym = table.index.to_series()
    table["flag_low_expression"] = ~((table["max_pct_focus_label_condition"] >= PCT_THRESHOLD)
                                     & (table["max_donors_expr"] >= MIN_DONORS))
    table["flag_mt"] = sym.str.startswith("MT-")
    table["flag_ribo"] = sym.str.match(r"^RP[SL]\d|^RPLP\d|^RPSA$")
    table["flag_mito_ribo"] = sym.str.match(r"^MRP[SL]\d")
    table["flag_hb"] = sym.str.match(r"^HB[ABDEGMQZ]\d?$")
    table["flag_stress"] = sym.isin(STRESS_GENES)
    table["flag_unannotated"] = sym.str.contains(UNANNOTATED_RE, regex=True)
    table["flag_ubiquitous"] = (pct_label.min(axis=1).to_numpy() >= UBIQ_PCT) & ((pct_ref >= UBIQ_PCT).sum(axis=1).to_numpy() >= UBIQ_MIN_REF)
    table["marker_of"] = np.where(table["marker_specificity"] > MARKER_SPECIFICITY, table["top_focus_label"], "")
    # S100A8/9-type genes are shared by both monocyte labels, so a single-label rule misses them
    for name, labels in CELL_GROUPS.items():
        others = [l for l in FOCUS_LABELS if l not in labels]
        spec = pct_label[labels].min(axis=1).to_numpy() - pct_label[others].max(axis=1).to_numpy()
        table[f"group_specificity_{name.split()[0].lower()}"] = spec
        table.loc[(spec > MARKER_SPECIFICITY) & (table["marker_of"] == ""), "marker_of"] = name
    table["flag_marker"] = table["marker_of"] != ""

    markers = table.loc[table["flag_marker"] & (table["marker_of"] != "Fibroblasts"), "marker_of"]
    adata = AnnData(X=X, obs=obs, var=var)
    comp = composition_test(adata, markers)
    savetab(comp, "genefilter_marker_composition_tests")
    table["flag_composition_marker"] = sym.isin(comp.loc[comp["composition_driven"], "gene"])

    flag_cols = [f"flag_{c}" for c in EXCLUSION_ORDER]
    flags = table[flag_cols].set_axis(EXCLUSION_ORDER, axis=1).astype(bool)
    table["keep"] = ~flags.any(axis=1)
    table["reason"] = flags.apply(lambda r: ";".join(c for c in EXCLUSION_ORDER if r[c]), axis=1)
    table["caution"] = np.where(table["flag_marker"] & table["keep"],
                                "pure marker of " + table["marker_of"] + ": compare conditions only within cell type", "")
    table["is_control_target"] = sym.isin(TARGETS)
    table = table.round(4)
    savetab(table.rename_axis("gene").reset_index(), "genefilter_gene_table")
    excl = table.loc[~table["keep"], ["gene_id", "reason", "max_pct_focus_label_condition", "max_donors_expr", "pct_all_focus"]]
    savetab(excl.rename_axis("gene").reset_index(), "genefilter_exclusion_list")

    base_excl = flags.drop(columns="low_expression").any(axis=1).to_numpy()
    rows = []
    for t in SWEEP:
        for rule, col in [("label_x_condition", "max_pct_focus_label_condition"), ("label", "max_pct_focus_label")]:
            ok = table[col] >= t
            rows.append({"rule": f"pct >= {t:g}% in >= 1 focus {rule.replace('_', ' ')}", "n_pass": int(ok.sum()),
                         "n_pass_after_category_exclusions": int((ok & ~base_excl).sum()),
                         "n_control_targets_pass": int(ok[TARGETS].sum())})
    for k in DONOR_SWEEP:
        ok = table["max_donors_expr"] >= k
        rows.append({"rule": f">= {MIN_EXPR_CELLS} expressing cells in >= {k} donors (one focus label)", "n_pass": int(ok.sum()),
                     "n_pass_after_category_exclusions": int((ok & ~base_excl).sum()), "n_control_targets_pass": int(ok[TARGETS].sum())})
    ok = ~table["flag_low_expression"]
    rows.append({"rule": f"CHOSEN: pct >= {PCT_THRESHOLD:g}% in >= 1 focus label x condition AND >= {MIN_DONORS} donors",
                 "n_pass": int(ok.sum()), "n_pass_after_category_exclusions": int((ok & ~base_excl).sum()),
                 "n_control_targets_pass": int(ok[TARGETS].sum())})
    sweep = pd.DataFrame(rows)
    savetab(sweep, "genefilter_threshold_sweep")

    seq_remaining = np.ones(len(table), bool)
    summary = []
    for c in EXCLUSION_ORDER:
        f = flags[c].to_numpy()
        summary.append({"category": c, "n_flagged": int(f.sum()), "n_removed_sequential": int((f & seq_remaining).sum()),
                        "n_flagged_only_by_this": int((f & (flags.sum(axis=1).to_numpy() == 1)).sum())})
        seq_remaining &= ~f
    summary.append({"category": "marker_caution_kept", "n_flagged": int(table["flag_marker"].sum()),
                    "n_removed_sequential": 0, "n_flagged_only_by_this": int((table["caution"] != "").sum())})
    summary.append({"category": "kept", "n_flagged": int(table["keep"].sum()), "n_removed_sequential": 0,
                    "n_flagged_only_by_this": 0})
    summary = pd.DataFrame(summary)
    savetab(summary, "genefilter_summary")

    savefig(threshold_figure(table["max_pct_focus_label_condition"], table["max_pct_focus_label"], table["max_donors_expr"],
                             base_excl, int(table["keep"].sum()), TARGETS), "genefilter_threshold_curve")
    savefig(removal_figure(flags, table["keep"]), "genefilter_removal_summary")

    ctrl = table.loc[TARGETS, ["max_pct_focus_label", "max_pct_focus_label_condition", "top_focus_label_condition",
                               "max_donors_expr", "marker_specificity", "keep", "reason"]]
    savetab(ctrl.rename_axis("gene").reset_index(), "genefilter_control_targets")
    with pd.option_context("display.width", 250, "display.max_columns", 20):
        print(sweep.to_string(index=False))
        print(summary.to_string(index=False))
        print(ctrl.to_string())
        print(comp.sort_values("pooled_rank_biserial", ascending=False).head(25).round(3).to_string(index=False))
        print("ubiquitous:", list(table.index[table["flag_ubiquitous"]]))
        print("marker counts per label:", table.loc[table["flag_marker"], "marker_of"].value_counts().to_dict())
    print(f"kept {int(table['keep'].sum()):,} of {len(table):,} genes; control targets kept {int(ctrl['keep'].sum())}/{len(TARGETS)}")
    print(f"done in {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
