import sys
import textwrap
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import anndata as ad
import h5py
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import psutil
import scanpy as sc
import scipy.sparse as sp

from common import (
    CONDITION_COLORS,
    CONDITIONS,
    DATA,
    FIBRO_LABELS,
    MYELOID_LABELS,
    SEED,
    SUBSET_H5AD,
    bh,
    donor_table,
    mwu_effect,
    savefig,
    savetab,
)
from q3_harmony import run_harmony

MIN_GENES = 200
MAX_PCT_MT = 20
N_HVG = 2000
N_PCS = 30
RESOLUTIONS = [0.3, 0.4, 0.5, 0.6, 0.8]
# Fibroblasts: 0.3 merges the two inflammatory states (F2/F3) and the two PDGFRA-hi crypt-top states;
# myeloid: 0.8 only splits the neutrophil-like and C1Q+ clusters further, so 0.4 is the coarsest interpretable cut.
CHOSEN_RES = {"fibroblast": 0.5, "myeloid": 0.4}
MIN_DONOR_CELLS = {"fibroblast": 10, "myeloid": 20}
COMPARISONS = [("Healthy", "CD_inflamed"), ("Healthy", "CD_uninflamed")]
T0 = time.time()

SUBSTATE_NAMES = {
    "fibroblast": {
        "0": "contam: myeloid doublets (TYROBP, LYZ)",
        "1": "ADAMDEC1+ CCL11+ CFD+ lamina propria",
        "2": "inflammatory VCAM1+ NNMT+ CCL2+",
        "3": "inflammatory MMP1/3+ CHI3L1+ CXCL1+",
        "4": "ADAMDEC1+ IL34+ ALDH1A3+ lamina propria",
        "5": "contam: plasma-cell doublets (JCHAIN)",
        "6": "HHIP+ NPNT+ myofibroblast",
        "7": "SOX6+ EDNRB+ PDGFRA-hi crypt-top/villus",
        "8": "F3+ NRG1+ NPY+ PDGFRA-hi crypt-top telocyte",
        "9": "contam: enteric glia (NRXN1, CDH19)",
        "10": "contam: enterocyte doublets (FABP1)",
        "11": "contam: T-cell doublets (CD2)",
        "12": "C3+ TNFSF11+ CD74+ lymphoid-associated stroma",
        "13": "DES+ GREM2+ smooth muscle",
        "14": "ACTA2+ TAGLN+ low-complexity myofibroblast",
        "15": "lowQ: ribosomal-dominated",
        "16": "contam: goblet doublets (MUC2)",
        "17": "MYOCD+ COL6A5+ pericryptal myofibroblast-like",
        "18": "DCN+ ADH1B+ MGP+ submucosal/adventitial",
        "19": "contam: Paneth doublets (DEFA5)",
        "20": "contam: B-cell doublets (MS4A1)",
    },
    "myeloid": {
        "0": "contam: epithelial doublets (PHGR1, DEFA5)",
        "1": "APOE+ MMP9+ PLA2G2D+ macrophage",
        "2": "C1Q+ SELENOP+ resident macrophage",
        "3": "proliferating (MKI67, TOP2A)",
        "4": "contam: plasma-cell doublets (JCHAIN)",
        "5": "CD163-hi ITGA9+ resident macrophage (high-complexity)",
        "6": "FCN1+ VCAN+ CD300E+ monocyte-derived inflammatory",
        "7": "FLT3+ CIITA+ AFF3+ DC-like",
        "8": "contam: T-cell doublets (CD3D, CD2)",
        "9": "CLEC9A+ cDC1-like",
        "10": "CCL3/4+ CXCL10+ CD40+ CD80+ activated macrophage",
        "11": "metallothionein-hi (MT2A, MT1X) C1Q+ macrophage",
        "12": "LAMP3+ BIRC3+ mature/migratory DC-like",
        "13": "S100A8/9+ FCGR3B+ CSF3R+ neutrophil-like",
        "14": "ACSM3+ PDE4D+ unclear",
    },
}
EXCLUDE_FROM_ABUNDANCE = {
    comp: {k for k, v in names.items() if v.startswith(("contam", "lowQ"))} for comp, names in SUBSTATE_NAMES.items()
}

MARKER_PANEL = {
    "fibroblast": ["PDGFRA", "BMP4", "F3", "SOX6", "WNT5A", "ADAMDEC1", "CCL19", "CCL21", "APOE", "C3", "PI16",
                   "CD34", "ACTA2", "MYH11", "DES", "NRG1", "IL11", "CHI3L1", "MMP1", "MMP3", "PDPN", "WNT2B",
                   "SFRP1", "SFRP2", "IL6", "CXCL1", "CXCL5", "TNFAIP6", "IL24", "INHBA", "POSTN", "COL1A1",
                   "TYROBP", "PTPRC", "JCHAIN", "EPCAM", "CDH19"],
    "myeloid": ["S100A8", "S100A9", "FCN1", "VCAN", "CD14", "FCGR3A", "SOD2", "IL1B", "TNF", "CXCL8", "OSM",
                "CXCL9", "CXCL10", "CCL3", "CCL4", "IDO1", "ITGA4", "CD163", "LYVE1", "MRC1", "C1QA", "C1QB",
                "C1QC", "APOE", "SELENOP", "CD209", "ACP5", "SPP1", "CHIT1", "MKI67", "HLA-DRA", "CLEC10A",
                "CD1C", "FCGR3B", "CSF3R", "LAMP3", "CLEC9A", "FLT3", "MT2A", "JCHAIN", "CD3D", "EPCAM"],
}


def log(msg: str):
    print(f"[{time.time() - T0:6.0f}s | {psutil.Process().memory_info().rss / 1e9:.2f} GB] {msg}", flush=True)


def load_compartment(labels: list[str]) -> ad.AnnData:
    with h5py.File(SUBSET_H5AD, "r") as f:
        obs = ad.io.read_elem(f["obs"])
        var = ad.io.read_elem(f["var"])
        lab = obs["label"].astype(str)
        idx = np.flatnonzero((obs["is_focus"].to_numpy()) & lab.isin(labels).to_numpy())
        X = ad.io.sparse_dataset(f["X"])[idx]
    obs = obs.iloc[idx].copy()
    for c in obs.columns:
        if isinstance(obs[c].dtype, pd.CategoricalDtype):
            obs[c] = obs[c].astype(str)
    obs["condition"] = pd.Categorical(obs["condition"], categories=CONDITIONS)
    return ad.AnnData(X=sp.csr_matrix(X), obs=obs, var=var[["gene_ids", "mt", "ribo", "hb"]])


def embed(adata: ad.AnnData) -> ad.AnnData:
    sc.pp.highly_variable_genes(adata, flavor="seurat", n_top_genes=N_HVG + 200)
    # MT/ribosomal/hemoglobin genes track cell quality, not identity
    disp = adata.var["dispersions_norm"].where(adata.var["highly_variable"] &
                                               ~(adata.var["mt"] | adata.var["ribo"] | adata.var["hb"]))
    hvg = disp.dropna().sort_values(ascending=False).index[:N_HVG]
    sub = adata[:, hvg].copy()
    sc.pp.scale(sub, max_value=10)
    sc.pp.pca(sub, n_comps=N_PCS, random_state=SEED)
    sub.obsm["X_harmony"] = run_harmony(sub.obsm["X_pca"], sub.obs["individual_id"].to_numpy(), random_state=SEED)
    sc.pp.neighbors(sub, use_rep="X_harmony", n_neighbors=15, random_state=SEED)
    for res in RESOLUTIONS:
        sc.tl.leiden(sub, resolution=res, key_added=f"leiden_{res}", flavor="igraph", n_iterations=2,
                     random_state=SEED)
    sc.tl.umap(sub, random_state=SEED)
    for k in [c for c in sub.obs.columns if c.startswith("leiden_")]:
        adata.obs[k] = sub.obs[k]
    adata.obsm["X_umap"] = sub.obsm["X_umap"]
    adata.obsm["X_harmony"] = sub.obsm["X_harmony"]
    return adata


def markers(adata: ad.AnnData, key: str, comp: str) -> pd.DataFrame:
    expressed = np.asarray((adata.X > 0).mean(axis=0)).ravel() >= 0.01
    keep = expressed & ~(adata.var["mt"] | adata.var["ribo"] | adata.var["hb"]).to_numpy()
    sub = adata[:, keep]
    sc.tl.rank_genes_groups(sub, key, method="wilcoxon", pts=True, use_raw=False, key_added="rgg")
    df = sc.get.rank_genes_groups_df(sub, group=None, key="rgg")
    df = df.rename(columns={"names": "gene", "group": "subcluster"})
    df["rank"] = df.groupby("subcluster").cumcount() + 1
    df = df[(df["logfoldchanges"] > 0.25)].copy()
    df["rank"] = df.groupby("subcluster").cumcount() + 1
    df.insert(0, "compartment", comp)
    return df[df["rank"] <= 50]


def donor_abundance(adata: ad.AnnData, comp: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    donors = donor_table(adata.obs)
    # contaminant / low-quality sub-clusters are left out of the denominator so they cannot dilute real states
    clean = adata.obs[~adata.obs["subcluster_id"].isin(EXCLUDE_FROM_ABUNDANCE[comp])]
    counts = pd.crosstab(clean["individual_id"], clean["subcluster"].cat.remove_unused_categories())
    tot = counts.sum(axis=1)
    keep = tot >= MIN_DONOR_CELLS[comp]
    prop = counts[keep].div(tot[keep], axis=0)
    rows = []
    for cohort in ["All", "Discovery", "Replication"]:
        d = donors if cohort == "All" else donors[donors["cohort"] == cohort]
        for a, b in COMPARISONS:
            ia = d.index[d["condition"] == a].intersection(prop.index)
            ib = d.index[d["condition"] == b].intersection(prop.index)
            for sc_ in prop.columns:
                r = mwu_effect(prop.loc[ia, sc_], prop.loc[ib, sc_])
                rows.append({"compartment": comp, "subcluster": sc_, "cohort": cohort, "group_a": a, "group_b": b,
                             "mean_a": prop.loc[ia, sc_].mean(), "mean_b": prop.loc[ib, sc_].mean(), **r})
    res = pd.DataFrame(rows)
    res["q"] = np.nan
    for _, idx in res.groupby(["cohort", "group_a", "group_b"]).groups.items():
        res.loc[idx, "q"] = bh(res.loc[idx, "p"])
    return prop.join(donors[["condition", "cohort"]]), res


def plot_umaps(adata, comp, key):
    rng = np.random.default_rng(SEED)
    order = rng.permutation(adata.n_obs)
    um = adata.obsm["X_umap"][order]
    obs = adata.obs.iloc[order]
    fig, axes = plt.subplots(1, 3, figsize=(20, 6.2))
    cats = adata.obs["subcluster"].cat.categories
    cmap = plt.get_cmap("tab20")
    for i, c in enumerate(cats):
        m = (obs["subcluster"] == c).to_numpy()
        axes[0].scatter(um[m, 0], um[m, 1], s=1.5, color=cmap(i % 20), lw=0, rasterized=True, label=c)
        cx, cy = np.median(adata.obsm["X_umap"][(adata.obs["subcluster"] == c).to_numpy()], axis=0)
        axes[0].text(cx, cy, c.split(" ")[0], fontsize=9, weight="bold", ha="center")
    axes[0].legend(markerscale=6, fontsize=7, bbox_to_anchor=(0.5, -0.05), loc="upper center", ncol=2, frameon=False)
    axes[0].set_title(f"{comp}: sub-clusters (Leiden res {CHOSEN_RES[comp]}, Harmony on donor)")
    for cond in CONDITIONS:
        m = (obs["condition"] == cond).to_numpy()
        axes[1].scatter(um[m, 0], um[m, 1], s=1.5, color=CONDITION_COLORS[cond], lw=0, rasterized=True,
                        label=f"{cond} ({m.sum():,} cells)")
    axes[1].legend(markerscale=6, fontsize=8, frameon=False, loc="best")
    axes[1].set_title(f"{comp}: condition")
    third = "label" if adata.obs["label"].nunique() > 1 else "cohort"
    for i, lab in enumerate(sorted(adata.obs[third].unique())):
        m = (obs[third] == lab).to_numpy()
        axes[2].scatter(um[m, 0], um[m, 1], s=1.5, color=plt.get_cmap("Set2")(i), lw=0, rasterized=True, label=lab)
    axes[2].legend(markerscale=6, fontsize=8, frameon=False, loc="best")
    axes[2].set_title(f"{comp}: {'original atlas label' if third == 'label' else 'cohort'}")
    for ax in axes:
        ax.set_xlabel("UMAP 1")
        ax.set_ylabel("UMAP 2")
        ax.set_xticks([])
        ax.set_yticks([])
    fig.tight_layout()
    savefig(fig, f"q3_{comp}_umap")


def plot_dotplot(adata, comp):
    genes = [g for g in MARKER_PANEL[comp] if g in adata.var_names]
    dp = sc.pl.dotplot(adata, genes, groupby="subcluster", standard_scale="var", show=False, return_fig=True,
                       title=f"{comp} sub-cluster markers (colour scaled per gene)")
    dp.make_figure()
    savefig(dp.fig, f"q3_{comp}_marker_dotplot")


def plot_abundance(prop, res, comp):
    cats = [c for c in prop.columns if c not in ("condition", "cohort")]
    ncol = 4
    nrow = int(np.ceil(len(cats) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(4.2 * ncol, 3.6 * nrow), squeeze=False)
    rng = np.random.default_rng(SEED)
    for ax, c in zip(axes.ravel(), cats):
        data = []
        for i, cond in enumerate(CONDITIONS):
            v = prop.loc[prop["condition"] == cond, c].to_numpy()
            data.append(v)
            ax.scatter(i + rng.uniform(-0.18, 0.18, len(v)), v, s=6, alpha=0.6, color=CONDITION_COLORS[cond], lw=0)
        ax.boxplot(data, positions=range(3), widths=0.55, showfliers=False, medianprops={"color": "black"})
        ax.set_xticks(range(3), [f"{x.replace('CD_', '')}\n(n={len(v)})" for x, v in zip(CONDITIONS, data)],
                      fontsize=7)
        ax.set_title(textwrap.fill(c, 38), fontsize=8)
        ax.set_ylabel("fraction of donor's cells", fontsize=8)
        s = res[(res["subcluster"] == c) & (res["cohort"] == "All")].set_index("group_b")
        ax.text(0.02, 0.98, f"H vs Infl: r={s.loc['CD_inflamed', 'rank_biserial']:+.2f}, "
                            f"q={s.loc['CD_inflamed', 'q']:.1g}\nH vs Uninfl: r={s.loc['CD_uninflamed', 'rank_biserial']:+.2f}, "
                            f"q={s.loc['CD_uninflamed', 'q']:.1g}",
                transform=ax.transAxes, va="top", fontsize=6.5, bbox={"facecolor": "white", "alpha": 0.8, "lw": 0})
    for ax in axes.ravel()[len(cats):]:
        ax.axis("off")
    fig.suptitle(f"{comp}: donor-level sub-cluster abundance (donors with >= {MIN_DONOR_CELLS[comp]} cells; "
                 "r = rank-biserial, q = BH across sub-clusters)", fontsize=11)
    fig.tight_layout()
    savefig(fig, f"q3_{comp}_substate_abundance")


def run(comp: str, labels: list[str]) -> pd.DataFrame:
    log(f"{comp}: loading")
    adata = load_compartment(labels)
    n0 = adata.n_obs
    qc = (adata.obs["n_genes_by_counts"] >= MIN_GENES) & (adata.obs["pct_counts_mt"] < MAX_PCT_MT)
    adata = adata[qc.to_numpy()].copy()
    log(f"{comp}: {n0} cells, {n0 - adata.n_obs} removed by QC, {adata.n_obs} kept; nnz={adata.X.nnz:,}")
    cache = DATA / "q3_substates.parquet"
    cached = pd.read_parquet(cache) if cache.exists() and "--recompute" not in sys.argv else None
    if cached is not None and (cached["compartment"] == comp).sum() == adata.n_obs:
        cached = cached.loc[adata.obs_names]
        for r in RESOLUTIONS:
            adata.obs[f"leiden_{r}"] = pd.Categorical(cached[f"leiden_{r}"].astype(str))
        adata.obsm["X_umap"] = cached[["umap1", "umap2"]].to_numpy()
        log(f"{comp}: reused cached embedding and clusters (pass --recompute to rebuild)")
    else:
        adata = embed(adata)
        log(f"{comp}: embedded")

    sweep = []
    for res in RESOLUTIONS:
        k = f"leiden_{res}"
        vc = adata.obs[k].value_counts()
        sweep.append({"compartment": comp, "resolution": res, "n_clusters": len(vc), "smallest_cluster": vc.min(),
                      "largest_cluster": vc.max()})
    savetab(pd.DataFrame(sweep), f"q3_{comp}_resolution_sweep")
    print(pd.DataFrame(sweep).to_string())

    key = f"leiden_{CHOSEN_RES[comp]}"
    names = SUBSTATE_NAMES[comp]
    adata.obs["subcluster_id"] = adata.obs[key].astype(str)
    order = sorted(adata.obs["subcluster_id"].unique(), key=int)
    lab = {c: f"{comp[0].upper()}{c} {names.get(c, '')}".strip() for c in order}
    adata.obs["subcluster"] = pd.Categorical(adata.obs["subcluster_id"].map(lab), categories=[lab[c] for c in order])

    mk = markers(adata, "subcluster", comp)
    savetab(mk, f"q3_{comp}_markers")
    top = mk[mk["rank"] <= 10]
    print(top.groupby("subcluster", observed=True)["gene"].apply(lambda s: ", ".join(s)).to_string())
    log(f"{comp}: markers done")

    comp_tab = pd.crosstab(adata.obs["subcluster"], adata.obs["label"])
    cond_tab = pd.crosstab(adata.obs["subcluster"], adata.obs["condition"])
    desc = comp_tab.join(cond_tab).join(adata.obs.groupby("subcluster", observed=True)
                                        .agg(n_cells=("individual_id", "size"), n_donors=("individual_id", "nunique"),
                                             median_genes=("n_genes_by_counts", "median"),
                                             median_pct_mt=("pct_counts_mt", "median")))
    savetab(desc.reset_index(), f"q3_{comp}_subcluster_composition")
    print(desc.to_string())

    prop, res = donor_abundance(adata, comp)
    savetab(prop.reset_index(), f"q3_{comp}_substate_donor_props")
    savetab(res, f"q3_{comp}_substate_tests")
    print(res[res["cohort"] == "All"][["subcluster", "group_b", "n_a", "n_b", "mean_a", "mean_b", "rank_biserial", "q"]]
          .round(3).to_string())

    plot_umaps(adata, comp, key)
    plot_dotplot(adata, comp)
    plot_abundance(prop, res, comp)
    log(f"{comp}: plots done")

    out = adata.obs[["label", "subcluster", "subcluster_id"] + [f"leiden_{r}" for r in RESOLUTIONS]].copy()
    out["compartment"] = comp
    out["umap1"], out["umap2"] = adata.obsm["X_umap"][:, 0], adata.obsm["X_umap"][:, 1]
    return out, res, mk


def disease_enriched(results) -> pd.DataFrame:
    rows = []
    for comp, (res, mk) in results.items():
        r = res[(res["cohort"] == "All") & (res["group_b"] == "CD_inflamed")].set_index("subcluster")
        rep = res[res["group_b"] == "CD_inflamed"].pivot(index="subcluster", columns="cohort", values="rank_biserial")
        hits = r[(r["q"] < 0.05) & (r["rank_biserial"] > 0)].sort_values("rank_biserial", ascending=False)
        for sc_, row in hits.iterrows():
            top = mk[(mk["subcluster"] == sc_) & (mk["rank"] <= 10)]
            rows.append({"compartment": comp, "subcluster": sc_, "n_healthy": row["n_a"], "n_inflamed": row["n_b"],
                         "mean_frac_healthy": row["mean_a"], "mean_frac_inflamed": row["mean_b"],
                         "rank_biserial": row["rank_biserial"], "q": row["q"],
                         "r_discovery": rep.loc[sc_, "Discovery"], "r_replication": rep.loc[sc_, "Replication"],
                         "top_markers": ", ".join(f"{g} (lfc {l:.1f}, {p:.0%})" for g, l, p in
                                                  zip(top["gene"], top["logfoldchanges"], top["pct_nz_group"]))})
    return pd.DataFrame(rows)


def main():
    sc.settings.verbosity = 1
    results, parts = {}, []
    for comp, labels in [("fibroblast", FIBRO_LABELS), ("myeloid", MYELOID_LABELS)]:
        out, res, mk = run(comp, labels)
        parts.append(out)
        results[comp] = (res, mk)
    enriched = disease_enriched(results)
    savetab(enriched, "q3_disease_enriched_substates")
    print(enriched.drop(columns="top_markers").round(3).to_string())
    out = pd.concat(parts)
    for c in out.columns:
        if isinstance(out[c].dtype, pd.CategoricalDtype):
            out[c] = out[c].astype(str)
    out.index.name = "obs_names"
    out.to_parquet(DATA / "q3_substates.parquet")
    log("saved q3_substates.parquet")


if __name__ == "__main__":
    main()
