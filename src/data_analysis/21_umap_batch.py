import sys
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
from sklearn.metrics import silhouette_samples

from common import CONDITION_COLORS, CONDITIONS, DATA, FOCUS_LABELS, SEED, SUBSET_H5AD, savefig, savetab
from q3_harmony import run_harmony

N_HVG = 2000
N_PCS_STORED = 30
N_PCS_R2 = 20
N_SIL = 10_000
LIGHT_QC_MIN_GENES = 200
LIGHT_QC_MAX_PCT_MT = 25.0
CATEGORICAL = ["label", "condition", "individual_id", "sample_series", "bead_version", "chip_version", "cohort", "sex", "age_binned_10"]
CONTINUOUS = ["log10_total_counts", "pct_counts_mt"]
SIL_COVS = ["label", "individual_id", "condition", "sample_series", "bead_version", "cohort", "sex"]
LABEL_COLORS = dict(zip(FOCUS_LABELS, ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2"]))
LEVEL_COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
T0 = time.time()


def log(msg: str):
    print(f"[{time.time() - T0:6.0f}s | {psutil.Process().memory_info().rss / 1e9:.2f} GB] {msg}", flush=True)


def load_focus() -> ad.AnnData:
    with h5py.File(SUBSET_H5AD, "r") as f:
        obs = ad.io.read_elem(f["obs"])
        var = ad.io.read_elem(f["var"])
        focus_idx = np.flatnonzero(obs["is_focus"].to_numpy())
        X = ad.io.sparse_dataset(f["X"])[focus_idx]
    obs = obs.iloc[focus_idx].copy()
    for c in obs.columns:
        if isinstance(obs[c].dtype, pd.CategoricalDtype):
            obs[c] = obs[c].astype(str)
    obs["label"] = pd.Categorical(obs["label"], categories=FOCUS_LABELS)
    obs["condition"] = pd.Categorical(obs["condition"], categories=CONDITIONS)
    obs["sample_series"] = obs["sanger_sample_id"].str.extract(r"^(\d+STDY|[A-Za-z_]+)")[0]
    obs["log10_total_counts"] = np.log10(obs["total_counts"])
    obs["pass_light_qc"] = (obs["n_genes_by_counts"] >= LIGHT_QC_MIN_GENES) & (obs["pct_counts_mt"] <= LIGHT_QC_MAX_PCT_MT)
    return ad.AnnData(X=X, obs=obs, var=var[["gene_ids", "mt", "ribo", "hb"]])


def select_hvg(adata: ad.AnnData) -> np.ndarray:
    sc.pp.highly_variable_genes(adata, flavor="seurat", n_top_genes=N_HVG, inplace=True)
    # MT/ribosomal/hemoglobin genes track cell quality, not cell identity, so keep them out of the embedding
    disp = adata.var["dispersions_norm"].where(~(adata.var["mt"] | adata.var["ribo"] | adata.var["hb"]))
    return disp.fillna(-np.inf).sort_values(ascending=False).index[:N_HVG].to_numpy()


def eta2(P: np.ndarray, codes: np.ndarray) -> np.ndarray:
    n_groups = codes.max() + 1
    counts = np.bincount(codes, minlength=n_groups)[:, None]
    sums = np.zeros((n_groups, P.shape[1]))
    np.add.at(sums, codes, P)
    means = sums / np.maximum(counts, 1)
    ss_tot = ((P - P.mean(0)) ** 2).sum(0)
    ss_res = ((P - means[codes]) ** 2).sum(0)
    return ss_tot, ss_res


def r2_table(P: np.ndarray, obs: pd.DataFrame, rng) -> pd.DataFrame:
    var = P.var(0)
    label_codes = obs["label"].cat.codes.to_numpy()
    _, ss_label = eta2(P, label_codes)
    rows = []
    for cov in CATEGORICAL + CONTINUOUS:
        if cov in CONTINUOUS:
            x = obs[cov].to_numpy(float)
            Pc = P - P.mean(0)
            r2_pc = (np.corrcoef(np.column_stack([x, P]), rowvar=False)[0, 1:]) ** 2
            xl = x - pd.Series(x).groupby(label_codes).transform("mean").to_numpy()
            Pl = P - pd.DataFrame(P).groupby(label_codes).transform("mean").to_numpy()
            within_pc = (Pl * xl[:, None]).sum(0) ** 2 / ((Pl ** 2).sum(0) * (xl ** 2).sum())
            null_within_pc = np.zeros_like(within_pc)
        else:
            codes = pd.factorize(obs[cov].astype(str))[0]
            ss_tot, ss_res = eta2(P, codes)
            r2_pc = 1 - ss_res / ss_tot
            joint = pd.factorize(pd.Series(label_codes).astype(str) + "|" + pd.Series(codes).astype(str))[0]
            _, ss_joint = eta2(P, joint)
            within_pc = 1 - ss_joint / ss_label
            perm = codes.copy()
            for lab in np.unique(label_codes):
                idx = np.flatnonzero(label_codes == lab)
                perm[idx] = rng.permutation(codes[idx])
            joint_null = pd.factorize(pd.Series(label_codes).astype(str) + "|" + pd.Series(perm).astype(str))[0]
            null_within_pc = 1 - eta2(P, joint_null)[1] / ss_label
        rows.append({
            "covariate": cov,
            "n_levels": np.nan if cov in CONTINUOUS else obs[cov].astype(str).nunique(),
            "r2_var_weighted": float((r2_pc * var).sum() / var.sum()),
            "r2_within_label_var_weighted": float((within_pc * ss_label).sum() / ss_label.sum()) if cov != "label" else np.nan,
            "r2_within_label_null": float((null_within_pc * ss_label).sum() / ss_label.sum()) if cov != "label" else np.nan,
            **{f"r2_PC{i + 1}": v for i, v in enumerate(r2_pc)},
        })
    return pd.DataFrame(rows)


def silhouette_table(P: np.ndarray, obs: pd.DataFrame, sample: np.ndarray) -> pd.DataFrame:
    Ps, os_ = P[sample], obs.iloc[sample]
    rows = []
    for cov in SIL_COVS:
        y = os_[cov].astype(str).to_numpy()
        glob = float(silhouette_samples(Ps, y).mean())
        within, w = [], []
        if cov != "label":
            for lab in FOCUS_LABELS:
                m = (os_["label"] == lab).to_numpy()
                if m.sum() >= 50 and len(np.unique(y[m])) > 1:
                    within.append(silhouette_samples(Ps[m], y[m]).mean())
                    w.append(m.sum())
        rows.append({"covariate": cov, "silhouette_global": glob, "silhouette_within_label": float(np.average(within, weights=w)) if within else np.nan})
    return pd.DataFrame(rows)


def knn_table(adata: ad.AnnData, rng) -> pd.DataFrame:
    G = adata.obsp["distances"].tocoo()
    label_codes = adata.obs["label"].cat.codes.to_numpy()
    rows = []
    for cov in ["label", "individual_id", "condition", "sample_series", "bead_version", "cohort", "sex"]:
        codes = pd.factorize(adata.obs[cov].astype(str))[0]
        obs_same = float((codes[G.row] == codes[G.col]).mean())
        perm = rng.permutation(codes) if cov == "label" else codes.copy()
        if cov != "label":
            for lab in np.unique(label_codes):
                idx = np.flatnonzero(label_codes == lab)
                perm[idx] = rng.permutation(codes[idx])
        exp_same = float((perm[G.row] == perm[G.col]).mean())
        rows.append({"covariate": cov, "baseline": "global shuffle" if cov == "label" else "shuffle within label",
                     "knn_same_fraction": obs_same, "knn_same_expected": exp_same, "knn_enrichment": obs_same / exp_same})
    return pd.DataFrame(rows)


def scatter_cat(ax, xy, values, title, colors=None, legend=True, order=None):
    values = pd.Series(np.asarray(values, dtype=str))
    levels = order or values.value_counts().index.tolist()
    if colors is None:
        colors = {lv: LEVEL_COLORS[i % len(LEVEL_COLORS)] for i, lv in enumerate(levels)}
    c = values.map(colors).fillna("#b0b0b0").to_numpy()
    ax.scatter(xy[:, 0], xy[:, 1], c=c, s=0.6, lw=0, rasterized=True)
    if legend:
        for lv in levels:
            ax.scatter([], [], c=colors.get(lv, "#b0b0b0"), s=25, label=f"{lv} ({(values == lv).sum():,})")
        ax.legend(fontsize=7, markerscale=1, loc="upper left", bbox_to_anchor=(1.0, 1.0), frameon=False)
    ax.set_title(title, fontsize=10)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlabel("UMAP1")
    ax.set_ylabel("UMAP2")


def plot_umaps(xy, obs, order, name, suptitle, panels):
    n = len(panels)
    ncol = 3
    nrow = int(np.ceil(n / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(7.2 * ncol, 5.6 * nrow))
    xy, o = xy[order], obs.iloc[order]
    for ax, panel in zip(axes.ravel(), panels):
        col = panel
        if col == "label":
            scatter_cat(ax, xy, o[col], "Cell type (label)", LABEL_COLORS, order=FOCUS_LABELS)
        elif col == "condition":
            scatter_cat(ax, xy, o[col], "Condition", CONDITION_COLORS, order=CONDITIONS)
        elif col == "individual_id":
            codes = pd.factorize(o[col])[0]
            cmap = plt.get_cmap("tab20")
            ax.scatter(xy[:, 0], xy[:, 1], c=cmap(codes % 20), s=0.6, lw=0, rasterized=True)
            ax.set_title(f"Donor (individual_id, {o[col].nunique()} donors; no legend)", fontsize=10)
            ax.set_xticks([]), ax.set_yticks([]), ax.set_xlabel("UMAP1"), ax.set_ylabel("UMAP2")
        elif col in ("log10_total_counts", "pct_counts_mt"):
            vals = o[col].to_numpy()
            sc_ = ax.scatter(xy[:, 0], xy[:, 1], c=vals, cmap="viridis", s=0.6, lw=0, rasterized=True,
                             vmin=np.percentile(vals, 1), vmax=np.percentile(vals, 99))
            fig.colorbar(sc_, ax=ax, label=col, shrink=0.8)
            ax.set_title({"log10_total_counts": "log10 total UMI counts", "pct_counts_mt": "% mitochondrial reads"}[col], fontsize=10)
            ax.set_xticks([]), ax.set_yticks([]), ax.set_xlabel("UMAP1"), ax.set_ylabel("UMAP2")
        elif col == "pass_light_qc":
            scatter_cat(ax, xy, o[col], "Passes light QC (>=200 genes, <=25% mito)", {"True": "#b0b0b0", "False": "#ec4647"}, order=["True", "False"])
        else:
            scatter_cat(ax, xy, o[col], col)
    for ax in axes.ravel()[n:]:
        ax.axis("off")
    fig.suptitle(suptitle, y=1.0, fontsize=13)
    fig.tight_layout()
    savefig(fig, name)


def plot_metrics(r2: pd.DataFrame, sil: pd.DataFrame, knn: pd.DataFrame):
    fig, axes = plt.subplots(1, 4, figsize=(24, 6.5))
    colors = {"PCA": "#257de0", "Harmony (donor)": "#f47230"}
    specs = [
        (r2, "r2_var_weighted", "Variance-weighted R2 of top 20 PCs\n(all variance)", axes[0]),
        (r2[r2["covariate"] != "label"], "r2_within_label_var_weighted", "Variance-weighted R2 of top 20 PCs\nwithin cell type (beyond label)", axes[1]),
        (sil, "silhouette_global", "Silhouette in PC space (10k cells)\n(>0: cells group by this covariate)", axes[2]),
        (knn, "knn_enrichment", "kNN same-group enrichment (15 NN)\nobserved / expected (1 = random)", axes[3]),
    ]
    for df, col, title, ax in specs:
        covs = df[df["embedding"] == "PCA"].sort_values(col)["covariate"].tolist()
        y = np.arange(len(covs))
        for k, (emb, color) in enumerate(colors.items()):
            vals = df[df["embedding"] == emb].set_index("covariate").reindex(covs)[col]
            ax.barh(y + (0.2 if k == 0 else -0.2), vals, height=0.38, color=color, label=emb)
            for yi, v in zip(y, vals):
                ax.text(v, yi + (0.2 if k == 0 else -0.2), f" {v:.2f}" if abs(v) < 10 else f" {v:.0f}", va="center", fontsize=7)
        if col == "r2_within_label_var_weighted":
            null = df[df["embedding"] == "PCA"].set_index("covariate").reindex(covs)["r2_within_label_null"]
            ax.scatter(null, y + 0.2, marker="|", color="black", s=80, zorder=3, label="chance (within-label shuffle)")
        if col == "knn_enrichment":
            ax.axvline(1, color="0.4", lw=0.8)
        else:
            ax.axvline(0, color="0.4", lw=0.8)
        ax.set_yticks(y, covs)
        ax.set_title(title, fontsize=10)
        ax.legend(fontsize=8, loc="lower right")
    axes[0].set_xlabel("R2")
    axes[1].set_xlabel("partial R2")
    axes[2].set_xlabel("mean silhouette width")
    axes[3].set_xlabel("enrichment (observed / expected)")
    fig.suptitle("Batch vs biology in the focus-cell embedding: cell type dominates, donor is the main nuisance factor", y=1.02, fontsize=13)
    fig.tight_layout()
    savefig(fig, "q2_batch_vs_biology_metrics")


def plot_r2_heatmap(r2: pd.DataFrame, var_ratio: np.ndarray):
    import seaborn as sns
    sub = r2[r2["embedding"] == "PCA"].set_index("covariate")[[f"r2_PC{i + 1}" for i in range(N_PCS_R2)]]
    sub.columns = [f"PC{i + 1}\n{100 * v:.1f}%" for i, v in enumerate(var_ratio[:N_PCS_R2])]
    fig, ax = plt.subplots(figsize=(16, 5.5))
    sns.heatmap(sub, cmap="Blues", vmin=0, vmax=1, annot=True, fmt=".2f", annot_kws={"fontsize": 7}, cbar_kws={"label": "R2 (eta squared)"}, ax=ax)
    ax.set_xlabel("Principal component (% of variance explained)")
    ax.set_ylabel("")
    ax.set_title("Fraction of each PC's variance explained by each covariate (focus cells, before integration)")
    savefig(fig, "q2_pc_r2_heatmap")


def main():
    rng = np.random.default_rng(SEED)
    adata = load_focus()
    log(f"loaded {adata.n_obs:,} focus cells x {adata.n_vars:,} genes")
    hvg = select_hvg(adata)
    adata = adata[:, hvg].copy()
    log(f"subset to {len(hvg)} HVGs")
    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata, n_comps=50, random_state=SEED)
    adata.X = None
    log("PCA done")
    sc.pp.neighbors(adata, n_neighbors=15, n_pcs=N_PCS_STORED, random_state=SEED)
    sc.tl.umap(adata, random_state=SEED)
    log("UMAP done")
    adata.obsm["X_pca30"] = adata.obsm["X_pca"][:, :N_PCS_STORED].copy()
    adata.obsm["X_pca_harmony"] = run_harmony(adata.obsm["X_pca30"], adata.obs["individual_id"].astype(str).to_numpy(), random_state=SEED)
    log("Harmony done (fast q3_harmony implementation, donor as batch)")

    obs = adata.obs
    sample = rng.choice(adata.n_obs, size=N_SIL, replace=False)
    r2_parts, sil_parts, knn_parts = [], [], []
    for emb, key in [("PCA", "X_pca"), ("Harmony (donor)", "X_pca_harmony")]:
        P = np.asarray(adata.obsm[key])
        r2_parts.append(r2_table(P[:, :N_PCS_R2], obs, np.random.default_rng(SEED)).assign(embedding=emb))
        sil_parts.append(silhouette_table(P[:, :N_PCS_STORED], obs, sample).assign(embedding=emb))
        if emb == "PCA":
            knn_parts.append(knn_table(adata, np.random.default_rng(SEED)).assign(embedding=emb))
            umap_pca = adata.obsm["X_umap"].copy()
            dist_pca, conn_pca = adata.obsp["distances"].copy(), adata.obsp["connectivities"].copy()
        log(f"metrics done for {emb}")
    sc.pp.neighbors(adata, n_neighbors=15, n_pcs=N_PCS_STORED, use_rep="X_pca_harmony", random_state=SEED, key_added="harmony")
    adata.obsp["distances"] = adata.obsp["harmony_distances"]
    knn_parts.append(knn_table(adata, np.random.default_rng(SEED)).assign(embedding="Harmony (donor)"))
    sc.tl.umap(adata, random_state=SEED, neighbors_key="harmony")
    umap_harmony = adata.obsm["X_umap"].copy()
    adata.obsm["X_umap"] = umap_pca
    log("Harmony UMAP done")

    r2 = pd.concat(r2_parts, ignore_index=True)
    sil = pd.concat(sil_parts, ignore_index=True)
    knn = pd.concat(knn_parts, ignore_index=True)
    savetab(r2, "q2_pc_r2_by_covariate")
    savetab(sil, "q2_silhouette")
    savetab(knn, "q2_knn_mixing")
    var_ratio = adata.uns["pca"]["variance_ratio"]
    savetab(pd.DataFrame({"PC": np.arange(1, 51), "variance_ratio": var_ratio}), "q2_pca_variance_ratio")

    keep_cols = ["individual_id", "condition", "label", "cohort", "sex", "age_binned_10", "sample_series", "bead_version", "chip_version",
                 "atlas", "total_counts", "n_genes_by_counts", "pct_counts_mt", "pct_counts_ribo", "pass_light_qc"]
    df = obs[keep_cols].copy()
    df["label"] = df["label"].astype(str)
    df["condition"] = df["condition"].astype(str)
    df.insert(0, "obs_name", obs.index.to_numpy())
    df["UMAP1"], df["UMAP2"] = umap_pca[:, 0], umap_pca[:, 1]
    df["UMAP1_harmony"], df["UMAP2_harmony"] = umap_harmony[:, 0], umap_harmony[:, 1]
    for i in range(N_PCS_STORED):
        df[f"PC{i + 1}"] = adata.obsm["X_pca"][:, i].astype(np.float32)
    for i in range(N_PCS_STORED):
        df[f"hPC{i + 1}"] = np.asarray(adata.obsm["X_pca_harmony"])[:, i].astype(np.float32)
    df.to_parquet(DATA / "umap_focus.parquet", index=False)
    savetab(pd.DataFrame({"hvg": hvg}), "q2_hvg_genes")
    log("parquet written")

    order = rng.permutation(adata.n_obs)
    panels = ["label", "condition", "individual_id", "sample_series", "bead_version", "chip_version", "cohort", "sex",
              "log10_total_counts", "pct_counts_mt", "pass_light_qc"]
    plot_umaps(umap_pca, obs, order, "q2_umap_by_covariate",
               f"UMAP of {adata.n_obs:,} focus cells (2,000 HVGs, 30 PCs, no integration, all cells incl. light-QC failures)", panels)
    plot_umaps(umap_harmony, obs, order, "q2_umap_harmony_by_covariate",
               "Same cells after Harmony integration on donor (for clustering only; it also removes donor-level condition signal)",
               ["label", "condition", "individual_id", "sample_series", "bead_version", "pass_light_qc"])
    plot_metrics(r2, sil, knn)
    plot_r2_heatmap(r2, var_ratio)
    log("figures done")

    pd.set_option("display.width", 220)
    print(r2[["embedding", "covariate", "n_levels", "r2_var_weighted", "r2_within_label_var_weighted", "r2_within_label_null", "r2_PC1", "r2_PC2", "r2_PC3"]].round(4).to_string())
    print(sil.round(4).to_string())
    print(knn.round(4).to_string())
    print("variance ratio top 10:", np.round(var_ratio[:10], 4))


if __name__ == "__main__":
    main()
