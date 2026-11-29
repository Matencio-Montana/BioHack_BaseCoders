from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

FOCUS = Path("out/DataAnalysis/data/focus_subset.h5ad")
SUBSTATES = Path("out/DataAnalysis/data/q3_substates.parquet")
OUT = Path("out/RankingV2/helical")
DROP_DONORS = {"IBDverse-1-A98723092B1FB1", "IBDverse-1-8D29C5BD7C12C7"}
DONOR = "individual_id"
OBS_KEEP = ["individual_id", "condition", "label", "cohort", "subcluster", "comp"]


def qc_obs() -> pd.DataFrame:
    a = ad.read_h5ad(FOCUS, backed="r")
    obs = a.obs.copy()
    a.file.close()
    obs["row"] = np.arange(len(obs))
    sub = pd.read_parquet(SUBSTATES, columns=["subcluster"])
    obs = obs.join(sub)
    sc = obs["subcluster"].astype(str)
    keep = (
        (obs["n_genes_by_counts"] >= 200)
        & (obs["pct_counts_mt"] <= 25)
        & ~obs[DONOR].isin(DROP_DONORS)
        & ~sc.str.match(r"^\S+ (contam:|lowQ:)")
        & ~sc.str.match(r"^(contam:|lowQ:)")
    )
    obs = obs[keep].copy()
    lab = obs["label"].astype(str)
    obs["comp"] = np.where(lab == "Fibroblasts", "fibro", np.where(lab.str.startswith("Macrophages"), "macro", "other"))
    obs = obs[obs["comp"] != "other"].copy()
    obs["condition"] = obs["condition"].astype(str)
    obs[DONOR] = obs[DONOR].astype(str)
    obs["subcluster"] = obs["subcluster"].astype(str)
    return obs


def cap_per_group(obs: pd.DataFrame, keys, cap: int, seed: int) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    parts = []
    for _, g in obs.groupby(keys, observed=True):
        parts.append(g.iloc[rng.permutation(len(g))[:cap]])
    return pd.concat(parts)


def read_counts(rows: np.ndarray) -> sp.csr_matrix:
    import h5py
    rows = np.asarray(rows)
    order = np.argsort(rows)
    with h5py.File(FOCUS, "r") as f:
        X = ad.io.sparse_dataset(f["layers/counts"])[rows[order]]
    X = sp.csr_matrix(X, dtype=np.float32)
    inv = np.empty_like(order)
    inv[order] = np.arange(len(order))
    return X[inv]


def var_table() -> pd.DataFrame:
    a = ad.read_h5ad(FOCUS, backed="r")
    var = a.var[["gene_ids"]].copy()
    a.file.close()
    var["ensembl_id"] = var["gene_ids"].astype(str)
    return var


def write_counts_h5ad(X, obs: pd.DataFrame, var: pd.DataFrame, path: Path):
    obs = obs.copy()
    for c in obs.columns:
        if obs[c].dtype == object:
            obs[c] = obs[c].astype("category")
    obs["n_counts"] = np.asarray(X.sum(axis=1)).ravel()
    out = ad.AnnData(X=sp.csr_matrix(X, dtype=np.float32), obs=obs, var=var)
    out.write_h5ad(path, compression="gzip")
    return out.n_obs
