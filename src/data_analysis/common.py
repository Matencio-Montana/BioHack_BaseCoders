from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parents[2]
RAW_H5AD = ROOT / "IBDverse_TI_atlas_300k_cells.h5ad"
OUT = ROOT / "out" / "DataAnalysis"
DATA = OUT / "data"
FIG = OUT / "figures"
TAB = OUT / "tables"
SUBSET_H5AD = DATA / "focus_subset.h5ad"
for d in (DATA, FIG, TAB):
    d.mkdir(parents=True, exist_ok=True)

SEED = 0

FIBRO_LABELS = ["Fibroblasts"]
MYELOID_LABELS = [
    "Macrophages CD163-lo",
    "Macrophages CD163-hi",
    "Macrophages ITGA4+",
    "Macrophages CCL3/4+ CXCL9/10+",
    "Monocytes S100A8/9+",
    "Monocytes SOD2+",
]
FOCUS_LABELS = FIBRO_LABELS + MYELOID_LABELS

CONDITIONS = ["Healthy", "CD_uninflamed", "CD_inflamed"]
CONDITION_COLORS = {"Healthy": "#4C9F70", "CD_uninflamed": "#E3A33B", "CD_inflamed": "#C8463D"}

BATCH_COLS = ["bead_version", "bead_lot", "chip_version", "chip_lot", "enzyme_lot_BLP", "gem_lot"]
DONOR_COLS = ["individual_id", "condition", "disease_status", "sex", "age_binned_10", "cohort", "atlas"] + BATCH_COLS

plt.rcParams.update(
    {
        "figure.dpi": 100,
        "savefig.dpi": 150,
        "savefig.bbox": "tight",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "font.size": 10,
    }
)


def savefig(fig, name: str) -> Path:
    path = FIG / f"{name}.png"
    fig.savefig(path)
    plt.close(fig)
    return path


def savetab(df: pd.DataFrame, name: str, index: bool = False) -> Path:
    path = TAB / f"{name}.csv"
    df.to_csv(path, index=index)
    return path


def load_subset(backed: bool = False):
    import anndata as ad

    return ad.read_h5ad(SUBSET_H5AD, backed="r" if backed else None)


def donor_table(obs: pd.DataFrame) -> pd.DataFrame:
    cols = [c for c in DONOR_COLS if c in obs.columns]
    donors = obs[cols].drop_duplicates("individual_id").set_index("individual_id")
    donors["condition"] = pd.Categorical(donors["condition"], categories=CONDITIONS, ordered=True)
    return donors


def group_means(adata, genes, groupby, layer=None, min_cells: int = 1) -> tuple[pd.DataFrame, pd.DataFrame, pd.Series]:
    """Mean expression and fraction of expressing cells per group, via one sparse matmul."""
    keys = adata.obs[groupby].astype(str).agg("||".join, axis=1) if isinstance(groupby, list) else adata.obs[groupby].astype(str)
    codes, uniques = pd.factorize(keys)
    n_groups = len(uniques)
    indicator = sp.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))), shape=(n_groups, len(codes)))
    gene_idx = adata.var_names.get_indexer(genes)
    if (gene_idx < 0).any():
        missing = [g for g, i in zip(genes, gene_idx) if i < 0]
        raise KeyError(f"genes not found: {missing}")
    X = adata.layers[layer] if layer else adata.X
    Xg = X[:, gene_idx]
    Xg = sp.csr_matrix(Xg) if not sp.issparse(Xg) else Xg.tocsr()
    n_cells = np.asarray(indicator.sum(axis=1)).ravel()
    sums = np.asarray((indicator @ Xg).todense())
    nonzero = np.asarray((indicator @ (Xg > 0).astype(np.float32)).todense())
    mean = pd.DataFrame(sums / n_cells[:, None], index=uniques, columns=genes)
    frac = pd.DataFrame(nonzero / n_cells[:, None], index=uniques, columns=genes)
    counts = pd.Series(n_cells, index=uniques, name="n_cells")
    keep = counts >= min_cells
    return mean[keep], frac[keep], counts[keep]


def split_group_index(index: pd.Index, names: list[str]) -> pd.DataFrame:
    return pd.DataFrame([s.split("||") for s in index], index=index, columns=names)


def mwu_effect(a, b) -> dict:
    """Mann-Whitney U between two donor-level samples; effect = rank-biserial (b vs a, >0 means b higher)."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    a, b = a[~np.isnan(a)], b[~np.isnan(b)]
    if len(a) < 3 or len(b) < 3:
        return {"n_a": len(a), "n_b": len(b), "U": np.nan, "p": np.nan, "rank_biserial": np.nan}
    u, p = mannwhitneyu(b, a, alternative="two-sided")
    return {"n_a": len(a), "n_b": len(b), "U": u, "p": p, "rank_biserial": 2 * u / (len(a) * len(b)) - 1}


def bh(pvals) -> np.ndarray:
    p = np.asarray(pvals, float)
    out = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    if ok.any():
        out[ok] = multipletests(p[ok], method="fdr_bh")[1]
    return out
