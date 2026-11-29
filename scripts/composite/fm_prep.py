"""
Prepare inputs for the foundation-model (Helical MCP) in-silico knockout step.

Outputs (in results/composite/):
  fm_cells_small.h5ad   inflamed + healthy fibroblasts & macrophages, <=150 cells per label x condition
  fm_genes.csv          gene, ensembl_id, cell_type, role (candidate / random_control / positive_control),
                        frac_expressing (in inflamed cells of that type)

Run: python scripts/composite/fm_prep.py
"""
import os
import numpy as np
import pandas as pd
import anndata as ad
from scipy import sparse

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
# paths: repo-relative by default; override with BIOHACK_ATLAS / BIOHACK_OUT
OUT = os.environ.get("BIOHACK_OUT", os.path.join(REPO, "results", "composite"))
os.makedirs(OUT, exist_ok=True)
N_CANDIDATES = 200
N_RANDOM = 30
MIN_FRAC = 0.10        # gene must be expressed in >=10% of inflamed cells of that type
CELLS_PER_GROUP = 150
POSITIVE = ["TNF", "JAK1", "OSMR", "IL23A", "IL1B", "TNFSF15"]
rng = np.random.default_rng(1)

a = ad.read_h5ad(os.path.join(OUT, "focus_subset_for_fm.h5ad"))
a.obs["cell_type"] = np.select(
    [a.obs.label == "Fibroblasts", a.obs.label.str.startswith("Macrophages"), a.obs.label.str.startswith("Monocytes")],
    ["fibroblast", "macrophage", "monocyte"], "other")

# --- smaller cell file: fibroblasts + macrophages, healthy and inflamed only
keep = a.obs.cell_type.isin(["fibroblast", "macrophage"]) & a.obs.condition.isin(["Healthy", "CD_inflamed"])
sub = a[keep]
idx = []
for _, g in sub.obs.groupby(["label", "condition"], observed=True):
    idx.extend(rng.choice(np.flatnonzero(sub.obs_names.isin(g.index)), min(len(g), CELLS_PER_GROUP), replace=False))
small = sub[np.sort(idx)].copy()
small.X = sparse.csr_matrix(small.X)
small.write_h5ad(os.path.join(OUT, "fm_cells_small.h5ad"), compression="gzip")
print("fm_cells_small.h5ad:", small.n_obs, "cells")
print(pd.crosstab(small.obs.cell_type, small.obs.condition))

# --- fraction of inflamed cells expressing each gene, per cell type
frac = {}
for ct in ["fibroblast", "macrophage"]:
    X = a[(a.obs.cell_type == ct) & (a.obs.condition == "CD_inflamed")].X
    frac[ct] = pd.Series(np.asarray((X > 0).mean(0)).ravel(), index=a.var_names)

scores = pd.read_csv(os.path.join(OUT, "all_scores.csv"), index_col=0)
ens = a.var["gene_ids"]
rows = []
for ct in ["fibroblast", "macrophage"]:
    f = frac[ct]
    cand = [g for g in scores.index if f.get(g, 0) >= MIN_FRAC][:N_CANDIDATES]
    for g in cand:
        rows.append((g, ct, "positive_control" if g in POSITIVE else "candidate"))
    for g in POSITIVE:
        if g not in cand and f.get(g, 0) > 0:
            rows.append((g, ct, "positive_control"))
    # random controls: well-expressed, not junk, not candidates
    pool = scores[~scores.index.isin(cand)].index  # scored genes already exclude junk
    allok = [g for g in f.index[f >= 0.2] if g in set(pool) or g not in scores.index]
    allok = [g for g in allok if not g.startswith(("RPL", "RPS", "MT-", "MRP"))]
    for g in rng.choice(allok, N_RANDOM, replace=False):
        rows.append((g, ct, "random_control"))

genes = pd.DataFrame(rows, columns=["gene", "cell_type", "role"]).drop_duplicates(["gene", "cell_type"])
genes["ensembl_id"] = ens.reindex(genes.gene).to_numpy()
genes["frac_expressing"] = [frac[c].get(g, 0) for g, c in zip(genes.gene, genes.cell_type)]
genes.to_csv(os.path.join(OUT, "fm_genes.csv"), index=False)
print("\nfm_genes.csv:")
print(genes.groupby(["cell_type", "role"]).size())
