"""Inspect the IBDverse atlas: shape, .obs contents, cell counts, and whether .X is raw."""
import sys

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

pd.set_option("display.width", 200)
pd.set_option("display.max_rows", 200)
pd.set_option("display.max_columns", 50)

path = sys.argv[1]
adata = sc.read_h5ad(path, backed="r")

print("=== SHAPE ===")
print(f"cells: {adata.n_obs:,}  genes: {adata.n_vars:,}")

print("\n=== .obs columns ===")
for col in adata.obs.columns:
    s = adata.obs[col]
    n_unique = s.nunique(dropna=False)
    print(f"\n-- {col}  dtype={s.dtype}  n_unique={n_unique}  n_missing={s.isna().sum()}")
    if n_unique <= 60:
        print(s.value_counts(dropna=False).to_string())
    else:
        print("examples:", list(s.dropna().unique()[:8]))

print("\n=== .var ===")
print(adata.var.head())
print("var columns:", list(adata.var.columns))
print("\n=== layers / raw / obsm / uns ===")
print("layers:", list(adata.layers.keys()) if adata.layers is not None else None)
print("raw:", adata.raw is not None)
if adata.raw is not None:
    print("raw shape:", adata.raw.shape)
print("obsm:", list(adata.obsm.keys()))
print("uns:", list(adata.uns.keys()))

print("\n=== .X check (random 2000 cells) ===")
rng = np.random.default_rng(0)
idx = np.sort(rng.choice(adata.n_obs, size=min(2000, adata.n_obs), replace=False))
X = adata.X[idx]
X = X.toarray() if sp.issparse(X) else np.asarray(X)
nz = X[X != 0]
print("dtype:", X.dtype)
print("min/max:", X.min(), X.max())
print("fraction of nonzeros that are integers:", np.mean(np.isclose(nz, np.round(nz))))
print("first nonzero values:", nz[:15])
totals = X.sum(axis=1)
print("per-cell total: min %.1f  median %.1f  max %.1f" % (totals.min(), np.median(totals), totals.max()))
for name in (adata.layers.keys() if adata.layers is not None else []):
    L = adata.layers[name][idx]
    L = L.toarray() if sp.issparse(L) else np.asarray(L)
    lnz = L[L != 0]
    print(f"layer {name}: max={L.max()}  int-frac={np.mean(np.isclose(lnz, np.round(lnz))):.3f}  median total={np.median(L.sum(1)):.1f}")
