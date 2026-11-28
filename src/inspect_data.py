"""Print the shape and columns of the IBDverse atlas without loading X into RAM."""

import sys
from pathlib import Path

import anndata as ad
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
PATH = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "IBDverse_TI_atlas_300k_cells.h5ad"

pd.set_option("display.width", 200)
pd.set_option("display.max_columns", 30)

adata = ad.read_h5ad(PATH, backed="r")  # metadata in memory, expression matrix stays on disk

print("=" * 80)
print(adata)
print(f"\nShape: {adata.n_obs:,} cells x {adata.n_vars:,} genes")
print(f"X type: {type(adata.X).__name__}, dtype: {adata.X.dtype}")
print(f"layers: {list(adata.layers.keys())}  obsm: {list(adata.obsm.keys())}  uns: {list(adata.uns.keys())}")

def describe(df: pd.DataFrame, name: str) -> None:
    print("\n" + "=" * 80)
    print(f"{name}: {df.shape[0]:,} rows x {df.shape[1]} columns")
    print("=" * 80)
    rows = []
    for col in df.columns:
        s = df[col]
        n_unique = s.nunique(dropna=True)
        examples = ", ".join(map(str, s.dropna().unique()[:4]))
        rows.append((col, str(s.dtype), n_unique, examples[:70]))
    print(pd.DataFrame(rows, columns=["column", "dtype", "n_unique", "examples"]).to_string(index=False))

describe(adata.obs, "obs (one row per cell)")
print("\nFirst 5 cells:")
print(adata.obs.head())

describe(adata.var, "var (one row per gene)")
print("\nFirst 5 genes:")
print(adata.var.head())

print("\n" + "=" * 80)
print("Key counts")
print("=" * 80)
print("\ncondition:\n", adata.obs["condition"].value_counts().to_string())
print("\ncategory (major lineage):\n", adata.obs["category"].value_counts().to_string())
print("\nlabel (fine cell type, top 15):\n", adata.obs["label"].value_counts().head(15).to_string())

focus = adata.obs["label"].astype(str).str.contains("Fibroblasts|Macrophages|Monocytes")
print("\nFocus cell types x condition:")
print(pd.crosstab(adata.obs.loc[focus, "label"].astype(str), adata.obs.loc[focus, "condition"]))

print("\nDonors per condition:")
print(adata.obs.groupby("condition", observed=True)["individual_id"].nunique().to_string())

# Peek at a tiny slice of the expression matrix (raw counts)
print("\nExpression sample (first 5 cells x first 8 genes):")
print(adata[:5, :8].to_memory().to_df())
