"""Fibroblast / macrophage counts per condition and donor structure. Read-only inspection."""
import sys

import pandas as pd
import scanpy as sc

pd.set_option("display.width", 200)

adata = sc.read_h5ad(sys.argv[1], backed="r")
obs = adata.obs
print("uns['source']:", adata.uns["source"])

print("\n=== labels inside Mesenchymal and Myeloid categories ===")
for cat in ["Mesenchymal", "Myeloid"]:
    print(f"\n{cat}:")
    print(obs.loc[obs.category == cat, "label"].value_counts().loc[lambda s: s > 0].to_string())

groups = {
    "Fibroblasts": obs.label == "Fibroblasts",
    "Macrophages (all 4 subtypes)": obs.label.astype(str).str.startswith("Macrophages"),
}

print("\n=== cells per condition ===")
rows = {name: obs.loc[m, "condition"].value_counts() for name, m in groups.items()}
mac = obs.label.astype(str).str.startswith("Macrophages")
for lab in sorted(obs.loc[mac, "label"].astype(str).unique()):
    rows["  " + lab] = obs.loc[obs.label == lab, "condition"].value_counts()
rows["All cells"] = obs.condition.value_counts()
print(pd.DataFrame(rows).T[["Healthy", "CD_uninflamed", "CD_inflamed"]].to_string())

print("\n=== donors per condition (and donors contributing each cell type) ===")
d = obs.groupby("condition", observed=True).individual_id.nunique()
print("donors with any cells:\n", d.to_string())
for name, m in groups.items():
    per = obs.loc[m].groupby(["condition", "individual_id"], observed=True).size()
    summ = per.groupby(level=0).agg(["count", "median", "min", "max"])
    summ.columns = ["n_donors", "median_cells/donor", "min", "max"]
    print(f"\n{name}:\n{summ.to_string()}")

print("\n=== donor / sample structure ===")
print("conditions per donor:", obs.groupby("individual_id", observed=True).condition.nunique().value_counts().to_dict())
print("samples per donor:", obs.groupby("individual_id", observed=True).sanger_sample_id.nunique().value_counts().to_dict())
print("cohort x condition (donors):")
print(obs.drop_duplicates("individual_id").groupby(["cohort", "condition"], observed=True).size().unstack().to_string())

print("\n=== gene with the max count ===")
X = adata.X[:20000]
import numpy as np
mx = np.asarray(X.max(axis=0).todense()).ravel() if hasattr(X, "todense") else X.max(axis=0)
top = np.argsort(mx)[::-1][:5]
print([(adata.var_names[i], float(mx[i])) for i in top])
