"""
Build fine-tuning data so the foundation model learns "healthy vs inflamed" WITHIN each cell type.

Label column `state_label` (4 classes):
  fibroblast_Healthy, fibroblast_Inflamed, macrophage_Healthy, macrophage_Inflamed

- Cells come from the full atlas, EXCLUDING every cell used in the knockout screens (no leakage).
- Validation = cells from ~20% of donors held out entirely (tests generalisation to new people).

Output: results/composite/ft_train.h5ad, ft_val.h5ad
"""
import os
import numpy as np
import pandas as pd
import anndata as ad

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
# paths: repo-relative by default; override with BIOHACK_ATLAS / BIOHACK_OUT
ATLAS = os.environ.get("BIOHACK_ATLAS", os.path.join(REPO, "IBDverse_TI_atlas_300k_cells.h5ad"))
OUT = os.environ.get("BIOHACK_OUT", os.path.join(REPO, "results", "composite"))
os.makedirs(OUT, exist_ok=True)
PER_GROUP = {"fibroblast": 1500, "macrophage": 400}   # per (label x condition)
rng = np.random.default_rng(11)

a = ad.read_h5ad(ATLAS, backed="r")
obs = a.obs.copy()
obs["cell_type"] = np.select(
    [obs.label == "Fibroblasts", obs.label.astype(str).str.startswith("Macrophages")],
    ["fibroblast", "macrophage"], "other")
obs = obs[(obs.cell_type != "other") & obs.condition.isin(["Healthy", "CD_inflamed"])]

# exclude every cell in the knockout screens
screen = ad.read_h5ad(os.path.join(OUT, "ibd_ko_screen.h5ad"), backed="r")
used = set(screen.obs.source_cell.astype(str))
obs = obs[~obs.index.isin(used)]

# hold out ~20% of donors for validation
donors = obs.individual_id.astype(str).unique()
val_donors = set(rng.choice(donors, int(0.2 * len(donors)), replace=False))
obs["split"] = np.where(obs.individual_id.astype(str).isin(val_donors), "val", "train")

pick = []
for (ct, lab, cond, split), g in obs.groupby(["cell_type", "label", "condition", "split"], observed=True):
    n = PER_GROUP[ct] if split == "train" else PER_GROUP[ct] // 4
    pick.extend(rng.choice(g.index, min(n, len(g)), replace=False))
sel = obs.loc[pick]
idx = np.sort(a.obs_names.get_indexer(sel.index))

for split in ["train", "val"]:
    ii = idx[obs.loc[a.obs_names[idx], "split"].to_numpy() == split]
    d = a[ii].to_memory()
    ct = obs.loc[d.obs_names, "cell_type"]
    state = np.where(d.obs.condition == "Healthy", "Healthy", "Inflamed")
    d.obs["cell_type"] = ct.to_numpy()
    d.obs["state_label"] = [f"{c}_{s}" for c, s in zip(ct, state)]
    for c in d.obs.columns:
        d.obs[c] = d.obs[c].astype(str)
    path = os.path.join(OUT, f"ft_{split}.h5ad")
    d.write_h5ad(path, compression="gzip")
    print(f"{split}: {d.n_obs} cells, {d.obs.individual_id.nunique()} donors, "
          f"{os.path.getsize(path)} bytes")
    print(d.obs.state_label.value_counts().to_string())
