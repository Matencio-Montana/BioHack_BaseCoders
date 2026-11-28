import sys
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import FOCUS_LABELS, RAW_H5AD, SEED, SUBSET_H5AD, savetab

REF_CELLS_PER_LABEL = 300

t0 = time.time()
raw = ad.read_h5ad(RAW_H5AD, backed="r")
obs = raw.obs
labels = obs["label"].astype(str)

is_focus = labels.isin(FOCUS_LABELS).to_numpy()
rng = np.random.default_rng(SEED)
ref_idx = []
for lab, idx in pd.Series(np.arange(len(obs)))[~is_focus].groupby(labels[~is_focus].to_numpy()):
    idx = idx.to_numpy()
    ref_idx.append(rng.choice(idx, size=min(REF_CELLS_PER_LABEL, len(idx)), replace=False))
keep = np.sort(np.concatenate([np.flatnonzero(is_focus), *ref_idx]))
print(f"selected {len(keep):,} cells ({is_focus.sum():,} focus) in {time.time() - t0:.0f}s")

adata = raw[keep].to_memory()
raw.file.close()
print(f"loaded into memory in {time.time() - t0:.0f}s: {adata}")

adata.obs["is_focus"] = adata.obs["label"].astype(str).isin(FOCUS_LABELS)
adata.var["mt"] = adata.var_names.str.startswith("MT-")
adata.var["ribo"] = adata.var_names.str.match(r"^RP[SL]\d")
adata.var["hb"] = adata.var_names.str.match(r"^HB[ABDEGMQZ]\d?$")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt", "ribo", "hb"], percent_top=None, log1p=False, inplace=True)

adata.layers["counts"] = adata.X.copy()
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)

expected = {
    "Fibroblasts": 7738,
    "Macrophages CD163-lo": 20343,
    "Macrophages CD163-hi": 11336,
    "Macrophages ITGA4+": 12298,
    "Macrophages CCL3/4+ CXCL9/10+": 2373,
    "Monocytes S100A8/9+": 12496,
    "Monocytes SOD2+": 2421,
}
got = adata.obs["label"].astype(str).value_counts()
check = pd.DataFrame({"expected": pd.Series(expected), "in_subset": got.reindex(list(expected))})
check["match"] = check["expected"] == check["in_subset"]
print(check)
assert check["match"].all(), "focus cell counts do not match README"
assert adata.obs["individual_id"].nunique() == 343

savetab(got.rename_axis("label").reset_index(name="n_cells"), "q0_subset_cells_per_label")
adata.write_h5ad(SUBSET_H5AD)
print(f"wrote {SUBSET_H5AD} ({SUBSET_H5AD.stat().st_size / 1e9:.2f} GB) in {time.time() - t0:.0f}s")
