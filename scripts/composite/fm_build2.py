"""
Screen 2: knock out the NEXT ~150 ranked candidates per cell type (not in screen 1),
re-using screen 1's exact reference + control cells, positive controls and nulls,
so z-scores are comparable across screens.

Output: results/composite/ibd_ko_screen2.h5ad and ko_manifest2.csv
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
N_NEW = 150
MIN_FRAC = 0.10

s1 = ad.read_h5ad(os.path.join(OUT, "ibd_ko_screen.h5ad"))
m1 = pd.read_csv(os.path.join(OUT, "ko_manifest.csv"), keep_default_na=False)
scores = pd.read_csv(os.path.join(OUT, "all_scores.csv"), index_col=0)

blocks, manifest = [], []
for ct in ["fibroblast", "macrophage"]:
    m = s1.obs.cell_type == ct
    ref = s1[m & (s1.obs.perturbation == "reference")].copy()
    ctl = s1[m & (s1.obs.perturbation == "control")].copy()
    ctl_X = sparse.csr_matrix(ctl.X)
    det = pd.Series(np.asarray((ctl_X > 0).mean(0)).ravel(), index=s1.var_names)

    done = set(m1[m1.cell_type == ct].gene)
    new = [g for g in scores.index if g not in done and g in det.index and det[g] >= MIN_FRAC][:N_NEW]
    keep = m1[(m1.cell_type == ct) & m1.role.isin(["positive_control", "null"])]

    blocks += [ref, ctl]
    todo = [(g, "candidate", g) for g in new] + [(r.gene, r.role, r.perturbation) for r in keep.itertuples()]
    src = ctl.obs.source_cell.to_numpy()
    for gene, role, label in todo:
        j = s1.var_names.get_loc(gene)
        X = ctl_X.tolil(copy=True)
        X[:, j] = 0
        b = ctl.copy()
        b.X = sparse.csr_matrix(X, dtype=np.float32)
        b.obs["perturbation"] = label
        b.obs_names = [f"{s}__{ct}__{label}" for s in src]
        blocks.append(b)
        manifest.append((ct, label, gene, role, det[gene]))
    print(f"{ct}: {len(new)} new candidates (ranks ~{scores.index.get_loc(new[0])+1}-"
          f"{scores.index.get_loc(new[-1])+1}), {len(keep)} shared controls; "
          f"median detection new {det.reindex(new).median():.2f}")

combo = ad.concat(blocks, merge="same")
combo.var = s1.var.copy()
combo.X = sparse.csr_matrix(combo.X, dtype=np.float32)
for c in combo.obs.columns:
    combo.obs[c] = combo.obs[c].astype(str)
assert combo.obs_names.is_unique
combo.write_h5ad(os.path.join(OUT, "ibd_ko_screen2.h5ad"), compression="gzip")
pd.DataFrame(manifest, columns=["cell_type", "perturbation", "gene", "role", "frac_expressing_ctrl"]) \
  .to_csv(os.path.join(OUT, "ko_manifest2.csv"), index=False)
print("cells:", combo.n_obs, " size bytes:", os.path.getsize(os.path.join(OUT, "ibd_ko_screen2.h5ad")))
