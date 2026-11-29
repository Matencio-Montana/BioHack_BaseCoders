"""
Build ONE combined .h5ad for the in-silico knockout screen (Helical recipe).

Per cell type (fibroblast, macrophage):
  reference : healthy cells, unedited                    perturbation = "reference"
  control   : inflamed cells, unedited                   perturbation = "control"
  <GENE>    : copy of control cells with GENE set to 0   perturbation = GENE
  null_<G>  : same, for expression-matched random genes  perturbation = "null_<G>"

Edit = knockout (raw count -> 0), chosen because Geneformer reads gene rank, so
partial knockdown may not change its input.

Output: results/composite/ibd_ko_screen.h5ad and ko_manifest.csv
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
N_CTRL = 100
N_REF = {"fibroblast": 150, "macrophage": 200}
N_CAND = 110
N_NULL = 15
rng = np.random.default_rng(7)

a = ad.read_h5ad(os.path.join(OUT, "fm_cells_small.h5ad"))
a.var = a.var.drop(columns=["ensembl_id"], errors="ignore")
genes = pd.read_csv(os.path.join(OUT, "fm_genes.csv"))


def balanced(obs, n):
    """sample n cells balanced across labels"""
    labs = obs.label.unique()
    per = int(np.ceil(n / len(labs)))
    idx = []
    for l in labs:
        ii = obs.index[obs.label == l]
        idx.extend(rng.choice(ii, min(per, len(ii)), replace=False))
    return list(rng.choice(idx, min(n, len(idx)), replace=False))


blocks, manifest = [], []
for ct in ["fibroblast", "macrophage"]:
    obs = a.obs[a.obs.cell_type == ct]
    ref_ids = balanced(obs[obs.condition == "Healthy"], N_REF[ct])
    ctl_ids = balanced(obs[obs.condition == "CD_inflamed"], N_CTRL)
    ref, ctl = a[ref_ids].copy(), a[ctl_ids].copy()
    ctl_X = sparse.csr_matrix(ctl.X)
    det = pd.Series(np.asarray((ctl_X > 0).mean(0)).ravel(), index=a.var_names)

    g = genes[genes.cell_type == ct]
    pos = g[g.role == "positive_control"].gene.tolist()
    cand = g[g.role == "candidate"].gene.tolist()[:N_CAND]
    # nulls matched to candidates' detection rate in these control cells
    target = det.reindex(cand).median()
    pool = g[g.role == "random_control"].gene
    nulls = (det.reindex(pool) - target).abs().sort_values().index[:N_NULL].tolist()

    def add(adata, label, src_names):
        adata.obs["perturbation"] = label
        adata.obs["source_cell"] = src_names
        adata.obs_names = [f"{s}__{ct}__{label}" for s in src_names]
        blocks.append(adata)

    add(ref, "reference", list(ref.obs_names))
    add(ctl.copy(), "control", list(ctl.obs_names))
    for gene, role in [(x, "candidate") for x in cand] + [(x, "positive_control") for x in pos] + \
                      [(x, "null") for x in nulls]:
        if gene not in a.var_names:
            continue
        j = a.var_names.get_loc(gene)
        X = ctl_X.copy().tolil()
        X[:, j] = 0
        b = ctl.copy()
        b.X = sparse.csr_matrix(X, dtype=np.float32)
        label = f"null_{gene}" if role == "null" else gene
        add(b, label, list(ctl.obs_names))
        manifest.append((ct, label, gene, role, det[gene]))
    print(f"{ct}: {len(ref_ids)} reference, {len(ctl_ids)} control, "
          f"{len(cand)} candidates, {len(pos)} positives, {len(nulls)} nulls "
          f"(null detection ~{det.reindex(nulls).median():.2f} vs candidates {target:.2f})")

combo = ad.concat(blocks, merge="same")
combo.var = a.var.copy()
combo.X = sparse.csr_matrix(combo.X, dtype=np.float32)
for c in combo.obs.columns:
    combo.obs[c] = combo.obs[c].astype(str)
combo.write_h5ad(os.path.join(OUT, "ibd_ko_screen.h5ad"), compression="gzip")
pd.DataFrame(manifest, columns=["cell_type", "perturbation", "gene", "role", "frac_expressing_ctrl"]) \
  .to_csv(os.path.join(OUT, "ko_manifest.csv"), index=False)
print("cells:", combo.n_obs, " size MB:", round(os.path.getsize(os.path.join(OUT, "ibd_ko_screen.h5ad")) / 1e6, 1))
