"""
Score the in-silico knockout screen from foundation-model embeddings.

Usage:
  python scripts/composite/fm_embed_score.py [screen=1|2] geneformer=results/composite/emb_gf.<ext> [scgpt=results/composite/emb_scgpt.<ext>]
  Each screen is scored against its own nulls and saved as fm_report_s<N>.csv; fm_scores.csv
  combines every screen scored so far (positive controls appear in both screens -> averaged).
  (embedding file may be .h5ad (obsm/X), .npy, .csv or .parquet)

For each model and cell type (cosine distance in the model's own space):
  H        = centroid of 'reference' (healthy) cells
  shift_i  = (d(control_i, H) - d(KO_i, H)) / d(control_i, H)   >0 = moved toward healthy
  gene     = mean shift over control cells that actually express the gene
  margin   = gene shift - mean null shift;  z = margin / sd(null shifts)
  identity = fraction of KO cells still nearest their own cell-type centroid
Outputs: results/composite/fm_report.csv (per gene x cell type x model) and
         results/composite/fm_scores.csv (gene, fm_score) for bio_hack.py
"""
import os
import sys
import numpy as np
import pandas as pd
import anndata as ad

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
# paths: repo-relative by default; override with BIOHACK_ATLAS / BIOHACK_OUT
OUT = os.environ.get("BIOHACK_OUT", os.path.join(REPO, "results", "composite"))
os.makedirs(OUT, exist_ok=True)
args = dict(a.split("=", 1) for a in sys.argv[1:])
SCREEN = args.pop("screen", "1")          # screen=1 (default) or screen=2
sfx = "" if SCREEN == "1" else SCREEN
screen = ad.read_h5ad(os.path.join(OUT, f"ibd_ko_screen{sfx}.h5ad"), backed="r")
obs = screen.obs[["cell_type", "perturbation", "source_cell", "condition"]].astype(str).copy()
manifest = pd.read_csv(os.path.join(OUT, f"ko_manifest{sfx}.csv"), keep_default_na=False)


def load_embedding(path):
    ext = os.path.splitext(path)[1].lower()
    ids = None
    if ext == ".h5ad":
        e = ad.read_h5ad(path)
        key = next((k for k in e.obsm.keys() if "emb" in k.lower()), None)
        M = np.asarray(e.obsm[key] if key else e.X.toarray() if hasattr(e.X, "toarray") else e.X)
        ids = e.obs_names
    elif ext == ".npy":
        M = np.load(path)
    elif ext in (".csv", ".parquet"):
        df = pd.read_parquet(path) if ext == ".parquet" else pd.read_csv(path, index_col=0)
        M, ids = df.select_dtypes("number").to_numpy(), df.index
    else:
        raise SystemExit(f"Unknown embedding format: {path}")
    if ids is not None and pd.Index(ids).isin(obs.index).mean() > 0.99:
        E = pd.DataFrame(M, index=ids).reindex(obs.index)
        print(f"  joined on cell ids ({M.shape[1]} dims)")
    else:
        if M.shape[0] != len(obs):
            raise SystemExit(f"Row count {M.shape[0]} != {len(obs)} cells; cannot align")
        E = pd.DataFrame(M, index=obs.index)
        print(f"  no cell ids -> ASSUMING rows follow the uploaded file order ({M.shape[1]} dims)")
    return E


def cosdist(A, b):
    A = A / np.linalg.norm(A, axis=1, keepdims=True)
    b = b / np.linalg.norm(b)
    return 1 - A @ b


def score_model(name, E):
    rows = []
    cents = {ct: E[(obs.cell_type == ct) & obs.perturbation.isin(["reference", "control"])].mean().to_numpy()
             for ct in obs.cell_type.unique()}
    cent_mat = np.stack(list(cents.values()))
    cent_names = list(cents.keys())

    for ct in obs.cell_type.unique():
        m = obs.cell_type == ct
        ref = E[m & (obs.perturbation == "reference")].to_numpy()
        ctl_obs = obs[m & (obs.perturbation == "control")]
        ctl = E.loc[ctl_obs.index].to_numpy()
        H = ref.mean(0)
        I = E[m & (obs.perturbation == "control")].mean().to_numpy()
        d_ctl = cosdist(ctl, H)
        # sanity: can the model tell healthy from inflamed? (nearest-centroid accuracy)
        acc = np.mean(np.r_[cosdist(ref, H) < cosdist(ref, I), cosdist(ctl, I) < cosdist(ctl, H)])
        print(f"  [{name}] {ct}: healthy-vs-inflamed nearest-centroid accuracy = {acc:.2f}")

        # control cells' raw counts, to know who expresses each gene
        ctl_X = screen[ctl_obs.index].to_memory().X
        src = ctl_obs.source_cell.to_numpy()
        for p in manifest[manifest.cell_type == ct].itertuples():
            ko_obs = obs[m & (obs.perturbation == p.perturbation)]
            ko = E.loc[ko_obs.index].to_numpy()
            # align KO cells to their control cell
            order = pd.Index(ko_obs.source_cell).get_indexer(src)
            ko = ko[order]
            j = screen.var_names.get_loc(p.gene)
            expr = np.asarray(ctl_X[:, j].toarray()).ravel() > 0
            if expr.sum() == 0:
                continue
            shift = (d_ctl - cosdist(ko, H)) / d_ctl
            sims = (ko / np.linalg.norm(ko, axis=1, keepdims=True)) @ \
                   (cent_mat / np.linalg.norm(cent_mat, axis=1, keepdims=True)).T
            identity = np.mean(np.array(cent_names)[sims.argmax(1)][expr] == ct)
            rows.append(dict(model=name, cell_type=ct, perturbation=p.perturbation, gene=p.gene,
                             role=p.role, n_expr=int(expr.sum()), shift=shift[expr].mean(),
                             identity=identity, separation_acc=acc))
    df = pd.DataFrame(rows)
    out = []
    for ct, g in df.groupby("cell_type"):
        null = g[g.role == "null"]["shift"]
        g = g.assign(margin=g["shift"] - null.mean(), z=(g["shift"] - null.mean()) / (null.std() + 1e-12))
        out.append(g)
    return pd.concat(out)


if not args:
    raise SystemExit(__doc__)
rep = []
for name, path in args.items():
    print(f"Loading {name}: {path}")
    rep.append(score_model(name, load_embedding(path)))
rep = pd.concat(rep).assign(screen=SCREEN)
rep.to_csv(os.path.join(OUT, f"fm_report_s{SCREEN}.csv"), index=False)

# combine ALL screens scored so far (each z is already relative to its own screen's nulls)
import glob
rep = pd.concat([pd.read_csv(f, keep_default_na=False) for f in sorted(glob.glob(os.path.join(OUT, "fm_report_s*.csv")))])
print(f"\nCombining screens: {sorted(rep.screen.astype(str).unique())}")
# combine across models: mean z, count models where gene beats null (z > 1.64)
genes = rep[rep.role != "null"]
agg = genes.groupby(["gene", "cell_type"]).agg(
    mean_z=("z", "mean"), models_agree=("z", lambda s: int((s > 1.64).sum())),
    n_models=("model", "nunique"), mean_shift=("shift", "mean"), identity=("identity", "min"),
    role=("role", "first")).reset_index()
agg["identity_ok"] = agg.identity >= 0.9
for ct, g in agg.groupby("cell_type"):
    print(f"\n=== {ct} ===")
    print(g[g.role == "positive_control"][["gene", "mean_z", "models_agree"]].round(2).to_string(index=False))
    print(g.sort_values("mean_z", ascending=False).head(15)
          [["gene", "role", "mean_shift", "mean_z", "models_agree", "identity_ok"]].round(3).to_string(index=False))

best = agg[agg.identity_ok].groupby("gene").mean_z.max().rename("fm_score")
best.reset_index().to_csv(os.path.join(OUT, "fm_scores.csv"), index=False)
print(f"\nWrote fm_report.csv and fm_scores.csv ({len(best)} genes). Re-run bio_hack.py to merge.")
