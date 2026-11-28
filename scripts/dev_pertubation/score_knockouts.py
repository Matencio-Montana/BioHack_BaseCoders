"""Score a knockout screen from Helical embeddings.

Usage (repo folder, venv active):
    python scripts/score_knockouts.py \
        --ko  results/perturbation/ko_Fibroblasts.h5ad \
        --emb results/perturbation/emb_Fibroblasts_gf-12L-40M-i2048.npy \
        --out results/perturbation/scores_Fibroblasts.csv \
        [--obsm-key KEY] [--min-cells 10]

How it scores (positive = the knockout moves a cell TOWARD the healthy cells):
  1. Healthy-direction axis = mean healthy ("reference") embedding minus mean inflamed
     ("control") embedding, scaled to length 1.
  2. For each knockout, take every edited cell and subtract the embedding of the SAME
     cell before editing. Project that difference onto the axis: this is the shift
     toward healthy (`shift`).
  3. `direction` = how well the movement points toward healthy, whatever its size
     (cosine between the movement and the axis). Big-expression genes move cells more in
     any direction, so this is a useful second opinion on `shift`.
  4. Only cells where the gene was above zero BEFORE the edit are counted (deleting a
     gene that is already zero changes nothing). `n_expr` is how many such cells.
  5. Random expression-matched genes (null_<gene>) show what "no real effect" looks like.
     Each gene gets z-scores (`z_null` for shift, `z_direction`) and an empirical p
     against nulls with a similar n_expr.
  6. Genes with fewer than --min-cells expressing cells are marked low_power and get no
     z-score: the model can't judge them (keep them via DE / literature evidence).
  7. Sanity check printed first: how well the embedding separates healthy from inflamed
     cells on HELD-OUT cells (AUC). Near 0.5 means the screen cannot be trusted.

Expected input: ko_*.h5ad whose obs_names are "<cell>__<perturbation>", with
obs['perturbation'] = reference | control | <gene> | null_<gene>. If the embedding file has
no cell IDs (e.g. a plain .npy), rows are assumed to be in the ko file's cell order.
"""
import argparse

import numpy as np
import pandas as pd

NULL_PREFIX = "null_"
SPECIAL = ("reference", "control")


# ----------------------------------------------------------------- core (no file I/O)
def split_ids(ids):
    pairs = [i.rsplit("__", 1) for i in ids]
    bad = [i for i, p in zip(ids, pairs) if len(p) != 2]
    if bad:
        raise ValueError(f"cell IDs not in '<cell>__<perturbation>' form, e.g. {bad[:3]}")
    return np.array([p[0] for p in pairs]), np.array([p[1] for p in pairs])


def separation_auc(E, ref, ctrl, seed=0, reps=20):
    """AUC for telling healthy from inflamed cells along the axis, on held-out cells."""
    rng = np.random.default_rng(seed)
    r_idx, c_idx = np.flatnonzero(ref), np.flatnonzero(ctrl)
    out = []
    for _ in range(reps):
        r, c = rng.permutation(r_idx), rng.permutation(c_idx)
        rh, ch = len(r) // 2, len(c) // 2
        ax = E[r[:rh]].mean(0) - E[c[:ch]].mean(0)
        ax = ax / np.linalg.norm(ax)
        s_r, s_c = E[r[rh:]] @ ax, E[c[ch:]] @ ax
        out.append((s_r[:, None] > s_c[None, :]).mean() + 0.5 * (s_r[:, None] == s_c[None, :]).mean())
    return float(np.mean(out))


def _z_vs_nulls(res, col, n_bins=3, min_null=10):
    z = np.full(len(res), np.nan)
    p = np.full(len(res), np.nan)
    nulls = res[res["is_null"] & ~res["low_power"] & res[col].notna()]
    if len(nulls) == 0:
        return z, p
    edges = np.quantile(nulls["n_expr"], np.linspace(0, 1, n_bins + 1)[1:-1])
    vals = nulls[col].to_numpy()
    null_bin = np.searchsorted(edges, nulls["n_expr"].to_numpy(), side="right")
    for i, (n_expr, v, low) in enumerate(zip(res["n_expr"], res[col], res["low_power"])):
        if low or np.isnan(v):
            continue
        sel = vals[null_bin == np.searchsorted(edges, n_expr, side="right")]
        if len(sel) < min_null:
            sel = vals
        sd = sel.std(ddof=1)
        if sd > 0:
            z[i] = (v - sel.mean()) / sd
        p[i] = (1 + (sel >= v).sum()) / (1 + len(sel))
    return z, p


def score_core(E, ids, expr, min_cells=10, n_bins=3):
    """E: (n_cells, dim) embeddings aligned to ids.
    expr: DataFrame, index = control cell base IDs, columns = perturbation labels,
          True where the target gene was > 0 in that control cell before editing."""
    E = np.asarray(E, dtype=float)
    ids = list(ids)
    if E.shape[0] != len(ids):
        raise ValueError(f"{E.shape[0]} embeddings but {len(ids)} cell IDs")
    base, pert = split_ids(ids)
    ref, ctrl = pert == "reference", pert == "control"
    if not ref.any() or not ctrl.any():
        raise ValueError("need both 'reference' and 'control' cells")

    axis = E[ref].mean(0) - E[ctrl].mean(0)
    gap = float(np.linalg.norm(axis))
    axis = axis / gap
    ctrl_rows = pd.Series(np.flatnonzero(ctrl), index=base[ctrl])

    rows = []
    for p in pd.unique(pert):
        if p in SPECIAL:
            continue
        idx = np.flatnonzero(pert == p)
        c_idx = ctrl_rows.reindex(base[idx]).to_numpy()
        if np.isnan(c_idx).any():
            raise ValueError(f"{p}: edited cells without a matching control cell")
        c_idx = c_idx.astype(int)
        a, b = E[idx], E[c_idx]
        delta = a - b
        shift = delta @ axis
        dnorm = np.linalg.norm(delta, axis=1)
        with np.errstate(divide="ignore", invalid="ignore"):
            dir_cos = np.where(dnorm > 1e-12, shift / dnorm, np.nan)
            cos = (a * b).sum(1) / (np.linalg.norm(a, axis=1) * np.linalg.norm(b, axis=1))
        m = expr[p].reindex(base[idx])
        if m.isna().any():
            raise ValueError(f"{p}: missing expression flags for some control cells")
        mask = m.to_numpy(dtype=bool)
        n = int(mask.sum())
        d_used = dir_cos[mask]
        rows.append({
            "perturbation": p,
            "is_null": p.startswith(NULL_PREFIX),
            "n_cells": len(idx),
            "n_expr": n,
            "shift": shift[mask].mean() if n else np.nan,
            "shift_frac_of_gap": shift[mask].mean() / gap if n else np.nan,
            "direction": np.nanmean(d_used) if np.isfinite(d_used).any() else np.nan,
            "mean_move_size": dnorm[mask].mean() if n else np.nan,
            "mean_cos_to_unedited": cos[mask].mean() if n else np.nan,
            "shift_all_cells": shift.mean(),
        })
    res = pd.DataFrame(rows)
    res["low_power"] = res["n_expr"] < min_cells

    n_null = int((res["is_null"] & ~res["low_power"]).sum())
    if n_null < 10:
        print(f"WARNING: only {n_null} usable null genes; z-scores will be unreliable")
    res["z_null"], res["p_empirical"] = _z_vs_nulls(res, "shift", n_bins)
    res["z_direction"], _ = _z_vs_nulls(res, "direction", n_bins)
    res.attrs["gap"] = gap
    res.attrs["auc"] = separation_auc(E, ref, ctrl)
    return res


# ----------------------------------------------------------------- file I/O
def load_embeddings(path, ids, obsm_key=None):
    low = path.lower()
    names = None
    if low.endswith(".npy"):
        E = np.load(path)
    elif low.endswith(".npz"):
        z = np.load(path, allow_pickle=False)
        E = z["embeddings"] if "embeddings" in z.files else z[z.files[0]]
    elif low.endswith((".csv", ".tsv", ".txt")):
        df = pd.read_csv(path, sep="," if low.endswith(".csv") else "\t", index_col=0)
        names, E = df.index.astype(str), df.select_dtypes("number").to_numpy()
    elif low.endswith(".parquet"):
        df = pd.read_parquet(path)
        names, E = df.index.astype(str), df.select_dtypes("number").to_numpy()
    elif low.endswith(".h5ad"):
        import anndata as ad
        a = ad.read_h5ad(path)
        names = a.obs_names.astype(str)
        if obsm_key:
            E = a.obsm[obsm_key]
        elif len(a.obsm.keys()):
            key = list(a.obsm.keys())[0]
            print(f"using obsm['{key}'] (override with --obsm-key)")
            E = a.obsm[key]
        else:
            E = a.X.toarray() if hasattr(a.X, "toarray") else a.X
    else:
        raise SystemExit(f"Don't know how to read {path}. Tell me the file type and I'll add it.")
    E = np.asarray(E, dtype=float)
    if names is not None and len(set(names) & set(ids)) >= 0.9 * len(ids):
        out = pd.DataFrame(E, index=names).reindex(ids)
        if out.isna().any().any():
            raise SystemExit("Embedding file is missing some cell IDs from the ko file")
        return out.to_numpy()
    if E.shape[0] != len(ids):
        raise SystemExit(f"Embedding has {E.shape[0]} rows but the ko file has {len(ids)} cells, "
                         "and row names don't match the cell IDs")
    print("NOTE: embedding file has no cell IDs; assuming rows are in the ko file's cell order")
    return E


def main():
    import anndata as ad
    import scipy.sparse as sp

    ap = argparse.ArgumentParser()
    ap.add_argument("--ko", required=True)
    ap.add_argument("--emb", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--obsm-key", default=None)
    ap.add_argument("--min-cells", type=int, default=10)
    args = ap.parse_args()

    ko = ad.read_h5ad(args.ko, backed="r")
    ids = [str(i) for i in ko.obs_names]
    pert = ko.obs["perturbation"].astype(str).to_numpy()
    ctrl = ko[np.flatnonzero(pert == "control")].to_memory()
    var_pos = {g: i for i, g in enumerate(ctrl.var_names)}
    labels = [p for p in pd.unique(pert) if p not in SPECIAL]
    cols = []
    for p in labels:
        g = p[len(NULL_PREFIX):] if p.startswith(NULL_PREFIX) else p
        if g not in var_pos:
            raise SystemExit(f"{p}: gene '{g}' not found in .var names")
        cols.append(var_pos[g])
    X = ctrl.X[:, cols]
    X = X.toarray() if sp.issparse(X) else np.asarray(X)
    expr = pd.DataFrame(X > 0, index=[i.rsplit("__", 1)[0] for i in ctrl.obs_names], columns=labels)

    E = load_embeddings(args.emb, ids, args.obsm_key)
    res = score_core(E, ids, expr, args.min_cells)

    print(f"\nSEPARATION CHECK (held-out AUC, healthy vs inflamed along the axis): {res.attrs['auc']:.3f}")
    if res.attrs["auc"] < 0.65:
        print("  WARNING: the embedding barely separates healthy from inflamed cells here. "
              "Knockout scores for this screen are not trustworthy.")
    genes = res[~res["is_null"]].sort_values("z_null", ascending=False)
    genes.insert(0, "rank", np.arange(1, len(genes) + 1))
    genes.to_csv(args.out, index=False)
    nul = res[res["is_null"] & ~res["low_power"]]
    print(f"Wrote {args.out}: {len(genes)} genes ({int(genes['low_power'].sum())} low power)")
    print(f"gap between healthy and inflamed centroids: {res.attrs['gap']:.4f}")
    print(f"calibration: {(nul['z_null'] > 2).mean():.1%} of null genes have z > 2 (expect roughly 2-5%)")
    print(f"real genes with z > 2: {int((genes['z_null'] > 2).sum())}   "
          f"with z > 2 on direction too: {int(((genes['z_null'] > 2) & (genes['z_direction'] > 2)).sum())}")
    print(genes.head(20)[["rank", "perturbation", "n_expr", "shift_frac_of_gap", "z_null",
                          "z_direction", "p_empirical"]].to_string(index=False))


if __name__ == "__main__":
    main()
