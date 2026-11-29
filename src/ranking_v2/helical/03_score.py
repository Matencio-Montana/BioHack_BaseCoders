"""Usage: python src/ranking_v2/helical/03_score.py <model_tag>=<embedding file> [...]
The first model given is the primary one written to ko_scores.csv / ko_scores_best.csv."""
import sys

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, "src/ranking_v2/helical")
from common import DONOR, OUT

POS_CONTROLS = {"TNF", "JAK1", "OSMR", "IL23A", "IL1B", "TNFSF15"}
SPECIAL = {"reference", "control", "eval"}
MIN_CELLS = 10
ARTIFACT_GENES = {"B2M", "FTH1", "SAT1", "ACTB", "FTL", "TMSB4X", "S100A11"}
ARTIFACT_MIN_EXPR_FRAC = 0.85
# The original absolute move threshold (0.4) was tuned on zero-shot embeddings; a fine-tuned
# space has another scale, so the threshold is relative to the null knockouts' moves.
ARTIFACT_MOVE_VS_NULL = 3.0


def load_embeddings(path, ids):
    low = path.lower()
    names = None
    if low.endswith(".npy"):
        E = np.load(path)
    elif low.endswith(".npz"):
        z = np.load(path, allow_pickle=True)
        E = z["embeddings"] if "embeddings" in z.files else z[z.files[0]]
    elif low.endswith((".csv", ".tsv")):
        df = pd.read_csv(path, sep="," if low.endswith(".csv") else "\t", index_col=0)
        names, E = df.index.astype(str), df.select_dtypes("number").to_numpy()
    elif low.endswith(".parquet"):
        df = pd.read_parquet(path)
        names, E = df.index.astype(str), df.select_dtypes("number").to_numpy()
    elif low.endswith(".h5ad"):
        a = ad.read_h5ad(path)
        names = a.obs_names.astype(str)
        E = a.obsm[list(a.obsm.keys())[0]] if len(a.obsm.keys()) else (a.X.toarray() if sp.issparse(a.X) else a.X)
    else:
        raise SystemExit(f"unknown embedding format: {path}")
    E = np.asarray(E, dtype=float)
    if names is not None and len(set(names) & set(ids)) >= 0.9 * len(ids):
        return pd.DataFrame(E, index=names).reindex(ids).to_numpy()
    if E.shape[0] != len(ids):
        raise SystemExit(f"{path}: {E.shape[0]} rows vs {len(ids)} cells and no matching ids")
    print(f"NOTE {path}: no cell ids, assuming rows follow screen_input.h5ad order")
    return E


def unit(E):
    return E / np.linalg.norm(E, axis=1, keepdims=True)


def donor_centroid(E, donors):
    df = pd.DataFrame(E).groupby(np.asarray(donors)).mean()
    return df.mean(axis=0).to_numpy()


def cosd(a, b):
    return 1 - float(a @ b / (np.linalg.norm(a) * np.linalg.norm(b)))


def auc(pos, neg):
    pos, neg = np.asarray(pos), np.asarray(neg)
    return float((pos[:, None] > neg[None, :]).mean() + 0.5 * (pos[:, None] == neg[None, :]).mean())


def evaluate(model, E, obs):
    rows = []
    U_all = unit(E)
    for comp in ["fibro", "macro"]:
        ev = (obs["perturbation"] == "eval") & (obs["comp"] == comp)
        cd = ev & obs["condition"].isin(["CD_uninflamed", "CD_inflamed"])
        X, o = U_all[cd.to_numpy()], obs[cd]
        donors = o[DONOR].to_numpy()
        infl = (o["condition"] == "CD_inflamed").to_numpy()
        score, pred_ok = np.zeros(len(o)), np.zeros(len(o), bool)
        donor_acc, donor_pred = [], []
        for d in np.unique(donors):
            tr, te = donors != d, donors == d
            cU = donor_centroid(X[tr & ~infl], donors[tr & ~infl])
            cI = donor_centroid(X[tr & infl], donors[tr & infl])
            s = np.array([cosd(x, cU) - cosd(x, cI) for x in X[te]])
            score[te] = s
            pred_ok[te] = (s > 0) == infl[te]
            donor_acc.append(pred_ok[te].mean())
            donor_pred.append(((s.mean() > 0) == infl[te][0]))
        cU = donor_centroid(X[~infl], donors[~infl])
        cI = donor_centroid(X[infl], donors[infl])
        h = ev & (obs["condition"] == "Healthy")
        H, hd = U_all[h.to_numpy()], obs.loc[h, DONOR].to_numpy()
        cH = donor_centroid(H, hd)
        axis = cI - cU
        t = float((cH - cU) @ axis / (axis @ axis))
        off = float(np.linalg.norm((cH - cU) - t * axis) / np.linalg.norm(axis))
        h_near_u = pd.Series([cosd(x, cU) < cosd(x, cI) for x in H]).groupby(hd).mean().mean()
        rows.append({
            "model": model, "cell_type": comp, "evaluation": "heldout_donors_nearest_centroid_LODO",
            "n_cells_cd": int(cd.sum()), "n_donors_cd": len(np.unique(donors)),
            "accuracy_cells_donor_avg": float(np.mean(donor_acc)),
            "auc_inflamed_vs_uninflamed": auc(score[infl], score[~infl]),
            "donor_level_accuracy": float(np.mean(donor_pred)),
            "cos_dist_U_I": cosd(cU, cI), "cos_dist_H_U": cosd(cH, cU), "cos_dist_H_I": cosd(cH, cI),
            "healthy_pos_on_U_to_I_axis": t, "healthy_offaxis_rel_to_U_I": off,
            "healthy_frac_nearer_uninflamed": float(h_near_u),
            "n_cells_healthy": int(h.sum()), "n_donors_healthy": len(np.unique(hd)),
        })
    return rows


def nmatched_z(res, cellvals, null_genes, k_val, reps=30, seed=0):
    # A mean over few cells is noisier than one over many, so each gene is compared with
    # null knockouts subsampled to the same number of expressing cells.
    rng = np.random.default_rng(seed)
    out = []
    for g, n, lp in zip(res["gene"], res["n_cells"], res["low_power"]):
        if lp:
            out.append(np.nan)
            continue
        v, d = cellvals[g][k_val], cellvals[g][2]
        val = pd.Series(v).groupby(d).mean().mean()
        null_vals = []
        for h in null_genes:
            hv, hd = cellvals[h][k_val], cellvals[h][2]
            k = min(n, len(hv))
            for _ in range(reps if k < len(hv) else 1):
                sel = rng.choice(len(hv), k, replace=False)
                null_vals.append(pd.Series(hv[sel]).groupby(hd[sel]).mean().mean())
        null_vals = np.array(null_vals)
        out.append((val - np.nanmean(null_vals)) / np.nanstd(null_vals, ddof=1))
    return out


def score_screen(model, E, obs, expr):
    U_all = unit(E)
    out = []
    comp_centroids = {c: U_all[((obs["comp"] == c) & obs["perturbation"].isin(["eval", "reference", "control"])).to_numpy()].mean(0)
                      for c in ["fibro", "macro"]}
    for comp in ["fibro", "macro"]:
        oc = obs[obs["comp"] == comp]
        ref = (oc["perturbation"] == "reference").to_numpy()
        ctl = (oc["perturbation"] == "control").to_numpy()
        Ec = E[(obs["comp"] == comp).to_numpy()]
        cU = donor_centroid(Ec[ref], oc.loc[ref, DONOR])
        cI = donor_centroid(Ec[ctl], oc.loc[ctl, DONOR])
        axis = cU - cI
        gap = float(np.linalg.norm(axis))
        axis /= gap
        ctrl_pos = pd.Series(np.flatnonzero(ctl), index=oc["base_cell"].to_numpy()[ctl])
        other = "macro" if comp == "fibro" else "fibro"
        res, cellvals = [], {}
        for p in pd.unique(oc["perturbation"]):
            if p in SPECIAL:
                continue
            idx = np.flatnonzero((oc["perturbation"] == p).to_numpy())
            base = oc["base_cell"].to_numpy()[idx]
            cidx = ctrl_pos.reindex(base).to_numpy().astype(int)
            a, b = Ec[idx], Ec[cidx]
            delta = a - b
            shift = delta @ axis
            dn = np.linalg.norm(delta, axis=1)
            dcos = np.where(dn > 1e-12, shift / np.maximum(dn, 1e-12), np.nan)
            dU_b = np.array([cosd(x, cU) for x in b])
            dU_a = np.array([cosd(x, cU) for x in a])
            rel = (dU_b - dU_a) / dU_b
            au = unit(a)
            ident = (au @ comp_centroids[comp] > au @ comp_centroids[other]).mean()
            mask = expr.loc[base, (comp, p)].to_numpy(dtype=bool)
            donors = oc[DONOR].to_numpy()[idx][mask]
            n = int(mask.sum())
            cellvals[p] = (shift[mask], dcos[mask], donors)

            def per_donor(v):
                v = v[mask]
                if n == 0 or not np.isfinite(v).any():
                    return np.nan
                return float(pd.Series(v).groupby(donors).mean().mean())

            res.append({
                "gene": p, "cell_type": comp, "model": model,
                "is_null": p.startswith("null_"), "is_positive_control": p in POS_CONTROLS,
                "n_cells": n, "n_donors": len(np.unique(donors)), "n_ctrl_cells": len(idx),
                "shift": per_donor(shift), "shift_frac_of_gap": per_donor(shift) / gap,
                "direction": per_donor(dcos), "rel_cos_shift_to_uninflamed": per_donor(rel),
                "mean_move_size": float(dn[mask].mean()) if n else np.nan,
                "identity_kept": float(ident),
            })
        res = pd.DataFrame(res)
        res["low_power"] = res["n_cells"] < MIN_CELLS
        nulls = res[res["is_null"] & ~res["low_power"]]
        for col, zc, pc in [("shift", "ko_z_naive", "p_emp_ko"), ("direction", "z_direction_naive", "p_emp_direction")]:
            mu, sd = nulls[col].mean(), nulls[col].std(ddof=1)
            res[zc] = np.where(res["low_power"], np.nan, (res[col] - mu) / sd)
            res[pc] = [
                np.nan if lp else (1 + (nulls[col] >= v).sum()) / (1 + len(nulls))
                for lp, v in zip(res["low_power"], res[col])]
        res["ko_z"] = nmatched_z(res, cellvals, nulls["gene"].tolist(), 0)
        res["z_direction"] = nmatched_z(res, cellvals, nulls["gene"].tolist(), 1)
        null_move = nulls["mean_move_size"].median()
        res["artifact_flag"] = res["gene"].isin(ARTIFACT_GENES) | (
            (res["n_cells"] / res["n_ctrl_cells"] >= ARTIFACT_MIN_EXPR_FRAC)
            & (res["mean_move_size"] > ARTIFACT_MOVE_VS_NULL * null_move))
        res["model_score"] = np.minimum(res["ko_z"], res["z_direction"])
        res["gap_U_I"] = gap
        res["n_null_usable"] = len(nulls)
        print(f"[{model}] {comp}: gap {gap:.4f}, {len(nulls)} usable nulls, real genes with ko_z>2: "
              f"{int(((res.ko_z > 2) & ~res.is_null).sum())}/{int((~res.is_null & ~res.low_power).sum())}, "
              f"identity kept (median) {res.identity_kept.median():.3f}")
        out.append(res)
    return pd.concat(out, ignore_index=True)


def main():
    pairs = [a.split("=", 1) for a in sys.argv[1:]]
    scr = ad.read_h5ad(OUT / "screen_input.h5ad", backed="r")
    obs = scr.obs.copy()
    for c in ["perturbation", "comp", "condition", DONOR, "base_cell"]:
        obs[c] = obs[c].astype(str)
    ids = obs.index.astype(str).tolist()
    ctl_rows = np.flatnonzero((obs["perturbation"] == "control").to_numpy())
    ctrl = scr[ctl_rows].to_memory()
    genes = pd.read_csv(OUT / "screen_genes.csv")
    cols, keys = [], []
    for comp, g, tg in genes[["cell_type", "gene", "target_gene"]].itertuples(index=False):
        cols.append(ctrl.var_names.get_loc(tg))
        keys.append((comp, g))
    Xg = ctrl.X[:, cols]
    Xg = Xg.toarray() if sp.issparse(Xg) else np.asarray(Xg)
    expr = pd.DataFrame(Xg > 0, index=ctrl.obs["base_cell"].astype(str).to_numpy(), columns=pd.MultiIndex.from_tuples(keys))

    quality, scores = [], []
    for model, path in pairs:
        E = load_embeddings(path, ids)
        print(model, "embedding", E.shape)
        q = evaluate(model, E, obs)
        s = score_screen(model, E, obs, expr)
        for row in q:
            pcs = s[(s.cell_type == row["cell_type"]) & s.is_positive_control & ~s.low_power]
            row["posctrl_mean_ko_z"] = pcs["ko_z"].mean()
            row["posctrl_n_scored"] = len(pcs)
            nz = s[(s.cell_type == row["cell_type"]) & s.is_null & ~s.low_power]
            row["null_frac_ko_z_gt2"] = float((nz.ko_z > 2).mean())
            real = s[(s.cell_type == row["cell_type"]) & ~s.is_null & ~s.low_power]
            row["n_real_scored"] = len(real)
            row["n_real_ko_z_gt2"] = int((real.ko_z > 2).sum())
            row["n_real_tierA"] = int(((real.ko_z > 2) & (real.z_direction > 2) & ~real.artifact_flag).sum())
        quality += q
        scores.append(s)
        s.to_csv(OUT / f"ko_scores_{model}.csv", index=False)
    pd.DataFrame(quality).to_csv(OUT / "model_quality.csv", index=False)

    s = scores[0]
    cols_out = ["gene", "cell_type", "ko_z", "z_direction", "low_power", "n_cells", "n_donors", "is_null",
                "is_positive_control", "model", "shift_frac_of_gap", "rel_cos_shift_to_uninflamed", "p_emp_ko",
                "model_score", "artifact_flag", "identity_kept", "mean_move_size", "ko_z_naive", "z_direction_naive"]
    s[cols_out].sort_values(["cell_type", "ko_z"], ascending=[True, False]).to_csv(OUT / "ko_scores.csv", index=False)
    real = s[~s.is_null]
    ok = real[~real.low_power].sort_values("ko_z", ascending=False).drop_duplicates("gene")
    lp = real[~real.gene.isin(ok.gene)].drop_duplicates("gene")
    best = pd.concat([ok[["gene", "ko_z", "low_power", "cell_type", "artifact_flag"]],
                      lp[["gene", "ko_z", "low_power", "cell_type", "artifact_flag"]].assign(ko_z=np.nan)])
    best.rename(columns={"cell_type": "best_cell_type"}).to_csv(OUT / "ko_scores_best.csv", index=False)
    print(pd.DataFrame(quality).T.to_string())

    if len(scores) > 1:
        from scipy.stats import spearmanr
        keys = ["gene", "cell_type"]
        m = scores[0][keys + ["ko_z", "low_power", "is_null"]].merge(
            scores[1][keys + ["ko_z", "low_power"]], on=keys, suffixes=("_a", "_b"))
        m = m[~m.low_power_a & ~m.low_power_b & ~m.is_null]
        agree = []
        for comp, g in m.groupby("cell_type"):
            rho = spearmanr(g.ko_z_a, g.ko_z_b).statistic
            both = g[(g.ko_z_a > 2) & (g.ko_z_b > 2)]
            agree.append({"cell_type": comp, "models": f"{pairs[0][0]} vs {pairs[1][0]}", "n_genes": len(g),
                          "spearman_ko_z": rho, "n_ko_z_gt2_both": len(both), "genes_ko_z_gt2_both": ";".join(both.gene)})
        pd.DataFrame(agree).to_csv(OUT / "model_agreement.csv", index=False)
        print(pd.DataFrame(agree).to_string())


if __name__ == "__main__":
    main()
