"""Usage: python src/ranking_v2/helical/04_heldout_eval.py <model_tag>=<train embedding>=<screen embedding> [...]
Train-donor embeddings define centroids / a classifier; held-out CD donors and unseen Healthy donors
(eval block of screen_input.h5ad) are scored. Appends rows to model_quality.csv."""
import sys

import anndata as ad
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, "src/ranking_v2/helical")
from common import DONOR, OUT


def donor_mean_centroid(X, donors):
    return pd.DataFrame(X).groupby(np.asarray(donors)).mean().mean(axis=0).to_numpy()


def cos_to(X, c):
    return 1 - (X @ c) / (np.linalg.norm(X, axis=1) * np.linalg.norm(c))


def donor_avg(values, donors):
    return float(pd.Series(values).groupby(np.asarray(donors)).mean().mean())


tr_obs = ad.read_h5ad(OUT / "ft_train.h5ad", backed="r").obs.copy()
sc_obs = ad.read_h5ad(OUT / "screen_input.h5ad", backed="r").obs.copy()
for o in (tr_obs, sc_obs):
    for c in ["comp", "condition", DONOR]:
        o[c] = o[c].astype(str)
ev_mask = (sc_obs["perturbation"].astype(str) == "eval").to_numpy()
ev_obs = sc_obs[ev_mask]

rows = []
for arg in sys.argv[1:]:
    model, tr_path, sc_path = arg.split("=")
    Etr = np.load(tr_path, allow_pickle=False).astype(float)
    Esc = np.load(sc_path, allow_pickle=False).astype(float)
    assert Etr.shape[0] == len(tr_obs) and Esc.shape[0] == len(sc_obs)
    Eev = Esc[ev_mask]
    mu = Etr.mean(0)
    for comp in ["fibro", "macro"]:
        t = (tr_obs["comp"] == comp).to_numpy()
        Xt, ot = Etr[t], tr_obs[t]
        yt = (ot["condition"] == "CD_inflamed").to_numpy()
        e = (ev_obs["comp"] == comp).to_numpy()
        Xe, oe = Eev[e], ev_obs[e]
        cd = oe["condition"].isin(["CD_uninflamed", "CD_inflamed"]).to_numpy()
        ye = (oe["condition"] == "CD_inflamed").to_numpy()
        hl = (oe["condition"] == "Healthy").to_numpy()
        de = oe[DONOR].to_numpy()

        for centered in (False, True):
            shift = mu if centered else 0
            cU = donor_mean_centroid(Xt[~yt] - shift, ot.loc[~yt, DONOR])
            cI = donor_mean_centroid(Xt[yt] - shift, ot.loc[yt, DONOR])
            Z = Xe - shift
            s = cos_to(Z, cU) - cos_to(Z, cI)
            pred = s > 0
            axis = cI - cU
            cH = donor_mean_centroid(Z[hl], de[hl])
            cUe = donor_mean_centroid(Z[cd & ~ye], de[cd & ~ye])
            cIe = donor_mean_centroid(Z[cd & ye], de[cd & ye])
            proj = lambda c: float((c - cU) @ axis / (axis @ axis))
            dmean = pd.Series(s[cd]).groupby(de[cd]).mean()
            dlab = pd.Series(ye[cd]).groupby(de[cd]).first()
            rows.append({
                "model": model, "cell_type": comp,
                "evaluation": "train_donor_centroids_to_heldout" + ("_centered" if centered else "_raw_cosine"),
                "n_cells_cd": int(cd.sum()), "n_donors_cd": int(len(dlab)),
                "accuracy_cells_donor_avg": donor_avg(pred[cd] == ye[cd], de[cd]),
                "auc_inflamed_vs_uninflamed": roc_auc_score(ye[cd], s[cd]),
                "donor_level_accuracy": float(((dmean > 0) == dlab).mean()),
                "donor_level_auc": roc_auc_score(dlab, dmean),
                "cos_dist_U_I": float(1 - cUe @ cIe / np.linalg.norm(cUe) / np.linalg.norm(cIe)),
                "cos_dist_H_U": float(1 - cH @ cUe / np.linalg.norm(cH) / np.linalg.norm(cUe)),
                "cos_dist_H_I": float(1 - cH @ cIe / np.linalg.norm(cH) / np.linalg.norm(cIe)),
                "healthy_pos_on_U_to_I_axis": proj(cH),
                "heldout_uninflamed_pos_on_axis": proj(cUe), "heldout_inflamed_pos_on_axis": proj(cIe),
                "healthy_frac_nearer_uninflamed": donor_avg(s[hl] < 0, de[hl]),
                "n_cells_healthy": int(hl.sum()), "n_donors_healthy": int(len(np.unique(de[hl]))),
            })

        scaler = StandardScaler().fit(Xt)
        clf = LogisticRegression(C=0.01, max_iter=5000).fit(scaler.transform(Xt), yt)
        p = clf.predict_proba(scaler.transform(Xe))[:, 1]
        dmean = pd.Series(p[cd]).groupby(de[cd]).mean()
        dlab = pd.Series(ye[cd]).groupby(de[cd]).first()
        rows.append({
            "model": model, "cell_type": comp, "evaluation": "train_donor_logreg_to_heldout",
            "n_cells_cd": int(cd.sum()), "n_donors_cd": int(len(dlab)),
            "accuracy_cells_donor_avg": donor_avg((p[cd] > 0.5) == ye[cd], de[cd]),
            "auc_inflamed_vs_uninflamed": roc_auc_score(ye[cd], p[cd]),
            "donor_level_accuracy": float(((dmean > 0.5) == dlab).mean()),
            "donor_level_auc": roc_auc_score(dlab, dmean),
            "p_inflamed_heldout_uninflamed": donor_avg(p[cd & ~ye], de[cd & ~ye]),
            "p_inflamed_heldout_inflamed": donor_avg(p[cd & ye], de[cd & ye]),
            "p_inflamed_healthy": donor_avg(p[hl], de[hl]),
            "train_accuracy": float(clf.score(scaler.transform(Xt), yt)),
            "n_cells_healthy": int(hl.sum()), "n_donors_healthy": int(len(np.unique(de[hl]))),
        })

new = pd.DataFrame(rows)
for model in new["model"].unique():
    ko = OUT / f"ko_scores_{model}.csv"
    if ko.exists():
        k = pd.read_csv(ko)
        pc = k[k.is_positive_control & ~k.low_power].groupby("cell_type")["ko_z"]
        sel = new["model"] == model
        new.loc[sel, "posctrl_mean_ko_z"] = new.loc[sel, "cell_type"].map(pc.mean())
        new.loc[sel, "posctrl_n_scored"] = new.loc[sel, "cell_type"].map(pc.size())
print(new.T.to_string())
path = OUT / "model_quality.csv"
old = pd.read_csv(path) if path.exists() else pd.DataFrame()
if len(old):
    old = old[~old["evaluation"].str.startswith("train_donor_")]
pd.concat([old, new], ignore_index=True).to_csv(path, index=False)
