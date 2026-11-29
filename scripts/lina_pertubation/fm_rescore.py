"""Re-score the fine-tuned Geneformer knockout screens three ways and compare how well each predicts known targets."""
import os, numpy as np, pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import cross_val_score
from sklearn.metrics import roc_auc_score
B = os.path.expanduser("~/biohack_out/"); O = os.path.expanduser("~/combine_lab/fm/"); D = os.path.expanduser("~/Desktop/")
pr = pd.read_csv(D + "prior_targets_v2.csv").set_index("symbol")
clin = set(pr.index[pr.c_clinical.fillna(0) >= 0.5]); gen = set(pr.index[pr.c_genetics.fillna(0) >= 0.5]); anyc = set(pr.index[pr.c_clinical.fillna(0) > 0])
def unit(v): return v / np.linalg.norm(v, axis=-1, keepdims=True)
rows = []
for s in (1, 2):
    E = np.load(B + f"emb_s{s}_geneformer_ft.npy"); obs = pd.read_csv(O + f"obs_s{s}.csv", index_col=0, keep_default_na=False)
    assert len(E) == len(obs)
    man = pd.read_csv(O + f"manifest_s{s}.csv", keep_default_na=False); M = np.load(O + f"masks_s{s}.npz", allow_pickle=True)
    pos = pd.Series(np.arange(len(obs)), index=obs.index)
    for ct in ["fibroblast", "macrophage"]:
        m = obs.cell_type == ct
        ref = E[(m & (obs.perturbation == "reference")).to_numpy()]
        cobs = obs[m & (obs.perturbation == "control")]; ctl = E[pos[cobs.index].to_numpy()]
        H, I = ref.mean(0), ctl.mean(0); axis = (I - H) / np.linalg.norm(I - H); span = np.linalg.norm(I - H)
        Xc = np.vstack([ref, ctl]); yc = np.r_[np.zeros(len(ref)), np.ones(len(ctl))]
        mu, sd = Xc.mean(0), Xc.std(0) + 1e-9
        clf = LogisticRegression(C=0.01, max_iter=5000).fit((Xc - mu) / sd, yc)
        if s == 1:
            acc = cross_val_score(LogisticRegression(C=0.01, max_iter=5000), (Xc - mu) / sd, yc, cv=5).mean()
            print(f"{ct}: healthy-vs-inflamed classifier on embeddings, 5-fold accuracy = {acc:.2f} (nearest-centroid was {'0.77' if ct == 'fibroblast' else '0.63'})")
        dH = 1 - unit(ctl) @ unit(H)
        src = cobs.source_cell.to_numpy()
        for r in man[man.cell_type == ct].itertuples():
            ko_obs = obs[m & (obs.perturbation == r.perturbation)]
            order = pd.Index(ko_obs.source_cell).get_indexer(src); ko = E[pos[ko_obs.index].to_numpy()][order]
            ex = M[f"{ct}|{r.perturbation}"]
            if ex.sum() < 5: continue
            dist = ((dH - (1 - unit(ko) @ unit(H))) / dH)[ex].mean()                     # original: relative move toward healthy centroid
            proj = (((ctl - ko) @ axis) / span)[ex].mean()                                # new 1: move along the healthy-inflamed axis
            logit = (clf.decision_function((ctl - mu) / sd) - clf.decision_function((ko - mu) / sd))[ex].mean()   # new 2: drop in "inflamed" classifier score
            rows.append(dict(screen=s, cell_type=ct, gene=r.gene, role=r.role, n_expr=int(ex.sum()), dist=dist, proj=proj, logit=logit))
R = pd.DataFrame(rows)
for col in ["dist", "proj", "logit"]:
    R[f"z_{col}"] = np.nan
    for (s, ct), g in R.groupby(["screen", "cell_type"]):
        nul = g[g.role == "null"][col]; R.loc[g.index, f"z_{col}"] = (g[col] - nul.mean()) / (nul.std() + 1e-12)
G = R[R.role != "null"].groupby("gene")[["z_dist", "z_proj", "z_logit"]].max()
G["known_trial"] = G.index.isin(list(anyc)); G["known_clin05"] = G.index.isin(list(clin)); G["known_gen"] = G.index.isin(list(gen))
print(f"\nscreened genes: {len(G)} | with any trial: {int(G.known_trial.sum())} | clinical>=0.5: {int(G.known_clin05.sum())} | genetic>=0.5: {int(G.known_gen.sum())}")
print("\nHow well each scoring predicts known targets among screened genes (AUC; 0.5 = random):")
print(f"{'scoring':44s} any trial   clinical>=0.5   genetic>=0.5   either")
for col, nm in [("z_dist", "distance to healthy centroid (current)"), ("z_proj", "movement along healthy-inflamed axis"), ("z_logit", "drop in 'inflamed' classifier score")]:
    e = G.known_clin05 | G.known_gen
    print(f"{nm:44s} {roc_auc_score(G.known_trial, G[col]):.3f}       {roc_auc_score(G.known_clin05, G[col]):.3f}          {roc_auc_score(G.known_gen, G[col]):.3f}        {roc_auc_score(e, G[col]):.3f}")
pc = R[R.role == "positive_control"].groupby(["cell_type", "gene"])[["z_dist", "z_proj", "z_logit"]].mean().round(2)
print("\nKnown-drug controls (z vs random genes):"); print(pc.to_string())
print("\nmean z of the six controls:", R[R.role == "positive_control"][["z_dist", "z_proj", "z_logit"]].mean().round(2).to_dict())
for col in ["z_proj", "z_logit"]:
    print(f"top 20 by {col}:", ", ".join(G.sort_values(col, ascending=False).index[:20]))
print("rank correlation between scorings:"); print(G[["z_dist", "z_proj", "z_logit"]].corr(method="spearman").round(2).to_string())
G.to_csv("fm/fm_rescored.csv")
