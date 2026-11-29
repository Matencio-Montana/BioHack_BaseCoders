"""
Machine-learned data score: learn what known IBD targets look like in the single-cell data.

Features (single-cell only, NO prior knowledge): per-cell-group DE statistics (t, log fold change,
expression) for both contrasts, expression across all 57 atlas cell types, specificity, druggable class.
Labels (from the team's prior table, Desktop/prior_targets_v2.csv): clinical >= 0.5 or genetics >= 0.5.
Every gene is scored OUT-OF-FOLD (by models that never saw its label): 5-fold CV x 3 repeats.

Run: /opt/anaconda3/bin/python ml_rank.py
Outputs: biohack_out/ml_data_score.csv
"""
import os
import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score, average_precision_score

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
# paths: repo-relative by default; override with BIOHACK_ATLAS / BIOHACK_OUT / BIOHACK_PRIOR
OUT = os.environ.get("BIOHACK_OUT", os.path.join(REPO, "results", "ml_score"))
PRIOR = os.environ.get("BIOHACK_PRIOR", os.path.join(REPO, "top 100s", "prior_targets_v2.csv"))
X = pd.read_csv(os.path.join(OUT, "ml_features.csv"), index_col=0)
X = X[~X.excluded.astype(bool)].drop(columns="excluded")
prior = pd.read_csv(PRIOR).drop_duplicates("symbol").set_index("symbol")
prior = prior.reindex(X.index)
clin = (prior.c_clinical.fillna(0) >= 0.5).to_numpy()
gen = (prior.c_genetics.fillna(0) >= 0.5).to_numpy()
y_all = clin | gen
print(f"genes: {len(X)} | features: {X.shape[1]} | positives: clinical {clin.sum()}, genetic {gen.sum()}, either {y_all.sum()}")

Xf = X.fillna(0.0).to_numpy()


def oof(y, make_model, repeats=3):
    """out-of-fold probability for every gene, averaged over repeats"""
    p = np.zeros(len(y))
    for r in range(repeats):
        for tr, te in StratifiedKFold(5, shuffle=True, random_state=r).split(Xf, y):
            m = make_model(r)
            m.fit(Xf[tr], y[tr])
            p[te] += m.predict_proba(Xf[te])[:, 1]
    return p / repeats


models = {
    "Logistic regression": lambda r: make_pipeline(StandardScaler(), LogisticRegression(C=0.05, class_weight="balanced", max_iter=2000)),
    "Gradient boosting": lambda r: HistGradientBoostingClassifier(max_depth=3, learning_rate=0.05, max_iter=200,
                                                                   l2_regularization=1.0, class_weight="balanced", random_state=r),
}


def hits(score, k=100):
    top = np.argsort(-score)[:k]
    return int(clin[top].sum()), int(gen[top].sum())


# reference rankings (no ML)
de_cols = [c for c in X.columns if c.startswith("t__") and "vs_Healthy" in c and "monocyte" not in c]
plain_de = X[de_cols].max(axis=1).fillna(-99).to_numpy()
comp = pd.read_csv(os.path.join(OUT, "all_components.csv"), index_col=0).reindex(X.index)
pct = lambda s: s.rank(pct=True).fillna(0)
hand = (0.25 * pct(comp.de_ivh.where(comp.de_ivh > 0)) + 0.08 * pct(comp.de_ivu.where(comp.de_ivu > 0))
        + 0.07 * pct(comp.spec) + 0.05 * comp.tractable).to_numpy()

print(f"\n{'ranking (single-cell data only)':42s} AUC    AvgPrec  drug targets in top100 (/{clin.sum()})  genetic in top100 (/{gen.sum()})")
for name, s in [("Plain DE (t-statistic)", plain_de), ("Hand-set weights (current)", hand)]:
    c, g = hits(s)
    print(f"{name:42s} {roc_auc_score(y_all, s):.3f}  {average_precision_score(y_all, s):.3f}   {c:8d} {g:30d}")

res = {}
for name, mk in models.items():
    p = oof(y_all, mk)
    res[name] = p
    c, g = hits(p)
    print(f"{'ML: ' + name + ' (out-of-fold)':42s} {roc_auc_score(y_all, p):.3f}  {average_precision_score(y_all, p):.3f}   {c:8d} {g:30d}")
ens = sum(pd.Series(p).rank(pct=True).to_numpy() for p in res.values()) / len(res)
c, g = hits(ens)
print(f"{'ML: average of both (out-of-fold)':42s} {roc_auc_score(y_all, ens):.3f}  {average_precision_score(y_all, ens):.3f}   {c:8d} {g:30d}")

# Strict cross-evidence test: train on GENETICS only, never show a clinical label; find drug targets with no genetic support
only_clin = clin & ~gen
p_gen = sum(pd.Series(oof(gen, mk)).rank(pct=True).to_numpy() for mk in models.values()) / len(models)
mask = ~gen                                   # rank among genes that were never positives in training
top = np.argsort(-np.where(mask, p_gen, -1))[:100]
top_h = np.argsort(-np.where(mask, hand, -1))[:100]
top_d = np.argsort(-np.where(mask, plain_de, -99))[:100]
print(f"\nCross-evidence test (model trained on genetics only; {only_clin.sum()} drug targets without genetic support):")
print(f"  drug targets in top 100:  plain DE {only_clin[top_d].sum()} | hand-set weights {only_clin[top_h].sum()} | ML {only_clin[top].sum()}")
print(f"  AUC for those drug targets: hand-set {roc_auc_score(only_clin[mask], hand[mask]):.3f} | ML {roc_auc_score(only_clin[mask], p_gen[mask]):.3f}")

out = pd.DataFrame({"gene": X.index, "ml_score_pct": pd.Series(ens).rank(pct=True).to_numpy(),
                    "ml_logistic": res["Logistic regression"], "ml_boosting": res["Gradient boosting"],
                    "hand_score_pct": pd.Series(hand).rank(pct=True).to_numpy(),
                    "known_clinical": clin, "known_genetic": gen}).sort_values("ml_score_pct", ascending=False)
out.to_csv(os.path.join(OUT, "ml_data_score.csv"), index=False)
print("\nTop 25 by ML score that are NOT known targets (model-nominated):")
print("  " + ", ".join(out[~out.known_clinical & ~out.known_genetic].gene.head(25)))

# what the model relies on
lr = make_pipeline(StandardScaler(), LogisticRegression(C=0.05, class_weight="balanced", max_iter=2000)).fit(Xf, y_all)
coef = pd.Series(lr[-1].coef_[0], index=X.columns).sort_values()
print("\nStrongest positive features:", ", ".join(f"{k} ({v:+.2f})" for k, v in coef.tail(8)[::-1].items()))
print("Strongest negative features:", ", ".join(f"{k} ({v:+.2f})" for k, v in coef.head(5).items()))
