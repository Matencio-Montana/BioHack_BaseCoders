"""Out-of-fold ML data scores trained on three label sets (both / genetics only / clinical only)."""
import os, numpy as np, pandas as pd
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
B = os.path.expanduser("~/biohack_out/"); D = os.path.expanduser("~/Desktop/")
X = pd.read_csv(B + "ml_features.csv", index_col=0); X = X[~X.excluded.astype(bool)].drop(columns="excluded")
pr = pd.read_csv(D + "prior_targets_v2.csv").drop_duplicates("symbol").set_index("symbol").reindex(X.index)
clin = (pr.c_clinical.fillna(0) >= 0.5).to_numpy(); gen = (pr.c_genetics.fillna(0) >= 0.5).to_numpy()
Xf = X.fillna(0.0).to_numpy()
mk = [lambda r: make_pipeline(StandardScaler(), LogisticRegression(C=0.05, class_weight="balanced", max_iter=2000)),
      lambda r: HistGradientBoostingClassifier(max_depth=3, learning_rate=0.05, max_iter=200, l2_regularization=1.0,
                                               class_weight="balanced", random_state=r)]
def oof(y):
    tot = np.zeros(len(y))
    for m in mk:
        p = np.zeros(len(y))
        for r in range(3):
            for tr, te in StratifiedKFold(5, shuffle=True, random_state=r).split(Xf, y):
                mod = m(r); mod.fit(Xf[tr], y[tr]); p[te] += mod.predict_proba(Xf[te])[:, 1]
        tot += pd.Series(p).rank(pct=True).to_numpy()
    return tot / len(mk)
out = pd.DataFrame({"gene": X.index, "ml_both": oof(clin | gen), "ml_gen_only": oof(gen), "ml_clin_only": oof(clin)})
out.to_csv("ml_scores_variants.csv", index=False); print(out.shape, "saved")
