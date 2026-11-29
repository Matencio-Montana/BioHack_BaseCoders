"""Cross-fitted target-likeness A from atlas/model features, then the pre-specified v2 score.

score = H * (0.8 + 0.4 * A) + 0.3 * A * (1 - H) - 0.2 * clinical_negative

Usage (from repo root): python src/ranking_v2/20_score.py
Output: out/RankingV2/scores.csv, out/RankingV2/model_coefficients.csv, out/RankingV2/model_cv.csv
"""
import re
from pathlib import Path

import lightgbm as lgb
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "out/RankingV2"
VAL = ROOT / "out/Ranking/validation"

LABEL_MIN_CLINICAL = 0.45
N_FOLDS, N_SEEDS = 5, 20
H_BASE, H_SPAN, A_NEW, NEG = 0.8, 0.4, 0.3, 0.2
ARTEFACTS = {
    "mitochondrial": r"^MT-",
    "ribosomal": r"^(RPL|RPS|MRPL|MRPS)\d|^RPLP\d$",
    "immunoglobulin": r"^(IG[HKL][VDJC]|IGH[AGMDE]P?\d*$|JCHAIN$)",
    "haemoglobin": r"^HB[ABDEGMQZ]\d?$",
    "unannotated_or_ncRNA": r"^(A[CLP]\d{6}\.\d+|LINC\d+|.*-AS\d|MIR\d+.*HG|SNHG\d+|MALAT1|NEAT1|PVT1|XIST)$",
    "epithelial_ambient": r"^(DEFA5|DEFA6|REG[134][AB]?|PLA2G2A|OLFM4|FABP[126]|APOA[14]|RBP2)$",
}


def artefact(gene):
    for name, pat in ARTEFACTS.items():
        if re.search(pat, gene):
            return name
    return ""


def load():
    feats = pd.read_csv(OUT / "features.csv", index_col="gene")
    he = pd.read_csv(OUT / "human_evidence.csv").drop_duplicates("gene").set_index("gene")
    idx = feats.index.union(he.index)
    feats = feats.reindex(idx).fillna(0)
    he = he.reindex(idx)
    for c in ["H", "c_clinical", "c_genetics", "c_animal", "c_literature", "clinical_negative"]:
        he[c] = he[c].fillna(0)
    return feats, he


def cross_fit(X, y):
    lr_oof = np.zeros((N_SEEDS, len(y)))
    gb_oof = np.zeros((N_SEEDS, len(y)))
    aucs = []
    for s in range(N_SEEDS):
        for tr, te in StratifiedKFold(N_FOLDS, shuffle=True, random_state=s).split(X, y):
            lr = make_pipeline(StandardScaler(), LogisticRegression(C=0.1, class_weight="balanced", max_iter=2000))
            lr.fit(X[tr], y[tr])
            lr_oof[s, te] = lr.predict_proba(X[te])[:, 1]
            gb = lgb.LGBMClassifier(n_estimators=200, learning_rate=0.05, num_leaves=15, min_child_samples=20,
                                    subsample=0.8, subsample_freq=1, colsample_bytree=0.8,
                                    scale_pos_weight=(len(y) - y.sum()) / y.sum(), random_state=s, verbose=-1)
            gb.fit(X[tr], y[tr])
            gb_oof[s, te] = gb.predict_proba(X[te])[:, 1]
        aucs.append({"seed": s, "auc_logistic": roc_auc_score(y, lr_oof[s]), "auc_lightgbm": roc_auc_score(y, gb_oof[s])})
    return lr_oof, gb_oof, pd.DataFrame(aucs)


def pct(a):
    return pd.Series(a).rank(pct=True).to_numpy()


def main():
    feats, he = load()
    genes = feats.index
    he["hard_exclude"] = [artefact(g) for g in genes]
    y = (he["c_clinical"] >= LABEL_MIN_CLINICAL).astype(int).to_numpy()
    X = feats.to_numpy(dtype=float)
    lr_oof, gb_oof, cv = cross_fit(X, y)
    p_lr, p_gb = lr_oof.mean(0), gb_oof.mean(0)
    # LightGBM overfits the ~90 positives (out-of-fold AUROC 0.57 vs 0.85 for logistic), so A uses the
    # logistic model; the choice rests on training-label cross-validation, not on any evaluation set.
    A = pct(p_lr)
    spread = np.apply_along_axis(pct, 1, lr_oof).std(0)

    full_lr = make_pipeline(StandardScaler(), LogisticRegression(C=0.1, class_weight="balanced", max_iter=2000)).fit(X, y)
    coef = pd.Series(full_lr[-1].coef_[0], index=feats.columns).sort_values()
    coef.rename("coef_std").to_csv(OUT / "model_coefficients.csv")
    full_gb = lgb.LGBMClassifier(n_estimators=200, learning_rate=0.05, num_leaves=15, min_child_samples=20,
                                 scale_pos_weight=(len(y) - y.sum()) / y.sum(), random_state=0, verbose=-1).fit(X, y)
    shap = full_gb.predict(X, pred_contrib=True)[:, :-1]
    shap_df = pd.DataFrame(shap, index=genes, columns=feats.columns)

    H = he["H"].to_numpy()
    score = H * (H_BASE + H_SPAN * A) + A_NEW * A * (1 - H) - NEG * he["clinical_negative"].to_numpy()
    out = pd.DataFrame({"gene": genes, "score": score, "H": H, "A": A, "A_spread": spread,
                        "p_logistic": p_lr, "p_lightgbm": p_gb, "label": y}, index=genes)
    out = out.join(he[["c_clinical", "c_clinical_raw", "c_genetics", "c_animal", "c_literature", "clinical_negative",
                       "drug", "stage", "hard_exclude"]]).join(feats)
    top_shap = shap_df.apply(lambda r: ";".join(r.abs().sort_values(ascending=False).index[:3]), axis=1)
    out["top_features"] = top_shap
    out.sort_values("score", ascending=False).to_csv(OUT / "scores.csv", index=False)
    shap_df.to_csv(OUT / "shap.csv")

    kegg = set(pd.read_csv(VAL / "kegg_ibd.csv")["gene"])
    unlabeled_kegg = np.array([g in kegg for g in genes]) & (y == 0)
    eval_mask = unlabeled_kegg | (y == 0)
    auc_kegg = roc_auc_score(unlabeled_kegg[eval_mask], A[eval_mask])
    cv = cv.astype({"seed": str})
    cv.loc[len(cv)] = {"seed": "mean", "auc_logistic": cv["auc_logistic"].mean(), "auc_lightgbm": cv["auc_lightgbm"].mean()}
    cv["auc_A_on_unlabeled_kegg"] = auc_kegg
    cv.to_csv(OUT / "model_cv.csv", index=False)
    print(f"genes {len(genes)}, positives {y.sum()}")
    print(f"out-of-fold AUROC on clinical labels: logistic {cv['auc_logistic'].iloc[-1]:.3f}, "
          f"lightgbm {cv['auc_lightgbm'].iloc[-1]:.3f}; A on KEGG genes not used as labels {auc_kegg:.3f}")
    print("top logistic coefficients:", coef.tail(6).round(2).to_dict())


if __name__ == "__main__":
    main()
