"""
Build the feature table for the machine-learned data score (single-cell features only, no prior knowledge).

Needs the outputs of bio_hack.py in ~/biohack_out/: pseudobulk.pkl, pseudobulk_de.csv, all_components.csv
Run: ~/helical-env/bin/python ml_features.py      (then run ml_rank.py)
Output: ~/biohack_out/ml_features.csv  (19,579 genes x 78 columns)
"""
import os
import numpy as np
import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
# paths: repo-relative by default; override with BIOHACK_ATLAS / BIOHACK_OUT / BIOHACK_PRIOR
B = os.environ.get("BIOHACK_OUT", os.path.join(REPO, "results", "ml_score")) + os.sep
agg = pd.read_pickle(B + "pseudobulk.pkl")

# expression of every gene in each of the 57 atlas cell labels (log of mean CPM)
lab = np.log1p(agg["lab_mean_cpm"]).T                      # genes x 57 labels
lab.columns = ["expr_" + c.replace(" ", "_").replace("/", "_") for c in lab.columns]

# differential-expression statistics per cell group and contrast
de = pd.read_csv(B + "pseudobulk_de.csv")
de["key"] = de.group + "__" + de.contrast.str.replace("CD_inflamed_vs_", "vs_")
feat = []
for col in ["t", "lfc", "mean_logcpm_case"]:
    w = de.pivot_table(index="gene", columns="key", values=col)
    w.columns = [f"{col}__{c}" for c in w.columns]
    feat.append(w)
de_f = pd.concat(feat, axis=1)

# specificity, druggable-class flag, and the excluded flag (used to drop junk genes before training)
comp = pd.read_csv(B + "all_components.csv", index_col=0)
X = comp[["spec", "tractable", "excluded"]].join(de_f).join(lab)
X.index.name = "gene"
X.to_csv(B + "ml_features.csv")
print("features:", X.shape, "| DE feats:", de_f.shape[1], "| expression feats:", lab.shape[1])
