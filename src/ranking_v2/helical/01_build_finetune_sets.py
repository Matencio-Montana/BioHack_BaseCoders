import sys

import numpy as np
import pandas as pd

sys.path.insert(0, "src/ranking_v2/helical")
from common import DONOR, OBS_KEEP, OUT, cap_per_group, qc_obs, read_counts, var_table, write_counts_h5ad

SEED = 0
HOLDOUT_FRAC = 0.2
CAP = 50

OUT.mkdir(parents=True, exist_ok=True)
obs = qc_obs()
cd = obs[obs["condition"].isin(["CD_uninflamed", "CD_inflamed"])].copy()
cd["ft_label"] = cd["comp"] + "_" + cd["condition"].str.replace("CD_", "", regex=False)

conds = cd.groupby(DONOR)["condition"].agg(lambda s: "+".join(sorted(set(s))))
rng = np.random.default_rng(SEED)
held = []
for _, donors in conds.groupby(conds):
    d = rng.permutation(donors.index.to_numpy())
    held.extend(d[: int(round(len(d) * HOLDOUT_FRAC))])
held = set(held)

split = pd.DataFrame({"donor": conds.index, "conditions": conds.values})
split["split"] = np.where(split["donor"].isin(held), "heldout", "train")
split.to_csv(OUT / "donor_split.csv", index=False)
print(split.groupby(["split", "conditions"]).size())

var = var_table()
for name in ["train", "heldout"]:
    sub = cd[cd[DONOR].isin(held) == (name == "heldout")]
    sub = cap_per_group(sub, [DONOR, "ft_label"], CAP, SEED)
    X = read_counts(sub["row"].to_numpy())
    n = write_counts_h5ad(X, sub[OBS_KEEP + ["ft_label"]], var, OUT / f"ft_{name}.h5ad")
    print(name, n, "cells,", sub[DONOR].nunique(), "donors")
    print(sub["ft_label"].value_counts().to_string())
