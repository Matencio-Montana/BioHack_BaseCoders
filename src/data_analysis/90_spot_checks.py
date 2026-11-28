import sys
from pathlib import Path

import anndata as ad
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import FOCUS_LABELS, MYELOID_LABELS, RAW_H5AD, TAB, savetab

raw = ad.read_h5ad(RAW_H5AD, backed="r")
obs = raw.obs[["individual_id", "condition", "label"]].astype(str)
raw.file.close()

checks = []


def check(name, expected, got):
    checks.append({"check": name, "expected_from_raw_obs": expected, "in_tables": got, "match": str(expected) == str(got)})


donors = obs.drop_duplicates("individual_id")["condition"].value_counts()
cov = pd.read_csv(TAB / "q2_donor_coverage.csv")
cov_all = cov[cov["cohort"] == "All"]
for cond in ["Healthy", "CD_uninflamed", "CD_inflamed"]:
    check(f"donors {cond}", donors[cond], cov_all.loc[cov_all["condition"] == cond, "n_donors_in_group"].iloc[0])

cells = obs[obs["label"].isin(FOCUS_LABELS)].groupby(["label", "condition"]).size()
for lab in ["Monocytes S100A8/9+", "Fibroblasts", "Macrophages CCL3/4+ CXCL9/10+"]:
    for cond in ["Healthy", "CD_inflamed"]:
        got = cov_all.loc[(cov_all["label"] == lab) & (cov_all["condition"] == cond), "n_cells"].iloc[0]
        check(f"cells {lab} / {cond}", cells[(lab, cond)], got)

per_donor = obs[obs["label"].isin(MYELOID_LABELS)].groupby("individual_id").size()
cond_of = obs.drop_duplicates("individual_id").set_index("individual_id")["condition"]
ge20 = cond_of[per_donor[per_donor >= 20].index].value_counts()
comp = pd.read_csv(TAB / "q3_composition_tests.csv")
row = comp[(comp["family"] == "myeloid_proportion") & (comp["cohort"] == "All") & (comp["group_b"] == "CD_inflamed")].iloc[0]
check("donors >=20 myeloid, Healthy (composition test)", ge20["Healthy"], int(row["n_a"]))
check("donors >=20 myeloid, CD_inflamed (composition test)", ge20["CD_inflamed"], int(row["n_b"]))

hc = obs[(obs["label"] == "Fibroblasts")].groupby("individual_id").size()
q4 = pd.read_csv(TAB / "q4_known_targets_donor_tests.csv")
osmr = q4[(q4["gene"] == "OSMR") & (q4["label"] == "Fibroblasts") & (q4["contrast"] == "CD_inflamed_vs_Healthy") & (q4["cohort"] == "all")]
ge10 = cond_of[hc[hc >= 10].index].value_counts()
check("donors >=10 fibroblasts, Healthy (OSMR test)", ge10["Healthy"], int(osmr["n_donors_healthy"].iloc[0]))
check("donors >=10 fibroblasts, CD_inflamed (OSMR test)", ge10["CD_inflamed"], int(osmr["n_donors_cd"].iloc[0]))

res = pd.DataFrame(checks)
print(res.to_string(index=False))
savetab(res, "q0_spot_checks")
sys.exit(0 if res["match"].all() else 1)
