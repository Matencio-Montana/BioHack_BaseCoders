import sys
from pathlib import Path

import h5py
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from anndata.io import read_elem

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import MYELOID_LABELS, SUBSET_H5AD, TAB, bh, mwu_effect, savefig, savetab

MIN_DONORS = 10
ALPHA = 0.05

with h5py.File(SUBSET_H5AD, "r") as f:
    obs = read_elem(f["obs"])
donors = obs[["individual_id", "sanger_sample_id", "condition"]].astype(str).drop_duplicates("individual_id").set_index("individual_id")
# same rule as 20_fairness.py: series = sample-ID prefix; Healthy donors come almost only from OTARscRNA, CD donors from 5892STDY
donors["sample_series"] = donors["sanger_sample_id"].str.extract(r"^(\d+STDY|[A-Za-z_]+)")[0]

CONTRASTS = [
    ("Healthy_vs_CD_inflamed", "Healthy", "CD_inflamed", None),
    ("CD_uninflamed_vs_CD_inflamed", "CD_uninflamed", "CD_inflamed", None),
    ("CD_uninflamed_vs_CD_inflamed_5892STDY_only", "CD_uninflamed", "CD_inflamed", "5892STDY"),
]


def run_family(values: pd.DataFrame, family: str, unit_cols: list[str]) -> pd.DataFrame:
    rows = []
    for keys, sub in values.groupby(unit_cols, observed=True):
        keys = keys if isinstance(keys, tuple) else (keys,)
        cond = donors.loc[sub["individual_id"], "condition"].to_numpy()
        series = donors.loc[sub["individual_id"], "sample_series"].to_numpy()
        for name, a, b, only in CONTRASTS:
            m = np.ones(len(sub), bool) if only is None else series == only
            va, vb = sub["value"].to_numpy()[m & (cond == a)], sub["value"].to_numpy()[m & (cond == b)]
            if min(len(va), len(vb)) < MIN_DONORS:
                continue
            rows.append({"family": family, **dict(zip(unit_cols, keys)), "contrast": name, **mwu_effect(va, vb)})
    res = pd.DataFrame(rows)
    res["q"] = res.groupby("contrast")["p"].transform(lambda p: bh(p))
    return res


families = []

counts = pd.read_csv(TAB / "q3_donor_focus_counts.csv")
counts = counts[counts["n_myeloid"] >= 20]
comp = counts.melt(id_vars=["individual_id"], value_vars=MYELOID_LABELS, var_name="feature")
comp["value"] = comp["value"] / counts.set_index("individual_id").loc[comp["individual_id"], "n_myeloid"].to_numpy()
families.append(run_family(comp, "myeloid_composition", ["feature"]))

for comp_name in ["fibroblast", "myeloid"]:
    props = pd.read_csv(TAB / f"q3_{comp_name}_substate_donor_props.csv")
    long = props.drop(columns=["condition", "cohort"]).melt(id_vars=["individual_id"], var_name="feature")
    families.append(run_family(long, f"{comp_name}_substate", ["feature"]))

prog = pd.read_csv(TAB / "q3_progeny_scores.csv")
pathways = [c for c in prog.columns if c not in {"sample", "individual_id", "label", "n_cells", "condition", "cohort"}]
prog_long = prog.melt(id_vars=["individual_id", "label"], value_vars=pathways, var_name="feature")
families.append(run_family(prog_long, "progeny", ["label", "feature"]))

kt = pd.read_csv(TAB / "q4_known_targets_donor_means.csv")
kt = kt[kt["n_cells"] >= 10].rename(columns={"gene": "feature", "mean_lognorm": "value"})
families.append(run_family(kt[["individual_id", "label", "feature", "value"]], "known_targets", ["label", "feature"]))

res = pd.concat(families, ignore_index=True)
res["label"] = res["label"].fillna("")
savetab(res, "q2_confound_within_cd_tests")

wide = res.pivot_table(index=["family", "label", "feature"], columns="contrast", values=["rank_biserial", "q"])
wide.columns = [f"{v}__{c}" for v, c in wide.columns]
wide = wide.reset_index()
hv, cv, sv = ("Healthy_vs_CD_inflamed", "CD_uninflamed_vs_CD_inflamed", "CD_uninflamed_vs_CD_inflamed_5892STDY_only")

summary = []
for fam, g in wide.groupby("family"):
    hit = g[g[f"q__{hv}"] < ALPHA]
    both = hit.dropna(subset=[f"rank_biserial__{cv}"])
    same_sign = np.sign(both[f"rank_biserial__{hv}"]) == np.sign(both[f"rank_biserial__{cv}"])
    sig_within = same_sign & (both[f"q__{cv}"] < ALPHA)
    g2 = g.dropna(subset=[f"rank_biserial__{hv}", f"rank_biserial__{cv}"])
    summary.append({
        "family": fam,
        "n_tests_both_contrasts": len(g2),
        "spearman_r_H_vs_within_CD": g2[f"rank_biserial__{hv}"].corr(g2[f"rank_biserial__{cv}"], method="spearman"),
        "n_sig_healthy_vs_inflamed": len(hit),
        "of_which_testable_within_CD": len(both),
        "same_sign_within_CD": int(same_sign.sum()),
        "same_sign_and_q<0.05_within_CD": int(sig_within.sum()),
    })
summary = pd.DataFrame(summary)
print(summary.to_string(index=False))
savetab(summary, "q2_confound_within_cd_summary")

robust = wide[(wide[f"q__{hv}"] < ALPHA) & (wide[f"q__{cv}"] < ALPHA)
              & (np.sign(wide[f"rank_biserial__{hv}"]) == np.sign(wide[f"rank_biserial__{cv}"]))]
savetab(robust.sort_values(["family", f"rank_biserial__{cv}"], ascending=[True, False]), "q2_confound_robust_hits")

fams = summary["family"].tolist()
fig, axes = plt.subplots(1, len(fams), figsize=(4.2 * len(fams), 4.2), sharex=True, sharey=True)
for ax, fam in zip(np.atleast_1d(axes), fams):
    g = wide[wide["family"] == fam].dropna(subset=[f"rank_biserial__{hv}", f"rank_biserial__{cv}"])
    sig = (g[f"q__{cv}"] < ALPHA) & (g[f"q__{hv}"] < ALPHA)
    ax.scatter(g.loc[~sig, f"rank_biserial__{hv}"], g.loc[~sig, f"rank_biserial__{cv}"], s=12, c="0.7", label="not significant in both")
    ax.scatter(g.loc[sig, f"rank_biserial__{hv}"], g.loc[sig, f"rank_biserial__{cv}"], s=16, c="#C8463D", label="q<0.05 in both")
    ax.axhline(0, c="0.8", lw=0.8)
    ax.axvline(0, c="0.8", lw=0.8)
    ax.plot([-1, 1], [-1, 1], ls="--", c="0.6", lw=0.8)
    rho = summary.set_index("family").loc[fam, "spearman_r_H_vs_within_CD"]
    ax.set_title(f"{fam.replace('_', ' ')}\nSpearman rho = {rho:.2f}, n = {len(g)}", fontsize=10)
    ax.set_xlabel("effect: Healthy vs CD_inflamed\n(confounded with sample series)")
ax0 = np.atleast_1d(axes)[0]
ax0.set_ylabel("effect: CD_uninflamed vs CD_inflamed\n(same sample series, not confounded)")
ax0.legend(fontsize=8, loc="upper left")
fig.suptitle("Do Healthy-vs-inflamed effects survive a comparison inside CD donors? (rank-biserial r, donor level)", y=1.04)
savefig(fig, "q2_confound_within_cd_scatter")
