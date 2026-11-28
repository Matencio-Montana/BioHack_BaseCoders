import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import anndata as ad
import h5py
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.stats import chi2_contingency, kruskal
from scipy.stats.contingency import association

from common import BATCH_COLS, CONDITION_COLORS, CONDITIONS, FOCUS_LABELS, SEED, SUBSET_H5AD, bh, donor_table, savefig, savetab

COVARIATES = ["sex", "age_binned_10", "cohort", "atlas", "sample_series"] + BATCH_COLS
N_PERM = 2000
CONTRASTS = {"3 conditions": CONDITIONS, "Healthy vs CD_inflamed": ["Healthy", "CD_inflamed"]}
SHORT = {
    "Fibroblasts": "Fibroblasts", "Macrophages CD163-lo": "Mac CD163-lo", "Macrophages CD163-hi": "Mac CD163-hi",
    "Macrophages ITGA4+": "Mac ITGA4+", "Macrophages CCL3/4+ CXCL9/10+": "Mac CCL3/4+ CXCL9/10+",
    "Monocytes S100A8/9+": "Mono S100A8/9+", "Monocytes SOD2+": "Mono SOD2+",
}
LEVEL_COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647", "#b0b0b0"]


def load_obs() -> pd.DataFrame:
    with h5py.File(SUBSET_H5AD, "r") as f:
        obs = ad.io.read_elem(f["obs"])
    obs["individual_id"] = obs["individual_id"].astype(str)
    # sanger_sample_id prefix identifies the sample-tracking study, a proxy for the recruitment series
    obs["sample_series"] = obs["sanger_sample_id"].astype(str).str.extract(r"^(\d+STDY|[A-Za-z_]+)")[0]
    return obs


def chi2_stat(table: np.ndarray) -> float:
    expected = table.sum(1, keepdims=True) * table.sum(0, keepdims=True) / table.sum()
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.nansum((table - expected) ** 2 / expected)


def bias_corrected_v(chi2: float, n: int, r: int, k: int) -> float:
    # Bergsma (2013): plain Cramer's V is inflated for many-level covariates on few donors
    phi2 = max(0.0, chi2 / n - (k - 1) * (r - 1) / (n - 1))
    rc, kc = r - (r - 1) ** 2 / (n - 1), k - (k - 1) ** 2 / (n - 1)
    return np.sqrt(phi2 / max(1e-12, min(kc - 1, rc - 1)))


def association_tests(donors: pd.DataFrame) -> pd.DataFrame:
    rng = np.random.default_rng(SEED)
    rows = []
    for contrast, conds in CONTRASTS.items():
        sub = donors[donors["condition"].isin(conds)]
        y = pd.Categorical(sub["condition"].astype(str), categories=conds).codes
        for cov in COVARIATES:
            x_codes, levels = pd.factorize(sub[cov].astype(str))
            table = np.zeros((len(levels), len(conds)))
            np.add.at(table, (x_codes, y), 1)
            chi2, p, dof, _ = chi2_contingency(table)
            n = len(sub)
            perm = np.empty(N_PERM)
            for i in range(N_PERM):
                t = np.zeros_like(table)
                np.add.at(t, (x_codes, rng.permutation(y)), 1)
                perm[i] = chi2_stat(t)
            rows.append({
                "contrast": contrast, "covariate": cov, "n_donors": n, "n_levels": len(levels),
                "n_donors_NA": int((sub[cov].astype(str) == "NA").sum()),
                "n_levels_lt5_donors": int((table.sum(1) < 5).sum()),
                "chi2": chi2, "dof": dof, "p_chi2": p, "p_perm": (1 + (perm >= chi2).sum()) / (1 + N_PERM),
                "cramers_v": association(table.astype(int), method="cramer"),
                "cramers_v_bias_corrected": bias_corrected_v(chi2, n, len(levels), len(conds)),
            })
    out = pd.DataFrame(rows)
    out["q_perm_bh"] = np.concatenate([bh(g["p_perm"]) for _, g in out.groupby("contrast", sort=False)])
    return out


def crosstabs(donors: pd.DataFrame) -> pd.DataFrame:
    parts = []
    for cov in COVARIATES:
        ct = pd.crosstab(donors[cov].astype(str), donors["condition"]).reindex(columns=CONDITIONS, fill_value=0)
        ct["total"] = ct.sum(axis=1)
        ct = ct.sort_values("total", ascending=False).reset_index().rename(columns={cov: "level"})
        ct.insert(0, "covariate", cov)
        parts.append(ct)
    return pd.concat(parts, ignore_index=True)


def coverage(obs: pd.DataFrame, donors: pd.DataFrame) -> pd.DataFrame:
    foc = obs[obs["is_focus"].to_numpy()]
    counts = foc.groupby(["individual_id", "label"], observed=True).size().unstack(fill_value=0).reindex(columns=FOCUS_LABELS, fill_value=0)
    counts = counts.reindex(donors.index, fill_value=0)
    rows = []
    for cohort in ["All", "Discovery", "Replication"]:
        for cond in CONDITIONS:
            mask = (donors["condition"] == cond) & ((donors["cohort"] == cohort) if cohort != "All" else True)
            c = counts[mask.to_numpy()]
            for lab in FOCUS_LABELS:
                v = c[lab].to_numpy()
                share = np.sort(v)[::-1] / max(v.sum(), 1)
                rows.append({
                    "cohort": cohort, "condition": cond, "label": lab, "n_donors_in_group": len(v), "n_cells": int(v.sum()),
                    "donors_ge1": int((v >= 1).sum()), "donors_ge10": int((v >= 10).sum()), "donors_ge20": int((v >= 20).sum()),
                    "median_cells_per_donor": float(np.median(v)), "top1_donor_share": share[0], "top5_donor_share": share[:5].sum(),
                    "effective_n_donors": 1 / np.sum(share ** 2) if v.sum() else 0.0,
                })
    out = pd.DataFrame(rows)
    out["flag_lt10_donors_ge10cells"] = out["donors_ge10"] < 10
    return out


def plot_cramers(assoc: pd.DataFrame):
    fig, axes = plt.subplots(1, 2, figsize=(15, 6), sharey=True)
    order = assoc[assoc["contrast"] == "3 conditions"].sort_values("cramers_v_bias_corrected")["covariate"].tolist()
    for ax, (contrast, sub) in zip(axes, assoc.groupby("contrast", sort=False)):
        sub = sub.set_index("covariate").reindex(order)
        y = np.arange(len(order))
        ax.barh(y + 0.2, sub["cramers_v"], height=0.38, color="#b0b0b0", label="Cramer's V (raw)")
        ax.barh(y - 0.2, sub["cramers_v_bias_corrected"], height=0.38, color="#257de0", label="Cramer's V (bias-corrected)")
        for yi, (_, r) in zip(y, sub.iterrows()):
            star = "***" if r["q_perm_bh"] < 0.001 else "**" if r["q_perm_bh"] < 0.01 else "*" if r["q_perm_bh"] < 0.05 else "ns"
            ax.text(max(r["cramers_v"], r["cramers_v_bias_corrected"]) + 0.01, yi, f"{star}  ({r['n_levels']} levels, {r['n_donors_NA']} NA)", va="center", fontsize=8)
        ax.set_yticks(y, order)
        ax.set_xlim(0, 1.15)
        ax.set_xlabel("Cramer's V (0 = independent of condition, 1 = fully determined)")
        ax.set_title(f"{contrast} (n={int(sub['n_donors'].iloc[0])} donors)")
        ax.legend(loc="lower right", fontsize=8)
    fig.suptitle("Donor-level association of covariates with condition (permutation chi-square, BH; * q<0.05, ** q<0.01, *** q<0.001)", y=1.02)
    savefig(fig, "q2_covariate_cramers_v")


def plot_composition(donors: pd.DataFrame, assoc: pd.DataFrame, n_top: int = 6):
    top = assoc[assoc["contrast"] == "3 conditions"].sort_values("cramers_v_bias_corrected", ascending=False)["covariate"].head(n_top).tolist()
    fig, axes = plt.subplots(2, 3, figsize=(17, 9))
    for ax, cov in zip(axes.ravel(), top):
        x = donors[cov].astype(str)
        keep = x.value_counts().index[:8]
        x = x.where(x.isin(keep), "other")
        ct = pd.crosstab(donors["condition"], x).reindex(index=CONDITIONS)
        ct = ct[[c for c in x.value_counts().index if c != "other"] + (["other"] if "other" in x.values else [])]
        frac = ct.div(ct.sum(axis=1), axis=0)
        left = np.zeros(len(frac))
        for i, lv in enumerate(frac.columns):
            color = LEVEL_COLORS[-1] if lv == "other" else LEVEL_COLORS[i % (len(LEVEL_COLORS) - 1)]
            ax.barh(range(len(frac)), frac[lv], left=left, color=color, edgecolor="white", lw=1, label=f"{lv} (n={int(ct[lv].sum())})")
            left += frac[lv].to_numpy()
        v = assoc[(assoc["contrast"] == "3 conditions") & (assoc["covariate"] == cov)].iloc[0]
        ax.set_yticks(range(len(frac)), [f"{c}\n(n={int(ct.loc[c].sum())})" for c in CONDITIONS])
        ax.set_xlim(0, 1)
        ax.set_xlabel("Fraction of donors")
        ax.set_title(f"{cov}: V={v['cramers_v']:.2f} (bias-corr. {v['cramers_v_bias_corrected']:.2f})", fontsize=10)
        ax.legend(fontsize=7, bbox_to_anchor=(1.0, 1.0), loc="upper left", frameon=False)
    fig.suptitle("Donor composition of each condition for the covariates most associated with condition (top 8 levels, rest = other)", y=1.01)
    fig.tight_layout()
    savefig(fig, "q2_condition_composition_top_covariates")


def plot_coverage(cov: pd.DataFrame):
    fig, axes = plt.subplots(1, 3, figsize=(18, 5.5), sharey=True, gridspec_kw={"wspace": 0.08})
    for ax, cohort in zip(axes, ["All", "Discovery", "Replication"]):
        sub = cov[cov["cohort"] == cohort]
        mat = sub.pivot(index="label", columns="condition", values="donors_ge10").reindex(index=FOCUS_LABELS, columns=CONDITIONS)
        tot = sub.groupby("condition")["n_donors_in_group"].first().reindex(CONDITIONS)
        ge20 = sub.pivot(index="label", columns="condition", values="donors_ge20").reindex(index=FOCUS_LABELS, columns=CONDITIONS)
        annot = mat.astype(int).astype(str) + " / " + ge20.astype(int).astype(str)
        sns.heatmap(mat, annot=annot, fmt="", cmap="Blues", vmin=0, vmax=120, ax=ax, cbar=ax is axes[-1],
                    cbar_kws={"label": "donors with >=10 cells"}, annot_kws={"fontsize": 9}, linewidths=1, linecolor="white")
        for i, lab in enumerate(FOCUS_LABELS):
            for j, c in enumerate(CONDITIONS):
                if mat.loc[lab, c] < 10:
                    ax.add_patch(plt.Rectangle((j, i), 1, 1, fill=False, edgecolor="#ec4647", lw=2))
        ax.set_xticklabels([f"{c}\n({int(tot[c])} donors)" for c in CONDITIONS], rotation=0, fontsize=9)
        ax.set_xlabel("")
        ax.set_ylabel("")
        ax.set_title(f"Cohort: {cohort}")
    axes[0].set_yticklabels([SHORT[l] for l in FOCUS_LABELS], rotation=0)
    fig.suptitle("Donor coverage per focus cell type and condition: donors with >=10 cells / >=20 cells (red box: <10 donors with >=10 cells)", y=1.03)
    savefig(fig, "q2_donor_coverage_heatmap")


def plot_cells_per_donor(obs: pd.DataFrame, donors: pd.DataFrame):
    foc = obs[obs["is_focus"].to_numpy()]
    n = foc.groupby("individual_id").size().reindex(donors.index, fill_value=0)
    df = pd.DataFrame({"n_focus_cells": n.clip(lower=1), "condition": donors["condition"]})
    fig, ax = plt.subplots(figsize=(7, 4.5))
    sns.boxplot(data=df, x="condition", y="n_focus_cells", order=CONDITIONS, hue="condition", palette=CONDITION_COLORS, showfliers=False,
                boxprops={"alpha": 0.4}, log_scale=True, legend=False, dodge=False, ax=ax)
    sns.stripplot(data=df, x="condition", y="n_focus_cells", order=CONDITIONS, hue="condition", palette=CONDITION_COLORS, size=3, jitter=0.25, legend=False, dodge=False, ax=ax)
    med = df.groupby("condition", observed=True)["n_focus_cells"].median()
    ax.set_xticks(range(3), [f"{c}\n(n={int((df['condition'] == c).sum())}, median {med[c]:.0f})" for c in CONDITIONS])
    ax.set_xlabel("")
    ax.set_ylabel("Focus cells per donor (log)")
    ax.set_title("CD donors contribute far more focus cells per biopsy than Healthy donors")
    savefig(fig, "q2_focus_cells_per_donor")


def main():
    obs = load_obs()
    donors = donor_table(obs)
    donors["sample_series"] = obs.drop_duplicates("individual_id").set_index("individual_id")["sample_series"].reindex(donors.index)
    print(donors["condition"].value_counts())

    assoc = association_tests(donors)
    savetab(assoc, "q2_covariate_association")
    savetab(crosstabs(donors), "q2_covariate_crosstabs")
    ages = [donors.loc[donors["condition"] == c, "age_binned_10"].astype(float) for c in CONDITIONS]
    h, p = kruskal(*ages)
    age_tab = pd.DataFrame({"condition": CONDITIONS, "n_donors": [len(a) for a in ages], "median_age_bin": [a.median() for a in ages], "mean_age_bin": [a.mean() for a in ages]})
    age_tab["kruskal_H"], age_tab["kruskal_p"] = h, p
    savetab(age_tab, "q2_age_by_condition")
    plot_cramers(assoc)
    plot_composition(donors, assoc)

    cov = coverage(obs, donors)
    savetab(cov, "q2_donor_coverage")
    plot_coverage(cov)
    plot_cells_per_donor(obs, donors)

    pd.set_option("display.width", 220)
    pd.set_option("display.max_columns", 30)
    print(assoc.round(4).to_string())
    print(age_tab.round(3).to_string())
    print(cov[cov["cohort"] == "All"].round(3).to_string())
    print(cov[cov["flag_lt10_donors_ge10cells"]][["cohort", "condition", "label", "donors_ge10", "donors_ge20"]].to_string())


if __name__ == "__main__":
    main()
