import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import anndata as ad
import h5py
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from common import (
    CONDITION_COLORS,
    CONDITIONS,
    MYELOID_LABELS,
    SEED,
    SUBSET_H5AD,
    bh,
    donor_table,
    mwu_effect,
    savefig,
    savetab,
)

MIN_MYELOID = 20
COMPARISONS = [("Healthy", "CD_inflamed"), ("Healthy", "CD_uninflamed"), ("CD_uninflamed", "CD_inflamed")]


def load_obs() -> pd.DataFrame:
    with h5py.File(SUBSET_H5AD, "r") as f:
        obs = ad.io.read_elem(f["obs"])
    obs = obs[obs["is_focus"].to_numpy()].copy()
    for c in ["individual_id", "label", "condition", "cohort"]:
        obs[c] = obs[c].astype(str)
    return obs


def test_table(values: pd.DataFrame, donors: pd.DataFrame, features: list[str], family: str) -> pd.DataFrame:
    rows = []
    for cohort in ["All", "Discovery", "Replication"]:
        d = donors if cohort == "All" else donors[donors["cohort"] == cohort]
        for a, b in COMPARISONS:
            ia = d.index[d["condition"] == a].intersection(values.index)
            ib = d.index[d["condition"] == b].intersection(values.index)
            for feat in features:
                r = mwu_effect(values.loc[ia, feat], values.loc[ib, feat])
                rows.append({"family": family, "feature": feat, "cohort": cohort, "group_a": a, "group_b": b,
                             "median_a": values.loc[ia, feat].median(), "median_b": values.loc[ib, feat].median(), **r})
    res = pd.DataFrame(rows)
    res["q"] = np.nan
    for _, idx in res.groupby(["cohort", "group_a", "group_b"]).groups.items():
        res.loc[idx, "q"] = bh(res.loc[idx, "p"])
    return res


def box_strip(ax, values, donors, feat, ylabel):
    rng = np.random.default_rng(SEED)
    data = []
    for i, cond in enumerate(CONDITIONS):
        v = values.loc[donors.index[donors["condition"] == cond].intersection(values.index), feat].dropna()
        data.append(v.to_numpy())
        ax.scatter(i + rng.uniform(-0.18, 0.18, len(v)), v, s=8, alpha=0.6, color=CONDITION_COLORS[cond], lw=0)
    ax.boxplot(data, positions=range(3), widths=0.55, showfliers=False,
               medianprops={"color": "black"}, boxprops={"color": "0.3"})
    ax.set_xticks(range(3), [f"{c}\n(n={len(x)})" for c, x in zip(CONDITIONS, data)], fontsize=8)
    ax.set_title(feat, fontsize=10)
    ax.set_ylabel(ylabel)


def annotate(ax, res, feat):
    sub = res[(res["feature"] == feat) & (res["cohort"] == "All")].set_index(["group_a", "group_b"])
    txt = []
    for a, b, short in [("Healthy", "CD_inflamed", "H vs Infl"), ("Healthy", "CD_uninflamed", "H vs Uninfl")]:
        r = sub.loc[(a, b)]
        txt.append(f"{short}: r={r['rank_biserial']:+.2f}, q={r['q']:.1g}")
    ax.text(0.02, 0.98, "\n".join(txt), transform=ax.transAxes, va="top", fontsize=7,
            bbox={"facecolor": "white", "alpha": 0.8, "lw": 0})


def main():
    obs = load_obs()
    donors = donor_table(obs)
    counts = pd.crosstab(obs["individual_id"], obs["label"]).reindex(index=donors.index, fill_value=0)
    for lab in MYELOID_LABELS + ["Fibroblasts"]:
        if lab not in counts:
            counts[lab] = 0
    n_myeloid = counts[MYELOID_LABELS].sum(axis=1)
    n_fibro = counts["Fibroblasts"]

    donor_counts = counts[["Fibroblasts"] + MYELOID_LABELS].copy()
    donor_counts["n_myeloid"] = n_myeloid
    donor_counts = donor_counts.join(donors[["condition", "cohort"]])
    savetab(donor_counts.reset_index(), "q3_donor_focus_counts")

    keep = n_myeloid >= MIN_MYELOID
    myeloid_prop = counts.loc[keep, MYELOID_LABELS].div(n_myeloid[keep], axis=0)
    res_my = test_table(myeloid_prop, donors, MYELOID_LABELS, "myeloid_proportion")

    fib = pd.DataFrame({"fibroblast_count": n_fibro,
                        "fibroblast_fraction_of_focus": n_fibro / (n_fibro + n_myeloid).replace(0, np.nan)})
    res_fib = test_table(fib, donors, list(fib.columns), "fibroblast_indicative")
    res = pd.concat([res_my, res_fib], ignore_index=True)
    savetab(res, "q3_composition_tests")

    print("Donors with >=20 myeloid cells:", donors.loc[keep[keep].index, "condition"].value_counts().to_dict())
    print(res[res["cohort"] == "All"][["feature", "group_a", "group_b", "n_a", "n_b", "median_a", "median_b",
                                        "rank_biserial", "q"]].round(3).to_string())

    fig, axes = plt.subplots(2, 3, figsize=(13, 8))
    for ax, lab in zip(axes.ravel(), MYELOID_LABELS):
        box_strip(ax, myeloid_prop, donors, lab, "fraction of donor's myeloid cells")
        annotate(ax, res_my, lab)
    fig.suptitle(f"Myeloid composition per donor (donors with >= {MIN_MYELOID} myeloid cells); "
                 "r = rank-biserial, q = BH across 6 labels", fontsize=11)
    fig.tight_layout()
    savefig(fig, "q3_myeloid_composition_box")

    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2))
    for ax, feat, yl in zip(axes, fib.columns, ["fibroblast cells per donor", "fibroblasts / (fibroblasts + myeloid)"]):
        box_strip(ax, fib, donors, feat, yl)
        annotate(ax, res_fib, feat)
    axes[0].set_yscale("symlog", linthresh=10)
    axes[0].set_ylim(bottom=0)
    axes[0].set_title("fibroblast count per donor")
    axes[1].set_title("fibroblast share of donor's focus cells")
    fig.suptitle("Fibroblasts per donor (INDICATIVE only: no clean denominator, see summary)", fontsize=11)
    fig.tight_layout()
    savefig(fig, "q3_fibroblast_abundance_box")

    mean_comp = myeloid_prop.join(donors["condition"]).groupby("condition", observed=True)[MYELOID_LABELS].mean()
    mean_comp = mean_comp.reindex(CONDITIONS)
    savetab(mean_comp.reset_index(), "q3_myeloid_mean_composition")
    fig, ax = plt.subplots(figsize=(7, 4.5))
    colors = plt.get_cmap("tab10").colors
    bottom = np.zeros(len(CONDITIONS))
    for lab, col in zip(MYELOID_LABELS, colors):
        ax.bar(CONDITIONS, mean_comp[lab], bottom=bottom, color=col, label=lab, width=0.6)
        bottom += mean_comp[lab].to_numpy()
    n_per = donors.loc[keep[keep].index, "condition"].value_counts()
    ax.set_xticks(range(3), [f"{c}\n(n={n_per.get(c, 0)} donors)" for c in CONDITIONS])
    ax.set_ylabel("mean fraction of donor's myeloid cells")
    ax.set_title("Mean myeloid composition per condition (donor-averaged)")
    ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=8, frameon=False)
    savefig(fig, "q3_myeloid_composition_stacked")

    rep = res_my[res_my["group_a"] == "Healthy"].pivot_table(index=["feature", "group_b"], columns="cohort",
                                                              values="rank_biserial").reset_index()
    savetab(rep, "q3_composition_replication")
    fig, ax = plt.subplots(figsize=(5.5, 5))
    for gb, mk in [("CD_inflamed", "o"), ("CD_uninflamed", "s")]:
        s = rep[rep["group_b"] == gb]
        ax.scatter(s["Discovery"], s["Replication"], marker=mk, s=40, label=f"Healthy vs {gb}")
        for _, r in s.iterrows():
            ax.annotate(r["feature"].replace("Macrophages", "Mac").replace("Monocytes", "Mono"),
                        (r["Discovery"], r["Replication"]), fontsize=7, xytext=(3, 3), textcoords="offset points")
    ax.axhline(0, color="0.7", lw=0.8)
    ax.axvline(0, color="0.7", lw=0.8)
    ax.plot([-1, 1], [-1, 1], ls="--", color="0.6", lw=0.8)
    ax.set_xlim(-1, 1)
    ax.set_ylim(-1, 1)
    ax.set_xlabel("rank-biserial, Discovery cohort")
    ax.set_ylabel("rank-biserial, Replication cohort")
    ax.set_title("Myeloid composition shifts: cohort replication")
    ax.legend(fontsize=8, frameon=False, loc="lower right")
    savefig(fig, "q3_composition_replication")


if __name__ == "__main__":
    main()
