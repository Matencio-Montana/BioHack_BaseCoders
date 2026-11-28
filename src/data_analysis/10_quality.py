import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import anndata as ad
import h5py
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.stats import kruskal

from common import CONDITION_COLORS, CONDITIONS, FOCUS_LABELS, SUBSET_H5AD, bh, mwu_effect, savefig, savetab

METRICS = ["total_counts", "n_genes_by_counts", "pct_counts_mt", "pct_counts_ribo"]
METRIC_NAMES = {
    "total_counts": "Total UMI counts",
    "n_genes_by_counts": "Genes detected",
    "pct_counts_mt": "% mitochondrial reads",
    "pct_counts_ribo": "% ribosomal reads",
    "frac_fail_light_qc": "Fraction failing light QC",
}
LOG_METRICS = {"total_counts", "n_genes_by_counts"}
SHORT = {
    "Fibroblasts": "Fibroblasts",
    "Macrophages CD163-lo": "Mac CD163-lo",
    "Macrophages CD163-hi": "Mac CD163-hi",
    "Macrophages ITGA4+": "Mac ITGA4+",
    "Macrophages CCL3/4+ CXCL9/10+": "Mac CCL3/4+\nCXCL9/10+",
    "Monocytes S100A8/9+": "Mono S100A8/9+",
    "Monocytes SOD2+": "Mono SOD2+",
}
ADJ_LABEL = "All focus (label-adjusted)"
# Light filter: monocytes are naturally RNA-poor, so a gene floor above ~200 would cut real cells; 25% mito tolerates
# metabolically active resident macrophages while removing likely broken cells.
LIGHT_QC_MIN_GENES = 200
LIGHT_QC_MAX_PCT_MT = 25.0
THRESHOLDS = {
    "genes_lt_200": ("n_genes_by_counts", "<", 200),
    "genes_lt_500": ("n_genes_by_counts", "<", 500),
    "counts_lt_500": ("total_counts", "<", 500),
    "mt_gt_10": ("pct_counts_mt", ">", 10),
    "mt_gt_20": ("pct_counts_mt", ">", 20),
    "mt_gt_25": ("pct_counts_mt", ">", 25),
    "mt_gt_50": ("pct_counts_mt", ">", 50),
}
MIN_CELLS = 10
COMPARISONS = [("Healthy", "CD_inflamed"), ("Healthy", "CD_uninflamed")]
BATCH_FOR_QC = ["bead_version", "chip_version", "cohort", "atlas", "sample_series"]


def load_focus_obs() -> pd.DataFrame:
    with h5py.File(SUBSET_H5AD, "r") as f:
        obs = ad.io.read_elem(f["obs"])
    obs = obs[obs["is_focus"].to_numpy()].copy()
    obs["label"] = pd.Categorical(obs["label"].astype(str), categories=FOCUS_LABELS)
    obs["condition"] = pd.Categorical(obs["condition"].astype(str), categories=CONDITIONS)
    obs["individual_id"] = obs["individual_id"].astype(str)
    # sanger_sample_id prefix identifies the sample-tracking study, a proxy for the recruitment series
    obs["sample_series"] = obs["sanger_sample_id"].astype(str).str.extract(r"^(\d+STDY|[A-Za-z_]+)")[0]
    obs["pass_light_qc"] = (obs["n_genes_by_counts"] >= LIGHT_QC_MIN_GENES) & (obs["pct_counts_mt"] <= LIGHT_QC_MAX_PCT_MT)
    obs["frac_fail_light_qc"] = (~obs["pass_light_qc"]).astype(float)
    for m in METRICS:
        x = np.log10(obs[m].clip(lower=1)) if m in LOG_METRICS else obs[m].astype(float)
        obs[f"{m}_adj"] = x - x.groupby(obs["label"], observed=True).transform("median")
    return obs


def describe_groups(obs: pd.DataFrame) -> pd.DataFrame:
    qs = [0.001, 0.01, 0.05, 0.5, 0.95, 0.99, 0.999]
    groups = [("All focus", "All", obs)]
    groups += [(lab, "All", g) for lab, g in obs.groupby("label", observed=True)]
    groups += [("All focus", cond, g) for cond, g in obs.groupby("condition", observed=True)]
    groups += [(lab, cond, g) for (lab, cond), g in obs.groupby(["label", "condition"], observed=True)]
    rows = []
    for metric in METRICS:
        for lab, cond, g in groups:
            s = g[metric].astype(float)
            q = s.quantile(qs)
            row = {"metric": metric, "label": lab, "condition": cond, "n_cells": len(s), "n_donors": g["individual_id"].nunique(), "min": s.min()}
            row.update({f"p{100 * k:g}": v for k, v in q.items()})
            row["max"] = s.max()
            rows.append(row)
    return pd.DataFrame(rows)


def threshold_fail_rates(obs: pd.DataFrame) -> pd.DataFrame:
    flags = pd.DataFrame({name: (obs[col] < thr) if op == "<" else (obs[col] > thr) for name, (col, op, thr) in THRESHOLDS.items()})
    flags["fail_light_qc"] = ~obs["pass_light_qc"]
    rows = []
    keys = [("All focus", "All", np.ones(len(obs), bool))]
    keys += [(lab, "All", (obs["label"] == lab).to_numpy()) for lab in FOCUS_LABELS]
    keys += [("All focus", c, (obs["condition"] == c).to_numpy()) for c in CONDITIONS]
    keys += [(lab, c, ((obs["label"] == lab) & (obs["condition"] == c)).to_numpy()) for lab in FOCUS_LABELS for c in CONDITIONS]
    for lab, cond, mask in keys:
        row = {"label": lab, "condition": cond, "n_cells": int(mask.sum())}
        for name in flags.columns:
            row[f"n_{name}"] = int(flags.loc[mask, name].sum())
            row[f"pct_{name}"] = 100 * flags.loc[mask, name].mean()
        rows.append(row)
    return pd.DataFrame(rows)


def donor_label_medians(obs: pd.DataFrame) -> pd.DataFrame:
    cols = METRICS + ["frac_fail_light_qc"]
    agg = {m: (m, "median") for m in METRICS}
    agg["frac_fail_light_qc"] = ("frac_fail_light_qc", "mean")
    agg["n_cells"] = ("label", "size")
    per_label = obs.groupby(["individual_id", "label"], observed=True).agg(**agg).reset_index()
    adj = obs.groupby("individual_id", observed=True).agg(
        **{m: (f"{m}_adj", "median") for m in METRICS}, frac_fail_light_qc=("frac_fail_light_qc", "mean"), n_cells=("label", "size")
    ).reset_index()
    adj["label"] = ADJ_LABEL
    out = pd.concat([per_label, adj[per_label.columns]], ignore_index=True)
    cond = obs.drop_duplicates("individual_id").set_index("individual_id")["condition"]
    out["condition"] = pd.Categorical(out["individual_id"].map(cond).astype(str), categories=CONDITIONS)
    out["label"] = out["label"].astype(str)
    return out[out["n_cells"] >= MIN_CELLS][["individual_id", "condition", "label", "n_cells"] + cols]


def natural_effect(metric: str, label: str, med_a: float, med_b: float) -> tuple[str, float]:
    if label == ADJ_LABEL and metric in LOG_METRICS:
        return "ratio_b_over_a", 10 ** (med_b - med_a)
    if metric in LOG_METRICS:
        return "ratio_b_over_a", med_b / med_a
    return "diff_b_minus_a", med_b - med_a


def donor_tests(dm: pd.DataFrame) -> pd.DataFrame:
    rows = []
    labels = FOCUS_LABELS + [ADJ_LABEL]
    for a, b in COMPARISONS:
        block = []
        for lab in labels:
            sub = dm[dm["label"] == lab]
            for metric in METRICS + ["frac_fail_light_qc"]:
                xa = sub.loc[sub["condition"] == a, metric]
                xb = sub.loc[sub["condition"] == b, metric]
                res = mwu_effect(xa, xb)
                kind, eff = natural_effect(metric, lab, xa.median(), xb.median())
                block.append({"comparison": f"{b} vs {a}", "label": lab, "metric": metric, **res,
                              "median_a": xa.median(), "median_b": xb.median(), "effect_kind": kind, "effect_natural": eff})
        block = pd.DataFrame(block)
        block["q_bh"] = bh(block["p"])
        rows.append(block)
    out = pd.concat(rows, ignore_index=True)
    out["abs_r_class"] = pd.cut(out["rank_biserial"].abs(), [0, 0.1, 0.3, 0.5, 1.01], labels=["negligible", "small", "medium", "large"], right=False)
    return out


def donor_overview(obs: pd.DataFrame) -> pd.DataFrame:
    g = obs.groupby("individual_id", observed=True)
    d = g.agg(
        condition=("condition", "first"), cohort=("cohort", "first"), sex=("sex", "first"), sample_series=("sample_series", "first"),
        bead_version=("bead_version", "first"), chip_version=("chip_version", "first"), atlas=("atlas", "first"),
        n_focus_cells=("label", "size"), median_total_counts=("total_counts", "median"), median_n_genes=("n_genes_by_counts", "median"),
        median_pct_mt=("pct_counts_mt", "median"), median_pct_ribo=("pct_counts_ribo", "median"),
        adj_log10_counts=("total_counts_adj", "median"), adj_log10_genes=("n_genes_by_counts_adj", "median"),
        adj_pct_mt=("pct_counts_mt_adj", "median"), frac_fail_light_qc=("frac_fail_light_qc", "mean"),
    )
    d["genes_ratio_vs_typical"] = 10 ** d["adj_log10_genes"]
    d["counts_ratio_vs_typical"] = 10 ** d["adj_log10_counts"]
    for lab in FOCUS_LABELS:
        d[f"n_{lab}"] = obs[obs["label"] == lab].groupby("individual_id").size().reindex(d.index).fillna(0).astype(int)
    d["condition"] = pd.Categorical(d["condition"].astype(str), categories=CONDITIONS)
    return d


def iqr_fences(x: pd.Series) -> tuple[float, float]:
    q1, q3 = x.quantile([0.25, 0.75])
    return q1 - 1.5 * (q3 - q1), q3 + 1.5 * (q3 - q1)


def flag_outliers(d: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    enough = d["n_focus_cells"] >= MIN_CELLS
    fences = {
        "log10_n_focus_cells": iqr_fences(np.log10(d["n_focus_cells"])),
        "adj_log10_genes": iqr_fences(d.loc[enough, "adj_log10_genes"]),
        "adj_log10_counts": iqr_fences(d.loc[enough, "adj_log10_counts"]),
        "adj_pct_mt": iqr_fences(d.loc[enough, "adj_pct_mt"]),
    }
    reasons = pd.DataFrame(index=d.index)
    reasons["few_focus_cells"] = np.log10(d["n_focus_cells"]) < fences["log10_n_focus_cells"][0]
    reasons["low_genes"] = enough & (d["adj_log10_genes"] < fences["adj_log10_genes"][0])
    reasons["low_counts"] = enough & (d["adj_log10_counts"] < fences["adj_log10_counts"][0])
    reasons["high_mt"] = enough & (d["adj_pct_mt"] > fences["adj_pct_mt"][1])
    d = d.copy()
    d["outlier_reasons"] = reasons.apply(lambda r: ";".join(r.index[r.to_numpy()]), axis=1)
    d["is_outlier"] = d["outlier_reasons"] != ""
    return d, fences


def quality_vs_batch(d: pd.DataFrame) -> pd.DataFrame:
    rows = []
    enough = d[d["n_focus_cells"] >= MIN_CELLS]
    for subset_name, sub in [("all donors", enough), ("Healthy only", enough[enough["condition"] == "Healthy"]), ("CD only", enough[enough["condition"] != "Healthy"])]:
        for col in BATCH_FOR_QC:
            for metric in ["adj_log10_genes", "adj_pct_mt"]:
                levels = sub[col].astype(str).value_counts()
                levels = levels[levels >= 3].index
                groups = [sub.loc[sub[col].astype(str) == lv, metric].to_numpy() for lv in levels]
                if len(groups) < 2:
                    continue
                h, p = kruskal(*groups)
                rows.append({"donors": subset_name, "covariate": col, "metric": metric, "n_donors": int(sum(len(g) for g in groups)),
                             "levels_tested": "; ".join(f"{lv} (n={len(g)}, median={np.median(g):.3f})" for lv, g in zip(levels, groups)),
                             "kruskal_H": h, "p": p})
    out = pd.DataFrame(rows)
    out["q_bh"] = bh(out["p"])
    return out


def plot_violins(obs: pd.DataFrame):
    fig, axes = plt.subplots(4, 1, figsize=(14, 16))
    refs = {"total_counts": [500], "n_genes_by_counts": [200], "pct_counts_mt": [20, 25], "pct_counts_ribo": []}
    for ax, metric in zip(axes, METRICS):
        sns.violinplot(data=obs, x="label", y=metric, hue="condition", order=FOCUS_LABELS, hue_order=CONDITIONS, palette=CONDITION_COLORS,
                       cut=0, inner="quart", density_norm="width", linewidth=0.6, log_scale=metric in LOG_METRICS, ax=ax)
        for r in refs[metric]:
            ax.axhline(r, color="0.3", ls="--", lw=0.8)
        ax.set_xticks(range(len(FOCUS_LABELS)), [SHORT[l] for l in FOCUS_LABELS])
        ax.set_xlabel("")
        ax.set_ylabel(METRIC_NAMES[metric] + (" (log scale)" if metric in LOG_METRICS else ""))
        ax.legend(title="Condition", loc="upper right", fontsize=8, title_fontsize=9, ncol=3)
    axes[0].set_title("Per-cell QC metrics of focus cells by cell type and condition (dashed: common filter thresholds)")
    axes[-1].set_xlabel("Focus cell type")
    savefig(fig, "q1_qc_violin_by_label_condition")


def plot_joint(obs: pd.DataFrame):
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.2))
    x = np.log10(obs["total_counts"])
    hb = axes[0].hexbin(x, np.log10(obs["n_genes_by_counts"]), gridsize=80, bins="log", cmap="Blues", mincnt=1)
    axes[0].axhline(np.log10(LIGHT_QC_MIN_GENES), color="0.3", ls="--", lw=0.8)
    axes[0].set_xlabel("log10 total UMI counts")
    axes[0].set_ylabel("log10 genes detected")
    axes[0].set_title("Depth vs genes detected (dashed: 200 genes)")
    fig.colorbar(hb, ax=axes[0], label="cells (log)")
    hb = axes[1].hexbin(x, obs["pct_counts_mt"], gridsize=80, bins="log", cmap="Blues", mincnt=1)
    axes[1].axhline(LIGHT_QC_MAX_PCT_MT, color="0.3", ls="--", lw=0.8)
    axes[1].set_xlabel("log10 total UMI counts")
    axes[1].set_ylabel("% mitochondrial reads")
    axes[1].set_title("Depth vs % mitochondrial (dashed: 25%)")
    fig.colorbar(hb, ax=axes[1], label="cells (log)")
    fig.suptitle(f"All {len(obs):,} focus cells: no hard upstream cut-off is visible (min 18 genes, max ~80% mito)", y=1.02)
    savefig(fig, "q1_qc_joint_hexbin")


def plot_fail_rates(fr: pd.DataFrame):
    cols = ["pct_genes_lt_200", "pct_counts_lt_500", "pct_mt_gt_20", "pct_mt_gt_25", "pct_fail_light_qc"]
    names = ["<200 genes", "<500 counts", ">20% mito", ">25% mito", "fails light QC\n(<200 genes or >25% mito)"]
    sub = fr[(fr["label"] != "All focus") & (fr["condition"] != "All")].copy()
    fig, axes = plt.subplots(1, len(cols), figsize=(18, 5.5), sharey=True)
    for ax, col, name in zip(axes, cols, names):
        mat = sub.pivot(index="label", columns="condition", values=col).reindex(index=FOCUS_LABELS, columns=CONDITIONS)
        sns.heatmap(mat, annot=True, fmt=".1f", cmap="Reds", vmin=0, vmax=30, cbar=ax is axes[-1], ax=ax,
                    cbar_kws={"label": "% of cells"}, annot_kws={"fontsize": 8})
        ax.set_title(name)
        ax.set_xlabel("Condition")
        ax.set_ylabel("")
        ax.set_xticklabels([c.replace("_", "\n") for c in CONDITIONS], rotation=0)
    axes[0].set_yticklabels([SHORT[l].replace("\n", " ") for l in FOCUS_LABELS], rotation=0)
    axes[0].set_ylabel("Focus cell type")
    fig.suptitle("Percent of focus cells below common QC thresholds, per cell type and condition", y=1.02)
    savefig(fig, "q1_qc_threshold_fail_rates")


def plot_effect_heatmap(tests: pd.DataFrame):
    metrics = METRICS + ["frac_fail_light_qc"]
    rows = FOCUS_LABELS + [ADJ_LABEL]
    fig, axes = plt.subplots(1, 3, figsize=(19, 6.5), gridspec_kw={"width_ratios": [1, 1, 0.04], "wspace": 0.95})
    for ax, (a, b) in zip(axes[:2], COMPARISONS):
        sub = tests[tests["comparison"] == f"{b} vs {a}"]
        r = sub.pivot(index="label", columns="metric", values="rank_biserial").reindex(index=rows, columns=metrics)
        q = sub.pivot(index="label", columns="metric", values="q_bh").reindex(index=rows, columns=metrics)
        n_b = sub.groupby("label")["n_b"].first().reindex(rows)
        n_a = sub.groupby("label")["n_a"].first().reindex(rows)
        stars = q.map(lambda v: "***" if v < 0.001 else "**" if v < 0.01 else "*" if v < 0.05 else "")
        annot = r.map(lambda v: f"{v:+.2f}") + stars
        sns.heatmap(r, annot=annot, fmt="", cmap="RdBu_r", vmin=-0.7, vmax=0.7, center=0, ax=ax, cbar=ax is axes[1], cbar_ax=axes[2],
                    cbar_kws={"label": "rank-biserial r (>0: CD higher than Healthy)"}, annot_kws={"fontsize": 8})
        ax.set_title(f"{b} vs {a}")
        ax.set_xticklabels([METRIC_NAMES[m].replace(" reads", "").replace("Fraction failing", "Frac. failing") for m in metrics], rotation=30, ha="right")
        ax.set_xlabel("")
        ax.set_ylabel("")
        ax.set_yticklabels([f"{SHORT.get(l, l).replace(chr(10), ' ')}  (n={int(n_a[l])}/{int(n_b[l])})" for l in rows], rotation=0, fontsize=9)
    fig.suptitle("Donor-level technical differences between CD and Healthy\n"
                 "Mann-Whitney U on donor medians; * q<0.05, ** q<0.01, *** q<0.001 (BH within each comparison); n = Healthy/CD donors", y=1.04)
    fig.text(0.5, -0.12, "|r| ~0.1 small, ~0.3 medium, ~0.5 large. Donors with >=10 cells of the label. "
             "'Label-adjusted' = per-cell value minus the label median, then donor median (removes cell-type composition).", ha="center", fontsize=9)
    savefig(fig, "q1_donor_qc_effects_heatmap")


def plot_donor_strips(dm: pd.DataFrame):
    sub = dm[dm["label"] != ADJ_LABEL]
    fig, axes = plt.subplots(4, 1, figsize=(14, 15))
    for ax, metric in zip(axes, METRICS):
        sns.boxplot(data=sub, x="label", y=metric, hue="condition", order=FOCUS_LABELS, hue_order=CONDITIONS, palette=CONDITION_COLORS,
                    showfliers=False, boxprops={"alpha": 0.35}, linewidth=0.8, log_scale=metric in LOG_METRICS, ax=ax, legend=False)
        sns.stripplot(data=sub, x="label", y=metric, hue="condition", order=FOCUS_LABELS, hue_order=CONDITIONS, palette=CONDITION_COLORS,
                      dodge=True, size=2.5, alpha=0.8, jitter=0.25, ax=ax)
        ax.set_xticks(range(len(FOCUS_LABELS)), [SHORT[l] for l in FOCUS_LABELS])
        ax.set_xlabel("")
        ax.set_ylabel(f"Donor median\n{METRIC_NAMES[metric]}" + (" (log)" if metric in LOG_METRICS else ""))
        ax.legend(title="Condition", loc="upper right", fontsize=8, title_fontsize=9, ncol=3)
    axes[0].set_title(f"Donor-level median QC per focus cell type (one dot = one donor with >={MIN_CELLS} cells of that type)")
    axes[-1].set_xlabel("Focus cell type")
    savefig(fig, "q1_donor_qc_medians_strip")


def plot_donor_overview(d: pd.DataFrame, fences: dict):
    d = d.sort_values(["condition", "n_focus_cells"], ascending=[True, False])
    x = np.arange(len(d))
    colors = d["condition"].astype(str).map(CONDITION_COLORS).to_numpy()
    panels = [
        ("n_focus_cells", "Focus cells per donor (log)", "few_focus_cells", 10 ** fences["log10_n_focus_cells"][0], True),
        ("genes_ratio_vs_typical", "Genes detected vs typical\nfor its cell types (ratio, log)", "low_genes", 10 ** fences["adj_log10_genes"][0], True),
        ("counts_ratio_vs_typical", "UMI counts vs typical\nfor its cell types (ratio, log)", "low_counts", 10 ** fences["adj_log10_counts"][0], True),
        ("adj_pct_mt", "% mito minus typical\nfor its cell types (points)", "high_mt", fences["adj_pct_mt"][1], False),
    ]
    fig, axes = plt.subplots(len(panels), 1, figsize=(16, 13), sharex=True)
    for ax, (col, ylabel, reason, fence, logy) in zip(axes, panels):
        ax.scatter(x, d[col], c=colors, s=12, lw=0)
        out = d["outlier_reasons"].str.contains(reason)
        ax.scatter(x[out.to_numpy()], d.loc[out, col], facecolors="none", edgecolors="black", s=40, lw=0.9, label=f"outlier ({out.sum()} donors)")
        ax.axhline(fence, color="0.3", ls="--", lw=0.8)
        if logy:
            ax.set_yscale("log")
        ax.set_ylabel(ylabel)
        ax.legend(loc="upper right", fontsize=8)
    bounds = d["condition"].astype(str).to_numpy()
    for cond in CONDITIONS:
        idx = np.flatnonzero(bounds == cond)
        axes[0].text(idx.mean(), 1.05, f"{cond} (n={len(idx)})", transform=axes[0].get_xaxis_transform(), ha="center", color=CONDITION_COLORS[cond], fontsize=10, fontweight="bold")
        for ax in axes:
            ax.axvline(idx.max() + 0.5, color="0.8", lw=0.8)
    axes[-1].set_xlabel("Donors (sorted by condition, then by number of focus cells); dashed line = Tukey fence (1.5 IQR)")
    axes[-1].set_xticks([])
    fig.suptitle("Per-donor overview of focus-cell quality (open circles = outlier donors)", y=0.95)
    savefig(fig, "q1_donor_overview")


def plot_quality_by_batch(d: pd.DataFrame, qb: pd.DataFrame):
    enough = d[d["n_focus_cells"] >= MIN_CELLS].copy()
    fig, axes = plt.subplots(1, len(BATCH_FOR_QC), figsize=(20, 5), sharey=True)
    for ax, col in zip(axes, BATCH_FOR_QC):
        enough[col] = enough[col].astype(str)
        order = enough[col].value_counts().index.tolist()
        sns.boxplot(data=enough, x=col, y="genes_ratio_vs_typical", order=order, color="0.9", showfliers=False, linewidth=0.8, log_scale=True, ax=ax)
        sns.stripplot(data=enough, x=col, y="genes_ratio_vs_typical", order=order, hue="condition", hue_order=CONDITIONS, palette=CONDITION_COLORS,
                      size=3, jitter=0.25, alpha=0.8, ax=ax, legend=ax is axes[-1])
        row = qb[(qb["donors"] == "all donors") & (qb["covariate"] == col) & (qb["metric"] == "adj_log10_genes")]
        ttl = f"{col}\nKruskal p={row['p'].iloc[0]:.1e} (n={row['n_donors'].iloc[0]})" if len(row) else col
        ax.set_title(ttl, fontsize=10)
        ax.set_xticks(range(len(order)), [f"{o}\n(n={(enough[col] == o).sum()})" for o in order], rotation=30, ha="right", fontsize=8)
        ax.set_xlabel("")
        ax.axhline(1, color="0.5", lw=0.6)
    axes[0].set_ylabel("Donor genes detected vs typical for its cell types (ratio, log)")
    axes[-1].legend(title="Condition", fontsize=8, title_fontsize=9, bbox_to_anchor=(1.02, 1), loc="upper left")
    fig.suptitle("Is donor-level sequencing depth associated with batch / recruitment series? (levels with >=3 donors tested)", y=1.04)
    savefig(fig, "q1_donor_quality_by_batch")


def main():
    obs = load_focus_obs()
    print(f"{len(obs):,} focus cells, {obs['individual_id'].nunique()} donors")

    summ = describe_groups(obs)
    savetab(summ, "q1_qc_distribution_summary")
    fr = threshold_fail_rates(obs)
    savetab(fr, "q1_qc_threshold_fail_rates")
    plot_violins(obs)
    plot_joint(obs)
    plot_fail_rates(fr)

    dm = donor_label_medians(obs)
    savetab(dm, "q1_donor_label_qc_medians")
    tests = donor_tests(dm)
    savetab(tests, "q1_donor_qc_tests")
    plot_effect_heatmap(tests)
    plot_donor_strips(dm)

    d = donor_overview(obs)
    d, fences = flag_outliers(d)
    savetab(d.reset_index(), "q1_donor_overview")
    outliers = d[d["is_outlier"]].reset_index()
    savetab(outliers[["individual_id", "condition", "cohort", "sample_series", "bead_version", "n_focus_cells", "median_n_genes",
                      "genes_ratio_vs_typical", "counts_ratio_vs_typical", "adj_pct_mt", "frac_fail_light_qc", "outlier_reasons"]], "q1_outlier_donors")
    plot_donor_overview(d, fences)
    qb = quality_vs_batch(d)
    savetab(qb, "q1_donor_quality_vs_batch")
    plot_quality_by_batch(d, qb)

    removal = fr[["label", "condition", "n_cells", "n_fail_light_qc", "pct_fail_light_qc"]].rename(
        columns={"n_fail_light_qc": "n_removed", "pct_fail_light_qc": "pct_removed"})
    removal["n_kept"] = removal["n_cells"] - removal["n_removed"]
    savetab(removal, "q1_light_qc_removal")

    pd.set_option("display.width", 220)
    pd.set_option("display.max_columns", 30)
    print(summ[(summ["condition"] == "All")][["metric", "label", "min", "p0.1", "p1", "p5", "p50", "p99", "max"]].round(2).to_string())
    print(removal.round(2).to_string())
    sig = tests[(tests["q_bh"] < 0.05)].sort_values("rank_biserial")
    print(sig[["comparison", "label", "metric", "n_a", "n_b", "rank_biserial", "q_bh", "median_a", "median_b", "effect_natural"]].round(3).to_string())
    print(tests[tests["label"] == ADJ_LABEL][["comparison", "metric", "n_a", "n_b", "rank_biserial", "q_bh", "effect_natural"]].round(3).to_string())
    print("outlier donors:", len(outliers))
    print(outliers.groupby(["condition"], observed=True).size())
    print(outliers["outlier_reasons"].value_counts())
    print(pd.crosstab(d["is_outlier"], d["condition"]))
    print(qb.round(4).to_string())


if __name__ == "__main__":
    main()
