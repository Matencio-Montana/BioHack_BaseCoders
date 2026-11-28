import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import anndata as ad
import decoupler as dc
import h5py
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import spearmanr

from common import (
    CONDITIONS,
    DATA,
    FOCUS_LABELS,
    SUBSET_H5AD,
    bh,
    donor_table,
    mwu_effect,
    savefig,
    savetab,
)

MIN_CELLS = 10
LOW_N_HEALTHY = 10
COMPARISONS = [("Healthy", "CD_inflamed"), ("Healthy", "CD_uninflamed")]
N_TOP_TF = 15

FALLBACK_SETS = {
    "TNFa/NFkB": ["NFKBIA", "TNFAIP3", "NFKB1", "RELB", "ICAM1"],
    "IFNg": ["CXCL9", "CXCL10", "STAT1", "IRF1", "GBP1"],
    "TGFb": ["SERPINE1", "COL1A1", "TGFBI", "POSTN"],
    "Hypoxia": ["VEGFA", "SLC2A1", "LDHA", "PGK1"],
}


def load_net(name: str) -> pd.DataFrame | None:
    cache = DATA / f"q3_{name}_net.csv"
    if cache.exists():
        return pd.read_csv(cache)
    try:
        net = dc.op.progeny(organism="human", top=500) if name == "progeny" else dc.op.collectri(organism="human")
    except Exception as e:
        print(f"{name} download failed: {e!r}")
        return None
    net = net[["source", "target", "weight"]]
    net.to_csv(cache, index=False)
    return net


def pseudobulk() -> tuple[pd.DataFrame, pd.DataFrame]:
    with h5py.File(SUBSET_H5AD, "r") as f:
        obs = ad.io.read_elem(f["obs"])
        var_names = ad.io.read_elem(f["var"]).index
        idx = np.flatnonzero(obs["is_focus"].to_numpy())
        counts = sp.csr_matrix(ad.io.sparse_dataset(f["layers/counts"])[idx])
    obs = obs.iloc[idx]
    keys = obs["individual_id"].astype(str) + "||" + obs["label"].astype(str)
    codes, uniques = pd.factorize(keys)
    ind = sp.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))), shape=(len(uniques), len(codes)))
    sums = pd.DataFrame(np.asarray((ind @ counts).todense(), dtype=np.float32), index=uniques, columns=var_names)
    meta = pd.DataFrame([u.split("||") for u in uniques], index=uniques, columns=["individual_id", "label"])
    meta["n_cells"] = np.bincount(codes)
    donors = donor_table(obs.assign(individual_id=obs["individual_id"].astype(str)))
    meta = meta.join(donors[["condition", "cohort"]], on="individual_id")
    keep = meta["n_cells"] >= MIN_CELLS
    return sums[keep.to_numpy()], meta[keep]


def label_matrix(sums: pd.DataFrame, meta: pd.DataFrame, label: str) -> pd.DataFrame:
    m = sums.loc[meta.index[meta["label"] == label]]
    cpm = m.div(m.sum(axis=1), axis=0) * 1e6
    # filterByExpr-like: drop genes too sparse in this label to carry signal
    cpm = cpm.loc[:, (cpm >= 1).mean(axis=0) >= 0.2]
    logc = np.log1p(cpm)
    # centre per gene across donors so scores measure deviation from the label's average donor
    return logc - logc.mean(axis=0)


def myeloid_specific_genes(sums, meta) -> list[str]:
    healthy = meta[meta["condition"] == "Healthy"]
    cpm = sums.loc[healthy.index].div(sums.loc[healthy.index].sum(axis=1), axis=0) * 1e6
    fib = cpm.loc[healthy.index[healthy["label"] == "Fibroblasts"]].mean()
    mye = cpm.loc[healthy.index[healthy["label"] != "Fibroblasts"]].mean()
    # genes that in healthy tissue are >=5x higher in myeloid cells: in inflamed fibroblasts they are likely ambient RNA
    return list(mye.index[(mye >= 10) & (mye >= 5 * (fib + 1))])


def score(sums, meta, net, labels=FOCUS_LABELS) -> pd.DataFrame:
    out = []
    for label in labels:
        x = label_matrix(sums, meta, label)
        if net is None:
            z = (x - x.mean()) / x.std().replace(0, np.nan)
            s = pd.DataFrame({k: z[[g for g in v if g in z.columns]].mean(axis=1) for k, v in FALLBACK_SETS.items()})
        else:
            es, _ = dc.mt.ulm(x, net, tmin=5)
            s = es
        out.append(s)
    return pd.concat(out)


def compare(scores: pd.DataFrame, meta: pd.DataFrame, family: str) -> pd.DataFrame:
    rows = []
    for cohort in ["All", "Discovery", "Replication"]:
        for label in FOCUS_LABELS:
            m = meta[(meta["label"] == label) & ((meta["cohort"] == cohort) | (cohort == "All"))]
            for a, b in COMPARISONS:
                ia, ib = m.index[m["condition"] == a], m.index[m["condition"] == b]
                for feat in scores.columns:
                    r = mwu_effect(scores.loc[ia, feat], scores.loc[ib, feat])
                    rows.append({"family": family, "label": label, "feature": feat, "cohort": cohort,
                                 "group_a": a, "group_b": b, "median_a": scores.loc[ia, feat].median(),
                                 "median_b": scores.loc[ib, feat].median(), **r})
    res = pd.DataFrame(rows)
    res["q"] = np.nan
    for _, idx in res.groupby(["cohort", "group_a", "group_b"]).groups.items():
        res.loc[idx, "q"] = bh(res.loc[idx, "p"])
    return res


def short(label: str) -> str:
    return label.replace("Macrophages", "Mac").replace("Monocytes", "Mono")


def heatmap(res, meta, family, features, fname, title):
    healthy_n = meta[meta["condition"] == "Healthy"].groupby("label").size()
    fig, axes = plt.subplots(1, 2, figsize=(15, 0.38 * len(features) + 3.5), gridspec_kw={"wspace": 0.35})
    for ax, (a, b) in zip(axes, COMPARISONS):
        s = res[(res["cohort"] == "All") & (res["group_a"] == a) & (res["group_b"] == b)]
        mat = s.pivot(index="feature", columns="label", values="rank_biserial").reindex(index=features,
                                                                                       columns=FOCUS_LABELS)
        q = s.pivot(index="feature", columns="label", values="q").reindex(index=features, columns=FOCUS_LABELS)
        im = ax.imshow(mat.to_numpy(float), cmap="RdBu_r", vmin=-0.8, vmax=0.8, aspect="auto")
        for i in range(mat.shape[0]):
            for j in range(mat.shape[1]):
                qq = q.iat[i, j]
                if pd.notna(qq) and qq < 0.05:
                    ax.text(j, i, "*" if qq >= 0.001 else "**", ha="center", va="center", fontsize=9,
                            color="white" if abs(mat.iat[i, j]) > 0.5 else "black")
        nb = meta[meta["condition"] == b].groupby("label").size()
        xl = []
        for lab in FOCUS_LABELS:
            flag = " (low n)" if healthy_n.get(lab, 0) < LOW_N_HEALTHY else ""
            xl.append(f"{short(lab)}{flag}\nH={healthy_n.get(lab, 0)}, {b.replace('CD_', '')}={nb.get(lab, 0)}")
        ax.set_xticks(range(len(FOCUS_LABELS)), xl, rotation=45, ha="right", fontsize=7.5)
        ax.set_yticks(range(len(features)), features, fontsize=8)
        ax.set_title(f"{b} vs {a}", fontsize=10)
        ax.set_xlabel("focus label (n donors with >= 10 cells)")
    axes[0].set_ylabel(family)
    cb = fig.colorbar(im, ax=axes, shrink=0.6)
    cb.set_label("rank-biserial (>0 = higher in CD)")
    fig.suptitle(f"{title}\n* q<0.05, ** q<0.001 (BH across {family} x label); "
                 f"'low n' = fewer than {LOW_N_HEALTHY} Healthy donors", fontsize=10)
    savefig(fig, fname)


def replication_plot(res, family, fname):
    s = res[(res["group_a"] == "Healthy") & (res["group_b"] == "CD_inflamed")]
    p = s.pivot_table(index=["label", "feature"], columns="cohort", values="rank_biserial").dropna()
    qall = s[s["cohort"] == "All"].set_index(["label", "feature"])["q"]
    p["q_all"] = qall.reindex(p.index)
    rho = spearmanr(p["Discovery"], p["Replication"]).statistic
    sig = p[p["q_all"] < 0.05]
    concord = (np.sign(sig["Discovery"]) == np.sign(sig["Replication"])).mean() if len(sig) else np.nan
    fig, ax = plt.subplots(figsize=(6, 5.5))
    cmap = plt.get_cmap("tab10")
    for i, lab in enumerate(FOCUS_LABELS):
        if lab not in p.index.get_level_values(0):
            continue
        d = p.loc[lab]
        ax.scatter(d["Discovery"], d["Replication"], s=18, color=cmap(i), label=short(lab), alpha=0.8)
    ax.axhline(0, color="0.7", lw=0.8)
    ax.axvline(0, color="0.7", lw=0.8)
    ax.plot([-1, 1], [-1, 1], ls="--", color="0.6", lw=0.8)
    ax.set_xlim(-1, 1)
    ax.set_ylim(-1, 1)
    ax.set_xlabel("rank-biserial CD_inflamed vs Healthy, Discovery")
    ax.set_ylabel("rank-biserial CD_inflamed vs Healthy, Replication")
    ax.set_title(f"{family}: cohort replication\nSpearman rho={rho:.2f}; sign agreement among q<0.05 hits: "
                 f"{concord:.0%} of {len(sig)}", fontsize=10)
    ax.legend(fontsize=7, frameon=False, loc="lower right")
    savefig(fig, fname)
    return {"family": family, "spearman_rho": rho, "n_sig_all": len(sig), "sign_agreement_sig": concord}


def main():
    sums, meta = pseudobulk()
    print(meta.groupby(["label", "condition"], observed=True).size().unstack())
    savetab(meta.groupby(["label", "condition"], observed=True).size().unstack().reset_index(),
            "q3_pseudobulk_donors_per_label")

    rep_rows = []
    net = load_net("progeny")
    family = "PROGENy pathway" if net is not None else "fallback gene set"
    prog = score(sums, meta, net)
    savetab(prog.join(meta).reset_index(names="sample"), "q3_progeny_scores")
    res = compare(prog, meta, family)
    savetab(res, "q3_progeny_tests")
    heatmap(res, meta, family, sorted(prog.columns), "q3_progeny_heatmap",
            f"{family} activity (decoupler ULM on donor x label pseudo-bulk)")
    rep_rows.append(replication_plot(res, family, "q3_progeny_replication"))

    if net is not None:
        ambient = myeloid_specific_genes(sums, meta)
        savetab(pd.DataFrame({"gene": ambient}), "q3_fibroblast_ambient_excluded_genes")
        clean_net = net[~net["target"].isin(ambient)]
        fib_meta = meta[meta["label"] == "Fibroblasts"]
        fib_clean = score(sums, fib_meta, clean_net, labels=["Fibroblasts"])
        sens = compare(fib_clean, fib_meta.assign(label="Fibroblasts"), family)
        sens = sens[(sens["label"] == "Fibroblasts")]
        orig = res[res["label"] == "Fibroblasts"][["feature", "cohort", "group_b", "rank_biserial", "q"]]
        sens = sens.merge(orig, on=["feature", "cohort", "group_b"], suffixes=("_no_ambient", "_all_genes"))
        savetab(sens, "q3_progeny_fibroblast_ambient_sensitivity")
        print(f"{len(ambient)} myeloid-specific genes removed for fibroblast sensitivity;",
              f"{net['target'].isin(ambient).sum()} PROGENy edges dropped")
        print(sens[(sens["cohort"] == "All") & (sens["group_b"] == "CD_inflamed")]
              [["feature", "rank_biserial_all_genes", "rank_biserial_no_ambient", "q_no_ambient"]].round(3).to_string())
    top = res[(res["cohort"] == "All") & (res["group_b"] == "CD_inflamed")].sort_values("p")
    print(top[["label", "feature", "n_a", "n_b", "rank_biserial", "q"]].head(30).round(4).to_string())

    tf_net = load_net("collectri")
    if tf_net is not None:
        tf = score(sums, meta, tf_net)
        tf = tf.loc[:, tf.notna().mean() > 0.9]
        res_tf = compare(tf, meta, "CollecTRI TF")
        healthy_n = meta[meta["condition"] == "Healthy"].groupby("label").size()
        powered = healthy_n.index[healthy_n >= LOW_N_HEALTHY]
        all_inf = res_tf[(res_tf["cohort"] == "All") & (res_tf["group_b"] == "CD_inflamed")
                         & res_tf["label"].isin(powered)]
        top_tf = (all_inf[all_inf["q"] < 0.05].assign(abs_r=lambda d: d["rank_biserial"].abs())
                  .sort_values("abs_r", ascending=False).groupby("label").head(N_TOP_TF))
        rep = res_tf[res_tf["group_b"] == "CD_inflamed"].pivot_table(index=["label", "feature"], columns="cohort",
                                                                     values="rank_biserial")
        top_tf = top_tf.join(rep[["Discovery", "Replication"]].rename(columns=lambda c: f"r_{c}"),
                             on=["label", "feature"])
        savetab(res_tf[res_tf["cohort"] == "All"], "q3_collectri_tests")
        savetab(top_tf.drop(columns="abs_r"), "q3_collectri_top_tfs")
        feats = list(dict.fromkeys(top_tf.sort_values("abs_r", ascending=False).groupby("label").head(5)["feature"]))
        heatmap(res_tf, meta, "CollecTRI TF", feats, "q3_collectri_heatmap",
                "Transcription-factor activity (CollecTRI, ULM), top 5 per well-powered label by |effect| among q<0.05")
        rep_rows.append(replication_plot(res_tf, "CollecTRI TF", "q3_collectri_replication"))
        print(top_tf.groupby("label")["feature"].apply(lambda s: ", ".join(s)).to_string())
    savetab(pd.DataFrame(rep_rows), "q3_pathway_replication_summary")
    print(pd.DataFrame(rep_rows))


if __name__ == "__main__":
    main()
