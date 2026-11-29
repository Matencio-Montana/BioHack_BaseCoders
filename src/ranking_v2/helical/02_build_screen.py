import re
import sys

import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, "src/ranking_v2/helical")
from common import DONOR, OBS_KEEP, OUT, cap_per_group, qc_obs, read_counts, var_table, write_counts_h5ad

SEED = 0
DE = "out/Ranking/pseudobulk/de_{}__{}.csv"
GROUPS = {"fibro": ["Fibroblasts"], "macro": ["Macrophages_CD163_hi", "Macrophages_CD163_lo", "Macrophages_ITGA4"]}
POOLED_MACRO = "Macrophages_all"
PROGENY = ["JAK-STAT", "NFkB", "TNFa"]
POS_CONTROLS = ["TNF", "JAK1", "OSMR", "IL23A", "IL1B", "TNFSF15"]
MIN_DETECT = 0.10
CAP_PER_TYPE = 120
N_NULL = 15
N_REF, N_CTRL, EVAL_CAP, N_HEALTHY_DONORS = 150, 100, 30, 40
# Same exclusion patterns as the pseudobulk DE script: never used as null genes.
EXCLUDE = re.compile(
    r"^MT-|^(RPL|RPS|MRPL|MRPS)\d|^RPLP\d$|^(IG[HKL][VDJC]|IGH[AGMDE]P?\d*$|JCHAIN$)"
    r"|^HB[ABDEGMQZ]\d?$|^(A[CLP]\d{6}\.\d+|LINC\d+|.*-AS\d)$"
)


def de_hits(group, comp):
    a = pd.read_csv(DE.format(group, "CD_inflamed_vs_Healthy"), index_col=0)
    b = pd.read_csv(DE.format(group, "CD_inflamed_vs_CD_uninflamed"), index_col=0)
    up_a = (a["padj"] < 0.05) & (a["log2FoldChange"] > 0) & (a["replicates"] == True)
    up_b = (b["padj"] < 0.1) & (b["log2FoldChange"] > 0)
    genes = up_a[up_a].index.intersection(up_b[up_b].index)
    bad = a["stress_gene"].astype(bool) | a["exclude_reason"].notna()
    bad |= b["stress_gene"].astype(bool).reindex(a.index, fill_value=False)
    bad |= b["exclude_reason"].notna().reindex(a.index, fill_value=False)
    if comp == "fibro":
        bad |= a["ambient_suspect"].astype(bool) | b["ambient_suspect"].astype(bool).reindex(a.index, fill_value=False)
    genes = [g for g in genes if not bad.get(g, False)]
    return a.loc[genes, "std_effect"], up_a[up_a].index


def detection(X, var_names):
    return pd.Series(np.asarray((X > 0).mean(axis=0)).ravel(), index=var_names)


def balanced(obs, n, rng):
    per = [rng.permutation(g.index.to_numpy()) for _, g in obs.groupby(DONOR)]
    picked, depth = [], 0
    while len(picked) < n and any(depth < len(c) for c in per):
        for c in per:
            if depth < len(c) and len(picked) < n:
                picked.append(c[depth])
        depth += 1
    return obs.loc[picked]


def interleaved_ko(Xc, cols):
    Xc = sp.csr_matrix(Xc)
    Xc.sort_indices()
    data, idx, lens = [], [], []
    for i in range(Xc.shape[0]):
        d = Xc.data[Xc.indptr[i]:Xc.indptr[i + 1]]
        ix = Xc.indices[Xc.indptr[i]:Xc.indptr[i + 1]]
        data.append(d)
        idx.append(ix)
        lens.append(len(d))
        for c in cols:
            keep = ix != c
            data.append(d[keep])
            idx.append(ix[keep])
            lens.append(int(keep.sum()))
    indptr = np.concatenate([[0], np.cumsum(lens)])
    return sp.csr_matrix((np.concatenate(data), np.concatenate(idx), indptr), shape=(len(lens), Xc.shape[1]))


rng = np.random.default_rng(SEED)
obs = qc_obs()
var = var_table()
var_names = var.index
split = pd.read_csv(OUT / "donor_split.csv")
held = set(split.loc[split["split"] == "heldout", "donor"])

det = {}
for comp in ["fibro", "macro"]:
    infl = obs[(obs["comp"] == comp) & (obs["condition"] == "CD_inflamed")]
    infl = infl.iloc[rng.permutation(len(infl))[:3000]]
    det[comp] = detection(read_counts(infl["row"].to_numpy()), var_names)
det = pd.DataFrame(det)

prog = pd.read_csv("out/DataAnalysis/data/q3_progeny_net.csv")
prog = prog[prog["source"].isin(PROGENY)].assign(aw=lambda d: d["weight"].abs())
prog_genes = set(prog.sort_values("aw", ascending=False).groupby("source").head(50)["target"])
prog_genes &= set(var_names)

rows, primary_up_any = [], set()
for comp, groups in GROUPS.items():
    hits = {}
    subtype_primary = set()
    for g in groups:
        s, up = de_hits(g, comp)
        subtype_primary |= set(up)
        for gene, v in s.items():
            hits[gene] = max(hits.get(gene, -np.inf), v)
    if comp == "macro":
        s, _ = de_hits(POOLED_MACRO, comp)
        for gene, v in s.items():
            if gene in subtype_primary:
                hits[gene] = max(hits.get(gene, -np.inf), v)
    primary_up_any |= subtype_primary
    eff_tab = pd.read_csv(DE.format(groups[0] if comp == "fibro" else POOLED_MACRO, "CD_inflamed_vs_Healthy"), index_col=0)
    de_genes = set(hits)
    for gene in prog_genes - set(hits):
        hits[gene] = eff_tab["std_effect"].get(gene, np.nan)
    c = pd.DataFrame({"gene": list(hits), "std_effect": list(hits.values())})
    c["source"] = np.where(c["gene"].isin(de_genes), "de", "progeny")
    c["progeny_gene"] = c["gene"].isin(prog_genes)
    c["detect_infl"] = c["gene"].map(det[comp])
    n_pool = len(c)
    c = c[c["detect_infl"] >= MIN_DETECT].sort_values("std_effect", ascending=False, na_position="last")
    n_det = len(c)
    c = c.head(CAP_PER_TYPE).assign(cell_type=comp)
    print(f"{comp}: pool {n_pool}, detected >= {MIN_DETECT:.0%}: {n_det}, kept {len(c)} "
          f"(de {int((c.source == 'de').sum())}, progeny-only {int((c.source == 'progeny').sum())})")
    rows.append(c)
cands = pd.concat(rows)

pc = pd.DataFrame([(g, comp) for g in POS_CONTROLS for comp in GROUPS], columns=["gene", "cell_type"])
pc = pc.merge(cands[["gene", "cell_type"]], how="left", indicator=True)
pc = pc[pc["_merge"] == "left_only"].drop(columns="_merge").assign(source="positive_control")
pc["detect_infl"] = [det.loc[g, c] for g, c in zip(pc["gene"], pc["cell_type"])]
cands = pd.concat([cands, pc], ignore_index=True)

dedup_twins = {v for v in var_names if v.endswith("-1") and v[:-2] in var_names}
pool = det[(det.min(axis=1) >= MIN_DETECT) & ~det.index.isin(set(cands["gene"]) | primary_up_any | set(POS_CONTROLS))
           & ~det.index.str.match(EXCLUDE) & ~det.index.isin(dedup_twins)].mean(axis=1)
targets = np.quantile(cands.loc[cands["source"] != "positive_control", "detect_infl"], np.linspace(0.02, 0.98, N_NULL))
nulls, avail = [], pool.copy()
for t in targets:
    g = rng.choice((avail - t).abs().nsmallest(5).index)
    nulls.append(g)
    avail = avail.drop(g)
null_rows = pd.DataFrame([(f"null_{g}", comp, "null_control", det.loc[g, comp]) for g in nulls for comp in GROUPS],
                         columns=["gene", "cell_type", "source", "detect_infl"])
cands = pd.concat([cands, null_rows], ignore_index=True)
cands["target_gene"] = cands["gene"].str.replace("^null_", "", regex=True)
cands["ensembl_id"] = cands["target_gene"].map(var["ensembl_id"])
cands.to_csv(OUT / "screen_genes.csv", index=False)
print(cands.groupby(["cell_type", "source"]).size())
print("unique screened genes (excl. nulls):", cands.loc[cands.source != "null_control", "gene"].nunique())

col_of = pd.Series(np.arange(len(var_names)), index=var_names)
blocks_X, blocks_obs = [], []
held_obs = obs[obs[DONOR].isin(held)]
for comp in GROUPS:
    ref = balanced(held_obs[(held_obs.comp == comp) & (held_obs.condition == "CD_uninflamed")], N_REF, rng)
    ctrl = balanced(held_obs[(held_obs.comp == comp) & (held_obs.condition == "CD_inflamed")], N_CTRL, rng)
    blocks_X.append(read_counts(ref["row"].to_numpy()))
    blocks_obs.append(ref[OBS_KEEP].assign(perturbation="reference", base_cell=ref.index))
    perts = cands.loc[cands["cell_type"] == comp, ["gene", "target_gene"]]
    Xc = read_counts(ctrl["row"].to_numpy())
    blocks_X.append(interleaved_ko(Xc, col_of[perts["target_gene"]].to_numpy()))
    labels = ["control"] + perts["gene"].tolist()
    o = ctrl[OBS_KEEP].loc[np.repeat(ctrl.index.to_numpy(), len(labels))].copy()
    o["perturbation"] = np.tile(labels, len(ctrl))
    o["base_cell"] = o.index
    blocks_obs.append(o)
    print(comp, "ref", len(ref), ref[DONOR].nunique(), "donors | ctrl", len(ctrl), ctrl[DONOR].nunique(), "donors |",
          len(labels) - 1, "perturbations")

healthy_donors = rng.permutation(obs.loc[obs.condition == "Healthy", DONOR].unique())[:N_HEALTHY_DONORS]
ev = obs[obs[DONOR].isin(held) | obs[DONOR].isin(healthy_donors)]
ev = cap_per_group(ev, [DONOR, "comp", "condition"], EVAL_CAP, SEED)
blocks_X.append(read_counts(ev["row"].to_numpy()))
blocks_obs.append(ev[OBS_KEEP].assign(perturbation="eval", base_cell=ev.index))
print("eval:", ev.groupby(["comp", "condition"]).size().to_dict(), ev[DONOR].nunique(), "donors")

X = sp.vstack(blocks_X, format="csr")
del blocks_X
o = pd.concat(blocks_obs)
o.index = [f"{c}__{p}" for c, p in zip(o["base_cell"], o["perturbation"])]
assert o.index.is_unique
n = write_counts_h5ad(X, o, var, OUT / "screen_input.h5ad")
print("screen_input.h5ad:", n, "cells,", X.nnz, "nnz")
