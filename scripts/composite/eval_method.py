"""
Leave-one-evidence-out evaluation: does our ranking method find known IBD targets it was NOT told about?

Test 1: hide CLINICAL evidence. Truth = Open Targets clinical >= 0.5 (IBD/CD/UC drug targets).
Test 2: hide GENETIC evidence. Truth = Open Targets genetic association >= 0.5.
Each method ranks genes WITHOUT the hidden evidence; we count truth genes in its top 100.

Also: is the knockout model informative? Among screened genes only, AUC of model z for truth genes.

Run: python scripts/composite/eval_method.py
"""
import os
import numpy as np
import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
# paths: repo-relative by default; override with BIOHACK_ATLAS / BIOHACK_OUT
OUT = os.environ.get("BIOHACK_OUT", os.path.join(REPO, "results", "composite"))
os.makedirs(OUT, exist_ok=True)
c = pd.read_csv(os.path.join(OUT, "all_components.csv"), index_col=0)
c = c[~c.excluded.astype(bool)]
ot = pd.read_csv(os.path.join(OUT, "ot_scores.csv")).drop_duplicates("gene").set_index("gene").reindex(c.index).fillna(0)
de = pd.read_csv(os.path.join(OUT, "pseudobulk_de.csv"))
fmz = pd.read_csv(os.path.join(OUT, "fm_scores.csv")).set_index("gene").fm_score

pct = lambda s: s.rank(pct=True).fillna(0)
P = {"de_ivh": pct(c.de_ivh.where(c.de_ivh > 0)), "de_ivu": pct(c.de_ivu.where(c.de_ivu > 0)),
     "spec": pct(c.spec), "gwas": c.gwas, "clinical": c.clinical, "experimental": c.experimental,
     "literature": c.literature, "tractable": c.tractable, "fm": c.fm}
W = {"de_ivh": 0.25, "de_ivu": 0.08, "spec": 0.07, "gwas": 0.17, "clinical": 0.17,
     "experimental": 0.06, "literature": 0.05, "tractable": 0.05, "fm": 0.10}


def our_score(keys, hidden):
    w = {k: W[k] for k in keys}
    strong = pd.Series(False, index=c.index)
    for k in ("gwas", "clinical"):
        if k in w:
            strong |= c[k] >= 0.5
    fm = P["fm"].where(~(strong & (P["fm"] < 0.5))) if "fm" in w else None
    num = sum((fm if k == "fm" else P[k]).fillna(0) * v for k, v in w.items())
    den = sum(w.values()) - (fm.isna() * w["fm"] if "fm" in w else 0)
    return num / den


# simple DE baseline (like the organisers'): up in inflamed vs healthy, fibro or macro, ranked by t
d = de[(de.contrast == "CD_inflamed_vs_Healthy") & de.group.isin(["fibroblast", "macrophage"])]
base_t = d.groupby("gene").t.max().reindex(c.index).fillna(-99)
sig = d[(d.fdr < 0.05) & (d.lfc > 0)]
base_fc = sig.groupby("gene").lfc.max().reindex(c.index).fillna(-99)


def metrics(score, truth):
    top = score.sort_values(ascending=False).index[:100]
    hits = top.isin(truth)
    ap = (np.cumsum(hits) / np.arange(1, 101))[hits].sum() / min(len(truth), 100)
    return int(hits.sum()), round(ap, 3)


data_only = ["de_ivh", "de_ivu", "spec", "tractable"]
tests = {
    "HIDE CLINICAL (truth = IBD drug targets in trials)": (
        set(ot.index[ot.clinical >= 0.5]), "clinical",
        {"Plain DE baseline (rank by t)": base_t,
         "Plain DE baseline (rank by fold change)": base_fc,
         "Ours: data only": our_score(data_only, "clinical"),
         "Ours: data + genetics + animal (no literature)": our_score(data_only + ["gwas", "experimental"], "clinical"),
         "Ours: data + genetics + animal + model": our_score(data_only + ["gwas", "experimental", "fm"], "clinical"),
         "Ours: v5 minus clinical (incl. literature)": our_score([k for k in W if k != "clinical"], "clinical")}),
    "HIDE GENETICS (truth = IBD genetic association)": (
        set(ot.index[ot.genetic_association >= 0.5]), "gwas",
        {"Plain DE baseline (rank by t)": base_t,
         "Plain DE baseline (rank by fold change)": base_fc,
         "Ours: data only": our_score(data_only, "gwas"),
         "Ours: data + clinical + animal (no literature)": our_score(data_only + ["clinical", "experimental"], "gwas"),
         "Ours: data + clinical + animal + model": our_score(data_only + ["clinical", "experimental", "fm"], "gwas"),
         "Ours: v5 minus genetics (incl. literature)": our_score([k for k in W if k != "gwas"], "gwas")}),
}

for name, (truth, hidden, methods) in tests.items():
    reach = len(truth & set(c.index))
    print(f"\n{name}\n  {len(truth)} truth genes, {reach} expressed in focus cells (max findable)")
    print(f"  {'method':48s} hits@100  AP@100")
    for m, s in methods.items():
        h, ap = metrics(s, truth)
        print(f"  {m:48s} {h:7d}  {ap:6.3f}")

# Is the model informative? Among SCREENED genes only (avoids selection bias), AUC of model z
print("\nKnockout model alone (screened genes only): AUC of model z for known targets")
scr = fmz.reindex(c.index).dropna()
for label, truth in [("clinical targets", set(ot.index[ot.clinical >= 0.5])),
                     ("genetic targets", set(ot.index[ot.genetic_association >= 0.5]))]:
    y = scr.index.isin(truth)
    if y.sum() and (~y).sum():
        r = scr.rank()
        auc = (r[y].sum() - y.sum() * (y.sum() + 1) / 2) / (y.sum() * (~y).sum())
        print(f"  {label:18s}: {y.sum():3d} of {len(scr)} screened genes, AUC = {auc:.2f}  (0.5 = random)")
