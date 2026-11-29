"""Shared set-up for the robustness analysis: fusion order, evidence table, hypothesis sets for the hidden list."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from base import *
from kegg_sets import load as load_kegg
S = load_kegg()
lists, pr, de = raw_inputs()
for c in ["c_clinical", "c_genetics", "c_animal", "c_literature"]: pr[c] = pr[c].fillna(0)
for g in ["ADORA1", "ADORA2A", "ADORA2B", "ADORA3", "PTGS1", "PTGS2", "GUCY2C"]:      # approximates the team's newer prior
    if g in pr.index and pd.isna(pr.at[g, "exclude_reason"]): pr.at[g, "exclude_reason"] = "approx. newer prior exclusion"
ok = pr.exclude_reason.isna()
pr["prank"] = pr.score.where(ok).rank(ascending=False, method="first")
ot = pd.read_csv(B + "ot_scores.csv").drop_duplicates("gene").set_index("gene").fillna(0)
ot["orank"] = ot.overall.rank(ascending=False, method="first")
ml = pd.read_csv(B + "ml_data_score.csv").set_index("gene").ml_score_pct
R, excl = build(lists, pr, de); T = support_table(R)
W = {"prior": 1, "de": .4, "readme2": .25, "fm_ko": .15}
ORDER = ordered(rrf(R, W), T)                                    # the team's original fusion order
ORIG = ORDER[:100]
FALLBACK = pd.read_csv(D + "SUBMISSION_2_fallback.csv").gene.tolist()
genes = [g for g in ORDER if not T.at[g, "single_data_line"]]
E = pd.DataFrame(index=genes)
E["clin"] = pr.c_clinical.reindex(genes).fillna(0); E["gen"] = pr.c_genetics.reindex(genes).fillna(0)
E["ani"] = pr.c_animal.reindex(genes).fillna(0); E["lit"] = pr.c_literature.reindex(genes).fillna(0)
E["prank"] = pr.prank.reindex(genes).fillna(99999); E["orank"] = ot.orank.reindex(genes).fillna(99999)
E["ml"] = ml.reindex(genes); E["de_rank"] = R["de"].reindex(genes); E["frank"] = range(1, len(genes) + 1)
E["n_path"] = [sum(g in s for s in S.values()) for g in genes]
# plausible definitions of the hidden list (sets of genes), grouped in five families
HYP = {"OT overall top100": E.orank <= 100, "OT overall top200": E.orank <= 200, "OT overall top300": E.orank <= 300,
       "prior top100": E.prank <= 100, "prior top200": E.prank <= 200,
       "clinical: any Ph2+ trial": E.clin >= 0.45, "clinical: Ph3+/approved": E.clin >= 0.8,
       "genetic >= 0.8": E.gen >= 0.8, "genetic >= 0.5": E.gen >= 0.5,
       "experimental: animal >= 0.5": E.ani >= 0.5, "experimental: literature >= 0.9": E.lit >= 0.9}
FAM = {"OT": ["OT overall top100", "OT overall top200", "OT overall top300"], "prior": ["prior top100", "prior top200"],
       "clinical": ["clinical: any Ph2+ trial", "clinical: Ph3+/approved"], "genetic": ["genetic >= 0.8", "genetic >= 0.5"],
       "experimental": ["experimental: animal >= 0.5", "experimental: literature >= 0.9"]}
E["p"] = sum(sum(HYP[h].astype(float) for h in hs) / len(hs) for hs in FAM.values()) / len(FAM)   # share of hypotheses that include the gene
E["n_types"] = (E.clin >= 0.45).astype(int) + (E.gen >= 0.5).astype(int) + ((E.ani >= 0.5) | (E.lit >= 0.9)).astype(int)
def report(name, l):
    s = set(l)
    return f"{name:28s} " + " ".join(f"{int(HYP[h].reindex(l).fillna(False).sum()):4d}" for h in HYP) + f" | mean p {E.p.reindex(l).fillna(0).mean():.3f}"
