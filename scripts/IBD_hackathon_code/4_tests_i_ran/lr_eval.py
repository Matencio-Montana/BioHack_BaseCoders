import sys, json; sys.path.insert(0, ".")
from base import *
from sklearn.metrics import roc_auc_score
lists, pr, de = raw_inputs()
for c in ["c_clinical", "c_genetics", "c_animal", "c_literature"]: pr[c] = pr[c].fillna(0)
for g in ["ADORA1", "ADORA2A", "ADORA2B", "ADORA3", "PTGS1", "PTGS2", "GUCY2C"]:
    if g in pr.index and pd.isna(pr.at[g, "exclude_reason"]): pr.at[g, "exclude_reason"] = "approx. newer prior exclusion"
ok = pr.exclude_reason.isna(); stress = set(de.loc[de.stress_gene, "gene"])
xt = pd.read_csv("lr/crosstalk_genes.csv").set_index("gene").crosstalk_score
mlv = pd.read_csv("ml_scores_variants.csv").set_index("gene")
approved = set(pr.index[(pr.c_clinical >= .9) & ok]); ph2 = set(pr.index[(pr.c_clinical >= .6) & ok]); anyclin = set(pr.index[(pr.c_clinical > 0) & ok]); gen = set(pr.index[pr.c_genetics >= .5])

# 1) standalone value among expressed genes
U = mlv.index
y_c = U.isin(list(anyclin)); y_g = U.isin(list(gen))
s_xt = xt.reindex(U).fillna(0).to_numpy()
print("Standalone (all expressed genes):          AUC any-trial  AUC genetic   known targets in its top 100 (trial / genetic)")
t100 = xt.index[:100]
print(f"  crosstalk score                              {roc_auc_score(y_c, s_xt):.3f}        {roc_auc_score(y_g, s_xt):.3f}        {len(set(t100)&anyclin)} / {len(set(t100)&gen)}")
m = mlv.ml_both; t100m = m.sort_values(ascending=False).index[:100]
print(f"  ML score (for comparison, out-of-fold)       {roc_auc_score(y_c, m.to_numpy()):.3f}        {roc_auc_score(y_g, m.to_numpy()):.3f}        {len(set(t100m)&anyclin)} / {len(set(t100m)&gen)}")
print(f"  crosstalk genes: {len(xt)}; of these with ML top-10% support: {int((mlv.ml_both.reindex(xt.index) >= mlv.ml_both.quantile(.9)).sum())}")

def xt_list(min_score=0.45): return [g for g in xt[xt >= min_score].index if g not in stress and ok.get(g, True)]
def exp_list(col):
    mm = mlv[col]; mm = mm[mm >= mm.quantile(.90)]
    return sorted([x for x in mm.index if x in pr.index and ok.get(x, False) and x not in stress and (pr.at[x, "c_literature"] >= 0.9 or pr.at[x, "c_animal"] >= 0.7)], key=lambda x: -mm[x])
def ml_restricted(col, prior_order):
    sup = set(prior_order[:1000]); s = mlv[col]; s = s[s >= s.quantile(.90)]
    return [g for g in s.sort_values(ascending=False).index if g in sup]
print(f"\ncrosstalk line: {len(xt_list())} genes with score >= 0.45")

# 2) LOEO with head 60 fixed
def prior_list(score): return score[ok].sort_values(ascending=False).index.tolist()
P = {"hide clinical": (1 - (1 - .8*pr.c_genetics)*(1 - .2*pr.c_animal)*(1 - .2*pr.c_literature), "ml_gen_only", [("approved", approved), ("Ph2+", ph2), ("any trial", anyclin)]),
     "hide genetics": (1 - (1 - .9*pr.c_clinical)*(1 - .2*pr.c_animal)*(1 - .2*pr.c_literature), "ml_clin_only", [("genetic", gen)])}
print("\nLEAVE-ONE-EVIDENCE-OUT: hidden targets in the top 100 (top 60 fixed, tail re-ranked)")
for name, (score, col, truths) in P.items():
    pl = prior_list(score)
    L = {"prior": pl, "de": lists["de"], "fm_ko": lists["fm_ko"], "ml": ml_restricted(col, pl), "exp": exp_list(col), "xt": xt_list()}
    R, _ = build(L, pr, de); t = support_table(R, fam_b=("ml", "exp", "xt"))
    W = {"prior": 1, "de": .4, "fm_ko": .15}; b = ordered(rrf(R, W), t)
    print(f" {name}: " + ", ".join(f"{tn} (of {len(ts)})" for tn, ts in truths))
    for vn, extra in [("base", {}), ("tail + crosstalk 0.25", {"xt": .25}), ("tail + ML + experimental (previous proposal)", {"ml": .25, "exp": .25}),
                      ("tail + ML + experimental + crosstalk 0.15", {"ml": .25, "exp": .25, "xt": .15}), ("tail + ML + experimental + crosstalk 0.25", {"ml": .25, "exp": .25, "xt": .25})]:
        head = b[:60]; tail = [g for g in ordered(rrf(R, dict(W, **extra)), t) if g not in set(head)]; tp = (head + tail)[:100]
        print(f"   {vn:46s} " + "  |  ".join(f"{len(set(tp) & ts):3d}" for tn, ts in truths))

# 3) full prior: what would change
L = {**lists, "ml": ml_restricted("ml_both", lists["prior"]), "exp": exp_list("ml_both"), "xt": xt_list()}
R, excl = build(L, pr, de); t = support_table(R)
W = {"prior": 1, "de": .4, "readme2": .25, "fm_ko": .15}; order = ordered(rrf(R, W), t); base = order[:100]
def variant(TW):
    head = order[:60]; cands = [g for g in ordered(rrf(R, {**W, **TW}), t) if g not in set(head)]
    keep = [g for g in order[60:100] if pr.c_clinical.get(g, 0) >= 0.8]
    fill = [g for g in cands if g not in set(keep)][:40 - len(keep)]; ch = set(keep) | set(fill)
    return head + [g for g in cands if g in ch]
prev = variant({"ml": .25, "exp": .25})
for nm, TW in [("previous proposal + crosstalk 0.15", {"ml": .25, "exp": .25, "xt": .15}), ("previous proposal + crosstalk 0.25", {"ml": .25, "exp": .25, "xt": .25})]:
    v = variant(TW)
    print(f"\n=== {nm} ===  vs previous proposal: enters {[g for g in v if g not in prev]} | leaves {[g for g in prev if g not in v]}")
    print("   vs submitted: enters", [g for g in v if g not in base], "\n                 leaves", [g for g in base if g not in v])
    print(f"   approved {len(set(v)&approved)}/17 | Ph2+ {len(set(v)&ph2)} | genetic {len(set(v)&gen)} | OSM in list: {'OSM' in v}")
print("\nWhy OSM is or isn't in: prior rank", int(R['prior'].get('OSM', -1)), "| prior-supported:", bool(t.at['OSM', 'prior_support']), "| single_data_line flag:", bool(t.at['OSM', 'single_data_line']), "| in DE list:", 'OSM' in R['de'].index, "| in composite:", 'OSM' in R['readme2'].index)
