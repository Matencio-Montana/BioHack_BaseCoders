import sys, json; sys.path.insert(0, ".")
from base import *; from kegg_sets import load
S = load(); lists, pr, de = raw_inputs()
for c in ["c_clinical", "c_genetics", "c_animal", "c_literature"]: pr[c] = pr[c].fillna(0)
for g in ["ADORA1", "ADORA2A", "ADORA2B", "ADORA3", "PTGS1", "PTGS2", "GUCY2C"]:
    if g in pr.index and pd.isna(pr.at[g, "exclude_reason"]): pr.at[g, "exclude_reason"] = "approx. newer prior exclusion"
ok = pr.exclude_reason.isna()
mlv = pd.read_csv("ml_scores_variants.csv").set_index("gene")
approved = set(pr.index[(pr.c_clinical >= .9) & ok]); ph2 = set(pr.index[(pr.c_clinical >= .6) & ok]); anyclin = set(pr.index[(pr.c_clinical > 0) & ok]); gen = set(pr.index[pr.c_genetics >= .5])
stress = set(de.loc[de.stress_gene, "gene"])

def exp_list(mlcol, min_ml=0.90):
    """experimental evidence (literature >= 0.9 or animal model >= 0.7) corroborated by the atlas (top 10% ML score)"""
    m = mlv[mlcol]; m = m[m >= m.quantile(min_ml)]
    g = [x for x in m.index if x in pr.index and ok.get(x, False) and x not in stress and (pr.at[x, "c_literature"] >= 0.9 or pr.at[x, "c_animal"] >= 0.7)]
    return sorted(g, key=lambda x: -m[x])
def ml_restricted(col, prior_order):
    sup = set(prior_order[:1000]); s = mlv[col]; s = s[s >= s.quantile(0.90)]
    return [g for g in s.sort_values(ascending=False).index if g in sup]

e = exp_list("ml_both")
print(f"experimental + atlas list: {len(e)} genes\n  top 45:", e[:45])

# ---- LOEO: does this line recover hidden clinical / genetic targets?
def prior_list(score): return score[ok].sort_values(ascending=False).index.tolist()
P = {"hide clinical": (1 - (1 - .8*pr.c_genetics)*(1 - .2*pr.c_animal)*(1 - .2*pr.c_literature), "ml_gen_only", [("approved", approved), ("Ph2+", ph2), ("any trial", anyclin)]),
     "hide genetics": (1 - (1 - .9*pr.c_clinical)*(1 - .2*pr.c_animal)*(1 - .2*pr.c_literature), "ml_clin_only", [("genetic", gen)])}
print("\nLEAVE-ONE-EVIDENCE-OUT, hidden targets in top 100 (head of 60 fixed, tail re-ranked)")
for name, (score, col, truths) in P.items():
    pl = prior_list(score)
    L = {"prior": pl, "de": lists["de"], "fm_ko": lists["fm_ko"], "ml": ml_restricted(col, pl), "exp": exp_list(col)}
    R, _ = build(L, pr, de); t = support_table(R, fam_b=("ml", "exp"))
    W = {"prior": 1, "de": .4, "fm_ko": .15}
    b = ordered(rrf(R, W), t)
    print(f" {name}: " + ", ".join(f"{tn} (of {len(ts)})" for tn, ts in truths))
    for vn, extra in [("base", {}), ("tail + ML 0.25", {"ml": .25}), ("tail + experimental 0.25", {"exp": .25}), ("tail + ML 0.25 + experimental 0.25", {"ml": .25, "exp": .25}), ("tail + ML 0.25 + experimental 0.4", {"ml": .25, "exp": .4})]:
        head = b[:60]; tail = [g for g in ordered(rrf(R, dict(W, **extra)), t) if g not in set(head)]; tp = (head + tail)[:100]
        print(f"   {vn:38s} " + "  |  ".join(f"{len(set(tp) & ts):3d}" for tn, ts in truths))

# ---- full prior
L = {**lists, "ml": ml_restricted("ml_both", lists["prior"]), "exp": e}
R, excl = build(L, pr, de); t = support_table(R)   # corroboration families unchanged: A = DE/fm_ko, B = readme2
W = {"prior": 1, "de": .4, "readme2": .25, "fm_ko": .15}
base = ordered(rrf(R, W), t)
allk = set().union(*S.values())
out = {}
for vn, extra in [("ML 0.25", {"ml": .25}), ("ML 0.25 + experimental 0.25", {"ml": .25, "exp": .25}), ("ML 0.25 + experimental 0.4", {"ml": .25, "exp": .4})]:
    head = base[:60]; tail = [g for g in ordered(rrf(R, dict(W, **extra)), t) if g not in set(head)]; tp = (head + tail)[:100]; out[vn] = tp
    ent = [g for g in tp if g not in base[:100]]; lef = [g for g in base[:100] if g not in tp]
    cov = sum(len(set(tp) & gs) >= 3 for gs in S.values())
    print(f"\n=== tail: {vn} ===  swaps {len(ent)} | approved {len(set(tp)&approved)}/17 | Ph2+ {len(set(tp)&ph2)} | any trial {len(set(tp)&anyclin)} | genetic {len(set(tp)&gen)} | KEGG IBD genes {len(set(tp)&S['IBD (reference pathway)'])} | pathways>=3 {cov}/20 | in no pathway {len(set(tp)-allk)}")
    print("  enters:", ent); print("  leaves:", lef)
b100 = base[:100]
print(f"\nBASE: approved {len(set(b100)&approved)}/17 | Ph2+ {len(set(b100)&ph2)} | any trial {len(set(b100)&anyclin)} | genetic {len(set(b100)&gen)} | KEGG IBD genes {len(set(b100)&S['IBD (reference pathway)'])} | in no pathway {len(set(b100)-allk)}")
json.dump(out, open("exp_variants.json", "w"))
