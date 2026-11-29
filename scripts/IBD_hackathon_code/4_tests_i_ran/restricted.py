import sys; sys.path.insert(0, ".")
from base import *
lists, pr, de = raw_inputs()
for c in ["c_clinical", "c_genetics", "c_animal", "c_literature"]: pr[c] = pr[c].fillna(0)
for g in ["ADORA1", "ADORA2A", "ADORA2B", "ADORA3", "PTGS1", "PTGS2", "GUCY2C"]:
    if g in pr.index and pd.isna(pr.at[g, "exclude_reason"]): pr.at[g, "exclude_reason"] = "approx. newer prior exclusion"
mlv = pd.read_csv("ml_scores_variants.csv").set_index("gene")
fmz = pd.read_csv(B + "fm_scores.csv").set_index("gene").fm_score
fm_ft = fmz[fmz > 0].sort_values(ascending=False).index.tolist()
ok = pr.exclude_reason.isna()
approved = set(pr.index[(pr.c_clinical >= 0.9) & ok]); ph2 = set(pr.index[(pr.c_clinical >= 0.6) & ok]); gen = set(pr.index[pr.c_genetics >= 0.5])
FAM_A = ("de", "fm_ko", "fm_ft")
def ml_restricted(col, prior_order, n_prior=1000, top_frac=0.10):
    sup = set(prior_order[:n_prior]); s = mlv[col]
    s = s[s >= s.quantile(1 - top_frac)]                      # only the top 10% by ML score vote
    return [g for g in s.sort_values(ascending=False).index if g in sup]

# ---------- LOEO ----------
def prior_list(score): return score[ok].sort_values(ascending=False).index.tolist()
P = {"hide clinical": (1 - (1 - .8*pr.c_genetics)*(1 - .2*pr.c_animal)*(1 - .2*pr.c_literature), "ml_gen_only", [("approved", approved), ("Ph2+", ph2)]),
     "hide genetics": (1 - (1 - .9*pr.c_clinical)*(1 - .2*pr.c_animal)*(1 - .2*pr.c_literature), "ml_clin_only", [("genetic", gen)])}
print("LEAVE-ONE-EVIDENCE-OUT (hidden targets in top50 / top100)")
for name, (score, col, truths) in P.items():
    pl = prior_list(score); mr = ml_restricted(col, pl)
    V = {"prior + DE + raw KO list (as submitted, minus composite)": ({"fm_ko": lists["fm_ko"]}, {"prior": 1, "de": .4, "fm_ko": .15}),
         "  + restricted ML 0.25": ({"fm_ko": lists["fm_ko"], "mlr": mr}, {"prior": 1, "de": .4, "fm_ko": .15, "mlr": .25}),
         "  + restricted ML 0.4":  ({"fm_ko": lists["fm_ko"], "mlr": mr}, {"prior": 1, "de": .4, "fm_ko": .15, "mlr": .4}),
         "  + restricted ML 0.4, KO list -> fine-tuned z": ({"fm_ft": fm_ft, "mlr": mr}, {"prior": 1, "de": .4, "fm_ft": .15, "mlr": .4})}
    print(f" {name}: " + ", ".join(f"{tn} (of {len(ts)})" for tn, ts in truths))
    for vn, (ex, w) in V.items():
        R, _ = build({"prior": pl, "de": lists["de"], **ex}, pr, de); t = support_table(R, fam_a=FAM_A, fam_b=("mlr",))
        tp = ordered(rrf(R, w), t)[:100]
        print(f"   {vn:58s} " + "  |  ".join(f"{len(set(tp[:50])&ts):3d} / {len(set(tp)&ts):3d}" for tn, ts in truths))

# ---------- full prior ----------
mr = ml_restricted("ml_both", lists["prior"])
print(f"\nrestricted ML list: {len(mr)} prior-supported genes in the top 10% by ML score")
pd.DataFrame({"rank": range(1, len(mr)+1), "gene": mr}).to_csv("input_ml_prior_supported.csv", index=False)
KEY = ["TNF", "IL12B", "IL23A", "ITGA4", "ITGB7", "JAK1", "NR3C1", "DHFR", "S1PR1", "S1PR5", "NOD2", "IL23R", "TNFSF15", "OSMR"]
C = {"BASE (as submitted, reproduced)": ({"fm_ko": lists["fm_ko"], "readme2": lists["readme2"]}, {"prior": 1, "de": .4, "readme2": .25, "fm_ko": .15}),
     "F1: BASE + restricted ML 0.25": ({"fm_ko": lists["fm_ko"], "readme2": lists["readme2"], "mlr": mr}, {"prior": 1, "de": .4, "readme2": .25, "fm_ko": .15, "mlr": .25}),
     "F2: BASE + restricted ML 0.4":  ({"fm_ko": lists["fm_ko"], "readme2": lists["readme2"], "mlr": mr}, {"prior": 1, "de": .4, "readme2": .25, "fm_ko": .15, "mlr": .4}),
     "F3: F1 with KO list -> fine-tuned z": ({"fm_ft": fm_ft, "readme2": lists["readme2"], "mlr": mr}, {"prior": 1, "de": .4, "readme2": .25, "fm_ft": .15, "mlr": .25})}
res = {}
for name, (ex, w) in C.items():
    R, _ = build({"prior": lists["prior"], "de": lists["de"], **ex}, pr, de); t = support_table(R, fam_a=FAM_A, fam_b=("readme2",))
    tp = ordered(rrf(R, w), t)[:100]; res[name] = tp; b = res["BASE (as submitted, reproduced)"]
    unsup = [(g, i+1) for i, g in enumerate(tp) if not t.at[g, "prior_support"]]
    print(f"\n=== {name} ===\n  changed vs BASE: {100-len(set(tp)&set(b))} | approved top20/50/100: {len(set(tp[:20])&approved)}/{len(set(tp[:50])&approved)}/{len(set(tp)&approved)} | Ph2+: {len(set(tp)&ph2)} | genetic: {len(set(tp)&gen)} | no-prior genes: {unsup}")
    print("  key ranks:", ", ".join(f"{g} {tp.index(g)+1 if g in tp else '-'}" for g in KEY))
    if name[0] == "F":
        print("  enters:", [g for g in tp if g not in b]); print("  leaves:", [g for g in b if g not in tp])
import json; json.dump(res, open("restricted_variants.json", "w"))
