"""Leave-one-evidence-out test of the whole fusion: hide an evidence type from the prior, rebuild, count hidden targets found."""
import sys; sys.path.insert(0, ".")
from base import *
lists, pr, de = raw_inputs()
pr = pr.copy()
for c in ["c_clinical", "c_genetics", "c_animal", "c_literature"]: pr[c] = pr[c].fillna(0)
chk = 1 - (1 - .9*pr.c_clinical) * (1 - .8*pr.c_genetics) * (1 - .2*pr.c_animal) * (1 - .2*pr.c_literature)
print("prior formula check: max |reconstructed - score| over non-excluded genes =", round(float((chk - pr.score)[pr.exclude_reason.isna()].abs().max()), 4))

comp = pd.read_csv(B + "all_components.csv", index_col=0); comp = comp[~comp.excluded.astype(bool)]
dee = pd.read_csv(B + "pseudobulk_de.csv")
sig = set(dee[(dee.contrast == "CD_inflamed_vs_Healthy") & (dee.fdr < 0.05) & (dee.lfc > 0.5)].gene)
pct = lambda s: s.rank(pct=True).fillna(0)
hand = (0.25*pct(comp.de_ivh.where(comp.de_ivh > 0)) + 0.08*pct(comp.de_ivu.where(comp.de_ivu > 0)) + 0.07*pct(comp.spec) + 0.05*comp.tractable)
data2 = [g for g in hand.sort_values(ascending=False).index if g in sig][:1500]          # our pipeline, data only (no Open Targets)
ml = pd.read_csv("ml_scores_variants.csv").set_index("gene")
fmz = pd.read_csv(B + "fm_scores.csv").set_index("gene").fm_score
fm_ft = fmz[fmz > 0].sort_values(ascending=False).index.tolist()                         # fine-tuned KO, null-normalised
def ml_list(col, n=1500): return ml[col].sort_values(ascending=False).index[:n].tolist()

clin_all = set(pr.index[pr.c_clinical >= 0.6]); approved = set(pr.index[pr.c_clinical >= 0.9]); gen_all = set(pr.index[pr.c_genetics >= 0.5])
def prior_list(score): return score[pr.exclude_reason.isna()].sort_values(ascending=False).index.tolist()
P = {"hide clinical": (1 - (1 - .8*pr.c_genetics)*(1 - .2*pr.c_animal)*(1 - .2*pr.c_literature), "ml_gen_only", [("approved", approved), ("Ph2+", clin_all)]),
     "hide clinical + literature": (1 - (1 - .8*pr.c_genetics)*(1 - .2*pr.c_animal), "ml_gen_only", [("approved", approved), ("Ph2+", clin_all)]),
     "hide genetics": (1 - (1 - .9*pr.c_clinical)*(1 - .2*pr.c_animal)*(1 - .2*pr.c_literature), "ml_clin_only", [("genetic", gen_all)]),
     "hide genetics + literature": (1 - (1 - .9*pr.c_clinical)*(1 - .2*pr.c_animal), "ml_clin_only", [("genetic", gen_all)])}

def run(extra_lists, w, fam_b):
    L = {"prior": pl, "de": lists["de"], **extra_lists}
    R, excl = build(L, pr, de)
    return top(R, w, fam_a=("de", "fm_ko", "fm_ft"), fam_b=fam_b, n=200)

for name, (score, mlcol, truths) in P.items():
    pl = prior_list(score)
    variants = {
      "prior alone":                         ({}, {"prior": 1.0}, ()),
      "prior + DE (0.4)":                    ({}, {"prior": 1.0, "de": 0.4}, ()),
      "+ raw Geneformer KO list (0.15)":     ({"fm_ko": lists["fm_ko"]}, {"prior": 1, "de": .4, "fm_ko": .15}, ()),
      "+ fine-tuned KO z-scores (0.15)":     ({"fm_ft": fm_ft}, {"prior": 1, "de": .4, "fm_ft": .15}, ()),
      "+ our data-only composite (0.25)":    ({"data2": data2}, {"prior": 1, "de": .4, "data2": .25}, ("data2",)),
      "+ our data-only composite (0.4)":     ({"data2": data2}, {"prior": 1, "de": .4, "data2": .4}, ("data2",)),
      "+ ML score (0.25)":                   ({"ml": ml_list(mlcol)}, {"prior": 1, "de": .4, "ml": .25}, ("ml",)),
      "+ ML score (0.4)":                    ({"ml": ml_list(mlcol)}, {"prior": 1, "de": .4, "ml": .4}, ("ml",)),
      "+ ML score (0.6)":                    ({"ml": ml_list(mlcol)}, {"prior": 1, "de": .4, "ml": .6}, ("ml",)),
      "+ ML (0.4) + fine-tuned KO (0.15)":   ({"ml": ml_list(mlcol), "fm_ft": fm_ft}, {"prior": 1, "de": .4, "ml": .4, "fm_ft": .15}, ("ml",)),
      "+ ML (0.4) + data-only (0.25)":       ({"ml": ml_list(mlcol), "data2": data2}, {"prior": 1, "de": .4, "ml": .4, "data2": .25}, ("ml", "data2")),
    }
    hdr = " | ".join(f"{tn} top50/top100 (of {len(ts)})" for tn, ts in truths)
    print(f"\n=== {name} ===   hidden targets found:  {hdr}")
    for vn, (ex, w, fb) in variants.items():
        tp = run(ex, w, fb)
        print(f"  {vn:38s} " + "   |   ".join(f"{len(set(tp[:50]) & ts):3d} / {len(set(tp[:100]) & ts):3d}" for tn, ts in truths))
