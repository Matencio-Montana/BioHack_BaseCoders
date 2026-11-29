import sys; sys.path.insert(0, ".")
from base import *
lists, pr, de = raw_inputs()
# approximate the team's newer prior exclusions (mis-linked / co-medication / NSAID-COX)
for g in ["ADORA1", "ADORA2A", "ADORA2B", "ADORA3", "PTGS1", "PTGS2", "GUCY2C"]:
    if g in pr.index and pd.isna(pr.at[g, "exclude_reason"]): pr.at[g, "exclude_reason"] = "approx. newer prior exclusion"
comp = pd.read_csv(B + "all_components.csv", index_col=0); comp = comp[~comp.excluded.astype(bool)]
dee = pd.read_csv(B + "pseudobulk_de.csv")
sig = set(dee[(dee.contrast == "CD_inflamed_vs_Healthy") & (dee.fdr < 0.05) & (dee.lfc > 0.5)].gene)
pct = lambda s: s.rank(pct=True).fillna(0)
hand = (0.25*pct(comp.de_ivh.where(comp.de_ivh > 0)) + 0.08*pct(comp.de_ivu.where(comp.de_ivu > 0)) + 0.07*pct(comp.spec) + 0.05*comp.tractable)
data2 = [g for g in hand.sort_values(ascending=False).index if g in sig][:1500]
ml = pd.read_csv("ml_scores_variants.csv").set_index("gene").ml_both.sort_values(ascending=False).index[:1500].tolist()
fmz = pd.read_csv(B + "fm_scores.csv").set_index("gene").fm_score
fm_ft = fmz[fmz > 0].sort_values(ascending=False).index.tolist()
pd.DataFrame({"rank": range(1, len(ml)+1), "gene": ml}).to_csv("input_ml_score_top1500.csv", index=False)
pd.DataFrame({"rank": range(1, len(data2)+1), "gene": data2}).to_csv("input_composite_data_only_top1500.csv", index=False)
pd.DataFrame({"rank": range(1, len(fm_ft)+1), "gene": fm_ft}).to_csv("input_fm_finetuned_ko_z.csv", index=False)

approved = set(pr.index[(pr.c_clinical >= 0.9) & pr.exclude_reason.isna()]); ph2 = set(pr.index[(pr.c_clinical >= 0.6) & pr.exclude_reason.isna()]); gen = set(pr.index[pr.c_genetics >= 0.5])
KEY = ["TNF", "IL12B", "IL23A", "ITGA4", "ITGB7", "JAK1", "NR3C1", "DHFR", "S1PR1", "S1PR5", "NOD2", "ATG16L1", "IRGM", "IL23R", "TNFSF15", "OSMR"]
FAM_A = ("de", "fm_ko", "fm_ft"); 
configs = {
 "BASE (submitted method, reproduced)": ({"fm_ko": lists["fm_ko"], "readme2": lists["readme2"]}, {"prior": 1, "de": .4, "readme2": .25, "fm_ko": .15}, ("readme2",)),
 "A: swap raw KO list -> fine-tuned KO z":            ({"fm_ft": fm_ft, "readme2": lists["readme2"]}, {"prior": 1, "de": .4, "readme2": .25, "fm_ft": .15}, ("readme2",)),
 "B: A + composite -> data-only full list":           ({"fm_ft": fm_ft, "data2": data2}, {"prior": 1, "de": .4, "data2": .25, "fm_ft": .15}, ("data2",)),
 "C: B + ML line 0.25":                               ({"fm_ft": fm_ft, "data2": data2, "ml": ml}, {"prior": 1, "de": .4, "data2": .25, "fm_ft": .15, "ml": .25}, ("data2", "ml")),
 "D: B + ML line 0.4":                                ({"fm_ft": fm_ft, "data2": data2, "ml": ml}, {"prior": 1, "de": .4, "data2": .25, "fm_ft": .15, "ml": .4}, ("data2", "ml")),
 "E: keep composite, add ML 0.4 + fine-tuned KO":     ({"fm_ft": fm_ft, "readme2": lists["readme2"], "ml": ml}, {"prior": 1, "de": .4, "readme2": .25, "fm_ft": .15, "ml": .4}, ("readme2", "ml")),
}
res = {}
for name, (ex, w, fb) in configs.items():
    L = {"prior": lists["prior"], "de": lists["de"], **ex}
    R, excl = build(L, pr, de); t = support_table(R, fam_a=FAM_A, fam_b=fb)
    tp = ordered(rrf(R, w), t)[:100]; res[name] = tp
    sel = t.loc[tp]; unsup = [(g, i+1) for i, g in enumerate(tp) if not t.at[g, "prior_support"]]
    print(f"\n=== {name} ===")
    if name[0] != "B" or name.startswith("BASE"):
        pass
    b = res["BASE (submitted method, reproduced)"]
    print(f"  changed vs BASE: {100 - len(set(tp) & set(b))} | approved drug targets top20/50/100: {len(set(tp[:20])&approved)}/{len(set(tp[:50])&approved)}/{len(set(tp)&approved)} of {len(approved)}"
          f" | Ph2+: {len(set(tp)&ph2)} | genetic>=0.5: {len(set(tp)&gen)} | in DE list: {int(sel.rank_de.notna().sum())}")
    print("  no-prior genes in top 100 (gene, rank):", unsup or "none")
    print("  key gene ranks:", ", ".join(f"{g} {tp.index(g)+1 if g in tp else '-'}" for g in KEY))
    if not name.startswith("BASE"):
        print("  enters:", [g for g in tp if g not in b]); print("  leaves:", [g for g in b if g not in tp])
        print("  top 15:", tp[:15])
import json; json.dump(res, open("final_variants.json", "w"))
