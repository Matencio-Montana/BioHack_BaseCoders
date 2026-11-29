"""
Build the recommended list from the team's original fusion top 100.

1. Membership: 5 swaps. Each incoming gene is at least as strong as the outgoing gene on every evidence type
   (clinical, genetic, animal, literature), under every hidden-list hypothesis, in pathway membership and in
   Open Targets rank. SYK, CIITA, CYLD and IL6 also have atlas support (top-10% ML score).
   ATG16L1 is the one judgment call: it fills the only empty core pathway (autophagy) but has no atlas support.
2. Order: approved-drug targets first; then genes with more independent evidence types
   (clinical trial, genetic, experimental); ties by prior score.

Run: /opt/anaconda3/bin/python best_list.py   ->  ~/Desktop/SUBMISSION_BEST_top100.csv
"""
import glob
from robust_common import *
SWAPS = [("CUL1", "CYLD"), ("IFIH1", "CIITA"), ("IL27", "SYK"), ("LITAF", "ATG16L1"), ("CXCL1", "IL6")]      # (out, in)
PRANK = R["prior"]                                                     # prior rank after exclusions (same as the fusion uses)
H = pd.DataFrame(HYP).astype(int); EV = ["clin", "gen", "ani", "lit"]
new = list(ORIG)
for o, i in SWAPS:
    assert o in new and i not in new and E.clin[o] < 0.8
    assert all(E.at[i, c] >= E.at[o, c] - 0.05 for c in EV) and (H.loc[i] >= H.loc[o]).all() and E.n_path[i] >= E.n_path[o] and E.orank[i] <= E.orank[o], (o, i)
    new[new.index(o)] = i
key = lambda g: (-int(E.clin[g] >= 0.9), -int(E.n_types[g]), PRANK[g])
BEST = sorted(new, key=key)
assert len(BEST) == 100 and len(set(BEST)) == 100 and not (set(BEST) & set(excl))
pd.DataFrame({"rank": range(1, 101), "gene": BEST}).to_csv(D + "SUBMISSION_BEST_top100.csv", index=False)

def ap(l, h):
    rel = HYP[h].reindex(l).fillna(False).to_numpy().astype(float)
    return float((np.cumsum(rel) / np.arange(1, len(l) + 1) * rel).sum() / max(rel.sum(), 1))
L = {"original combined": ORIG, "ML tail (fallback)": FALLBACK, "NEW (best)": BEST}
print("HITS in the top 100 under each definition of the hidden list")
print(f"{'':22s}" + "".join(f"{n:>22s}" for n in L))
for h in HYP: print(f"{h:34s}" + "".join(f"{int(HYP[h].reindex(l).fillna(False).sum()):>18d}    " for l in L.values()))
print("\nRANKING QUALITY (average precision per evidence family)")
for f, hs in FAM.items(): print(f"{f:34s}" + "".join(f"{np.mean([ap(l, h) for h in hs]):>18.3f}    " for l in L.values()))
print("\nKEGG coverage (20 IBD-related pathways)")
for pw in ["Autophagy", "Antigen presentation", "Fc-gamma phagocytosis", "ECM-receptor", "NF-kB", "NOD-like receptor", "C-type lectin receptor", "IBD (reference pathway)"]:
    print(f"{pw:34s}" + "".join(f"{len(set(l) & S[pw]):>18d}    " for l in L.values()))
allk = set().union(*S.values())
print(f"{'pathways with >= 3 genes (of 20)':34s}" + "".join(f"{sum(len(set(l) & s) >= 3 for s in S.values()):>18d}    " for l in L.values()))
print(f"{'pathways with >= 1 gene (of 20)':34s}" + "".join(f"{sum(len(set(l) & s) >= 1 for s in S.values()):>18d}    " for l in L.values()))
print(f"{'genes in none of the 20':34s}" + "".join(f"{len(set(l) - allk):>18d}    " for l in L.values()))

# ---- independent pathway libraries (not used to choose anything)
KW = ["autophag", "interleukin", "cytokine", "chemokine", "toll-like", "nod-like", "nucleotide-binding oligomerization", "inflammasome", "nf-kappab", "nf-kb",
      "tnf", "tumor necrosis factor", "jak-stat", "jak/stat", "interferon", "th17", "t-helper 17", "antigen processing", "antigen presentation", "mhc class ii",
      "phagocyt", "fc gamma", "fc-gamma", "extracellular matrix", "collagen", "tgf-beta", "transforming growth factor", "integrin", "cell adhesion",
      "leukocyte migration", "neutrophil", "macrophage", "fibroblast", "wound healing", "fibrosis", "tight junction", "apoptosis", "necroptosis",
      "inflammatory bowel", "inflammatory response", "sphingosine", "unfolded protein", "oxidative stress", "defense response to bacterium", "lipopolysaccharide"]
print("\nINDEPENDENT LIBRARIES: IBD-related gene sets (name matches a fixed keyword list; 10-500 genes) with >= 3 list genes | breadth score | list genes in none")
for f in sorted(glob.glob(os.path.expanduser("~/combine_lab/holdout/*.txt"))):
    sets = {}
    for line in open(f):
        p = line.rstrip("\n").split("\t"); gs = {x for x in p[2:] if x}
        if 10 <= len(gs) <= 500 and ("Hallmark" in f or any(k in p[0].lower() for k in KW)): sets[p[0]] = gs
    u = set().union(*sets.values())
    row = "".join(f"{sum(len(set(l) & s) >= 3 for s in sets.values()):>8d} | {sum(min(len(set(l) & s), 5) / 5 for s in sets.values()) / len(sets):.3f} | {len(set(l) - u):>3d}     " for l in L.values())
    print(f"{os.path.basename(f)[:-4]:28s} ({len(sets):4d} sets) " + row)
print("\napproved targets in top 17:", sum(E.clin[g] >= 0.9 for g in BEST[:17]), "| OSMR rank:", BEST.index("OSMR") + 1, "| new genes at ranks:", {i: BEST.index(i) + 1 for o, i in SWAPS})
print("atlas support (top-10% ML score or in DESeq2 list):", {n: int(((E.ml.reindex(l) >= 0.9) | E.de_rank.reindex(l).notna()).sum()) for n, l in L.items()})
print("\nNEW top 100:"); print(", ".join(f"{i+1} {g}" for i, g in enumerate(BEST)))
