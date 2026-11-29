"""
Compare a regenerated composite list with the tracked one (top 100s/geneformer_top100.csv).

Run: python scripts/composite/check_reproduction.py [path/to/submission_top100_<TAG>.csv]
Default path: results/composite/submission_top100_v5_ot_finetuned_2screens.csv
Exit code 0 only when the two lists are identical (same genes, same order).
"""
import os
import sys
import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.environ.get("BIOHACK_OUT", os.path.join(REPO, "results", "composite"))
TRACKED = os.path.join(REPO, "top 100s", "geneformer_top100.csv")
new_path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(OUT, "submission_top100_v5_ot_finetuned_2screens.csv")

ref = pd.read_csv(TRACKED).gene.tolist()
new = pd.read_csv(new_path).gene.tolist()
if not os.path.exists(os.path.join(OUT, "fm_scores.csv")):
    print("WARNING: no fm_scores.csv in", OUT, "- bio_hack.py ran WITHOUT the knockout score")

same_set = set(ref) & set(new)
same_pos = sum(a == b for a, b in zip(ref, new))
print(f"tracked: {TRACKED}\nnew:     {new_path}")
print(f"genes in common: {len(same_set)}/100 | same rank: {same_pos}/100")
if ref == new:
    print("IDENTICAL")
    sys.exit(0)
print("only in tracked:", sorted(set(ref) - same_set))
print("only in new:    ", sorted(set(new) - same_set))
first = next(i for i, (a, b) in enumerate(zip(ref, new)) if a != b)
print(f"first difference at rank {first + 1}: tracked {ref[first]}, new {new[first]}")
sys.exit(1)
