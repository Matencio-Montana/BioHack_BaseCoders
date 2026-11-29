"""Decision rule for submission 2: compare the v2 list with the submission-1 list on hit-recovery proxies.

Usage (from repo root):
  python src/ranking_v2/compare.py --submitted path/to/submission1.csv
  python src/ranking_v2/compare.py            (no submission-1 CSV: compares with v1 and J's v5)
Output: printed verdict + out/RankingV2/compare_report.md
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1].parent
SUB = ROOT / "submissions"
OUT = ROOT / "out/RankingV2"
VAL = ROOT / "out/Ranking/validation"
DEFAULT_REFS = {"v1_Montana": SUB / "submission_v1_Montana.csv",
                "v5_J": SUB / "submission_top100_v5_ot_finetuned_2screens_J.csv"}
MAX_LOSS = 1


def read_list(path):
    d = pd.read_csv(path)
    d.columns = [c.strip().lower() for c in d.columns]
    return list(d.sort_values("rank")["gene"].astype(str).str.strip())[:100]


def reference_sets():
    he = pd.read_csv(OUT / "human_evidence.csv")
    approved = set(pd.read_csv(VAL / "approved_ibd_targets.csv")["gene"])
    late = set(he.loc[he["c_clinical_raw"] >= 0.8, "gene"])
    genetics = set(he.loc[(he["c_genetics"] >= 0.5) & (he["c_clinical_raw"] < 0.45), "gene"])
    kegg = set(pd.read_csv(VAL / "kegg_ibd.csv")["gene"])
    return {"approved": approved, "phase3_plus": late, "genetics_only": genetics, "kegg": kegg}


def ndcg(ranked, rel, k=100):
    gains = sum(1 / np.log2(i + 2) for i, g in enumerate(ranked[:k]) if g in rel)
    ideal = sum(1 / np.log2(i + 2) for i in range(min(len(rel), k)))
    return gains / ideal if ideal else 0.0


def metrics(ranked, sets):
    row = {}
    for name, s in sets.items():
        row[f"{name}_hits"] = len(set(ranked) & s)
    row["approved_ndcg"] = round(ndcg(ranked, sets["approved"]), 4)
    row["phase3_plus_ndcg"] = round(ndcg(ranked, sets["phase3_plus"]), 4)
    return row


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--submitted", help="CSV of the list that scored 61.22 (rank,gene)")
    ap.add_argument("--v2", default=str(SUB / "submission_v2.csv"))
    args = ap.parse_args()

    sets = reference_sets()
    v2 = read_list(args.v2)
    refs = {"submission1": read_list(args.submitted)} if args.submitted else {n: read_list(p) for n, p in DEFAULT_REFS.items() if p.exists()}
    rows = {"v2": metrics(v2, sets)} | {n: metrics(r, sets) for n, r in refs.items()}
    table = pd.DataFrame(rows).T

    keys = ["approved_hits", "phase3_plus_hits", "genetics_only_hits"]
    best = table.drop(index="v2").max()
    losses = {k: int(best[k] - table.at["v2", k]) for k in keys}
    ndcg_ok = table.at["v2", "approved_ndcg"] >= best["approved_ndcg"] - 0.02
    verdict = "SUBMIT v2" if all(v <= MAX_LOSS for v in losses.values()) and ndcg_ok else "KEEP submission 1 + rationale v2"

    lines = ["# v2 vs reference lists", "",
             f"Reference: {'submission-1 CSV ' + args.submitted if args.submitted else 'v1 (Montana) and v5 (J); submission-1 CSV not given'}", "",
             table.to_markdown() if hasattr(table, "to_markdown") else table.to_string(), "",
             f"Losses of v2 vs the best reference on each recall proxy: {losses} (allowed ≤ {MAX_LOSS})",
             f"Approved NDCG v2 {table.at['v2', 'approved_ndcg']} vs best {best['approved_ndcg']} (allowed drop 0.02)", "",
             f"**Verdict: {verdict}**", ""]
    for n, r in refs.items():
        lines += [f"## v2 vs {n}", f"- overlap: {len(set(v2) & set(r))}/100",
                  f"- only in v2: {', '.join(g for g in v2 if g not in r)}",
                  f"- only in {n}: {', '.join(g for g in r if g not in v2)}", ""]
    missing = sorted(sets["approved"] - set(v2))
    lines += [f"Approved IBD targets missing from v2: {', '.join(missing) if missing else 'none'}"]
    (OUT / "compare_report.md").write_text("\n".join(lines), encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
