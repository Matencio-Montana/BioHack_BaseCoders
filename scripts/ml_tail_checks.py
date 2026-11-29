"""Checks behind the ML tie-breaker step (combine_rankings.py --ml-tail).

  1. How good is the ML score? Out-of-fold AUC against known IBD targets in the prior, next to the
     teammate's hand-weighted score and our pseudobulk DE rank.
  2. Which genes change, and through which line (ml / exp)?
  3. Null: the ML score is shuffled between genes N_NULL times. If the swaps came from the
     prior-evidence thresholds around the score and not from the score, the shuffled runs would
     reproduce them.
  4. Sensitivity of the swaps to the hand-set numbers (ML cut-off, line weight, protected head).
  5. Evidence table for every gene that enters or leaves.

None of this uses the hidden target list; AUC is against the prior's own labels.

Usage (repo root, venv active; run scripts/combine_rankings.py inputs first):
  python scripts/ml_tail_checks.py
Output: results/ml_eval/ml_tail_checks.md
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score

sys.path.insert(0, str(Path(__file__).resolve().parent))
import combine_rankings as C  # noqa: E402

OUT = C.RES / "ml_eval"
N_NULL = 200
SEED = 0


def run(tail=None, ml_series=None, **consts):
    """Top 100 with the given tail weights (None = step off) and optional replacement ML score."""
    saved = {k: getattr(C, k) for k in consts}
    read_csv, ml_file = pd.read_csv, str(C.ml_score_file())
    for k, v in consts.items():
        setattr(C, k, v)
    C.TAIL_WEIGHTS, C.APPROVED_FIRST = dict(tail or {}), False
    if ml_series is not None:
        def fake(path, *a, **kw):
            if str(path) == ml_file:
                return pd.DataFrame({"gene": ml_series.index, "ml_score_pct": ml_series.values})
            return read_csv(path, *a, **kw)
        pd.read_csv = fake
    try:
        R, *_ = C.load()
    finally:
        pd.read_csv = read_csv
    top = C.final_order(R, C.WEIGHTS, C.support_table(R))[:C.N_TOP]
    for k, v in saved.items():
        setattr(C, k, v)
    return top, R


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    W = C.ML_TAIL_WEIGHTS
    ml = pd.read_csv(C.ml_score_file()).drop_duplicates("gene").set_index("gene")
    pr = pd.read_csv(C.RES / "combined/prior_ibd/prior_targets_ibd.csv", index_col="symbol")
    de = pd.read_csv(C.RES / "pseudobulk/baseline_ranked_all.csv").set_index("gene")
    L = ["# ML tie-breaker step: checks", "",
         f"ML score file: `{C.ml_score_file().relative_to(C.REPO)}` ({len(ml)} genes). "
         "Labels are from the prior, not the hidden list.", ""]

    # 1. quality of the score
    p = pr.reindex(ml.index)
    y_clin = (p.c_clinical.fillna(0) >= 0.5).to_numpy()
    y_gen = (p.c_genetics.fillna(0) >= 0.5).to_numpy()
    de_s = (-de["rank"]).reindex(ml.index).fillna(-1e6).to_numpy()
    L += ["## 1. Out-of-fold quality of the score", "",
          f"Known drug targets (prior clinical >= 0.5): {int(y_clin.sum())}; genetic (>= 0.5): {int(y_gen.sum())}. "
          f"Expected drug targets in a random top 100: {y_clin.mean() * 100:.2f}.", "",
          "| score | AUC drug targets | avg. precision | AUC genetic | drug targets in top 100 | in top 10% |",
          "|---|---|---|---|---|---|"]
    for name, s in [("ML score (out-of-fold)", ml.ml_score_pct.to_numpy()),
                    ("teammate's hand-weighted score", ml.hand_score_pct.to_numpy()),
                    ("our pseudobulk DE rank", de_s)]:
        o = np.argsort(-s)
        L.append(f"| {name} | {roc_auc_score(y_clin, s):.3f} | {average_precision_score(y_clin, s):.3f} | "
                 f"{roc_auc_score(y_gen, s):.3f} | {int(y_clin[o[:100]].sum())} | {int(y_clin[o[:len(s) // 10]].sum())} |")

    # 2. what changes
    base, _ = run()
    full, R = run(W)
    ins, outs = [g for g in full if g not in base], [g for g in base if g not in full]
    L += ["", "## 2. What changes", "",
          f"- ranks 1-{C.KEEP_HEAD} identical: {full[:C.KEEP_HEAD] == base[:C.KEEP_HEAD]}",
          f"- in ({len(ins)}): {', '.join(f'{g} (#{full.index(g) + 1})' for g in ins)}",
          f"- out ({len(outs)}): {', '.join(f'{g} (was #{base.index(g) + 1})' for g in outs)}",
          f"- genes that stay but change rank: {sum(1 for g in base if g in full and base.index(g) != full.index(g))}",
          f"- line sizes: ml {len(R['ml'])}, exp {len(R['exp'])}"]
    for n in W:
        only, _ = run({n: W[n]})
        L.append(f"- `{n}` line alone brings in: {', '.join(g for g in only if g not in base)}")

    # 3. null
    rng = np.random.default_rng(SEED)
    ov, cnt = [], pd.Series(0, index=ins)
    for _ in range(N_NULL):
        sh = pd.Series(rng.permutation(ml.ml_score_pct.to_numpy()), index=ml.index)
        new = set(run(W, ml_series=sh)[0]) - set(base)
        ov.append(len(new & set(ins)))
        cnt[[g for g in ins if g in new]] += 1
    L += ["", f"## 3. Null: ML score shuffled between genes ({N_NULL} runs)", "",
          f"- real swaps reproduced per run: mean {np.mean(ov):.1f} of {len(ins)} (max {max(ov)})",
          "- how often each real incoming gene enters under a shuffled score: "
          + ", ".join(f"{g} {v:.0%}" for g, v in (cnt / N_NULL).items())]

    # 4. sensitivity
    L += ["", "## 4. Sensitivity to the hand-set numbers", "",
          "| setting | swaps | shared with the default swaps | extra genes |", "|---|---|---|---|"]
    for lab, tail, kw in [("ML top 5%", W, dict(ML_MIN_PCT=0.95)), ("ML top 15%", W, dict(ML_MIN_PCT=0.85)),
                          ("ML top 20%", W, dict(ML_MIN_PCT=0.80)),
                          ("line weight 0.15", {n: 0.15 for n in W}, {}), ("line weight 0.40", {n: 0.40 for n in W}, {}),
                          ("protect ranks 1-50", W, dict(KEEP_HEAD=50)), ("protect ranks 1-80", W, dict(KEEP_HEAD=80))]:
        new = set(run(tail, **kw)[0]) - set(base)
        L.append(f"| {lab} | {len(new)} | {len(new & set(ins))} | {', '.join(sorted(new - set(ins))) or 'none'} |")

    # 5. evidence for the swapped genes
    kegg = set(C.kegg_genes())
    prior_rank = R["prior"]   # rank in the prior after exclusions, as used by the fusion
    L += ["", "## 5. Evidence for the swapped genes", "",
          "| | gene | prior rank | clinical | genetics | literature | animal | DE rank | composite-list rank | ML pct | KEGG IBD |",
          "|---|---|---|---|---|---|---|---|---|---|---|"]
    num = lambda v, f="{:.2f}": "-" if pd.isna(v) else f.format(v)
    for lab, gs in [("in", ins), ("out", outs)]:
        for g in gs:
            L.append(f"| {lab} | {g} | {num(prior_rank.get(g, np.nan), '{:.0f}')} | {num(pr.c_clinical.get(g, np.nan))} | "
                     f"{num(pr.c_genetics.get(g, np.nan))} | {num(pr.c_literature.get(g, np.nan))} | "
                     f"{num(pr.c_animal.get(g, np.nan))} | {num(R['de'].get(g, np.nan), '{:.0f}')} | "
                     f"{num(R['readme2'].get(g, np.nan), '{:.0f}')} | {num(ml.ml_score_pct.get(g, np.nan))} | "
                     f"{'yes' if g in kegg else 'no'} |")
    (OUT / "ml_tail_checks.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
