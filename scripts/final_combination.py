"""Submission 2: final combination of every team method.

Backbone: Montana's pipeline v2 (anchored list + all-gene table).
The v2 score is kept as it is:

    S = H * (0.8 + 0.4 * A*) + 0.3 * A* * (1 - H) - 0.2 * clinical_negative

H  = human evidence (Open Targets + Amass, = prior_targets_v2 after the drug-class rule). Used ONCE.
A* = consensus of the atlas / model evidence lines (replaces v2's single A):

    A* = sum_i w_i * s_i / sum_i w_i          (lines missing for a gene are left out of both sums)
    w_i = max(AUROC_i - 0.5, 0) * independence_i

    s_i in [0, 1] is the gene's score on line i; AUROC_i is measured here, on the 93 clinical
    labels of the v2 table, over atlas-expressed genes. Nothing is set by hand except
    independence_i (share of the line that is NOT Open Targets: 0.55 for the composite list).

Lines: v2 A (cross-fitted logistic), ML score (out-of-fold), pseudobulk DE, composite list,
Geneformer knockout list, ligand-receptor support.

Gene rules (every submitted gene):
  1. in the atlas and detected in >= 1% of the cells of at least one cell type;
  2. not an artefact (v2 hard_exclude), no negative clinical evidence.
  Alternative list only: 3. at least one atlas/model line supports the gene (A or ML in the top 10%
  of genes, or the gene is in the DE, composite, knockout or ligand-receptor list).

Selection: start from the v2 anchored 100, drop genes failing the rules, then the v2 swap rule
(outgoing among the 30 lowest S, never Phase 3+/approved; gain > 0.05; at most 10), order by S.

Run from the repo root:  python scripts/final_combination.py
Writes results/final/ (report.md, evidence table, alternative list) and top 100s/Submission_2_final.csv
"""
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

REPO = Path(__file__).resolve().parents[1]
T100 = REPO / "top 100s"
RES = REPO / "results"
OUT = RES / "final"
SNAP = REPO / "reference_inputs" / "final"   # tracked copies, used when results/ is absent (fresh clone)


def inp(*parts):
    """results/<parts> if a pipeline run made it, else the tracked snapshot in reference_inputs/final/."""
    p = RES.joinpath(*parts)
    return p if p.exists() else SNAP / parts[-1]

# v2 score constants (unchanged from pipeline v2, section 7 Q5 of the team guide)
C_BASE, C_A, C_ENTRY, C_NEG = 0.8, 0.4, 0.3, 0.2
# v2 swap rule (unchanged)
SWAP_POOL, SWAP_GAIN, SWAP_CAP, PROTECT_CLIN = 30, 0.05, 10, 0.8
MIN_PCT = 1.0            # atlas rule: detected in >= 1% of cells of at least one cell type
SUPPORT_PCT = 0.90       # A or ML in the top 10% of genes counts as an atlas/model line
INDEPENDENCE = {"A_v2": 1.0, "ml": 1.0, "de": 1.0, "composite": 0.55, "fm_ko": 1.0, "lr": 1.0}
LINES = list(INDEPENDENCE)
N_DRAWS, SEED = 1000, 0


def list_score(path, n=None):
    d = pd.read_csv(path)
    n = n or len(d)
    return pd.Series(1 - (d["rank"].to_numpy() - 1) / n, index=d["gene"]).groupby(level=0).max()


def md_table(d):
    d = d.astype(object).where(d.notna(), "")
    head = "| " + " | ".join(map(str, d.columns)) + " |\n|" + "---|" * len(d.columns)
    return head + "\n" + "\n".join("| " + " | ".join(map(str, r)) + " |" for r in d.itertuples(index=False))


def load():
    v = pd.read_csv(T100 / "v2_gene_scores_for_mixing_Montana.csv").drop_duplicates("gene").set_index("gene")
    det = pd.read_csv(inp("expression_filter", "detection.csv"), index_col=False).drop_duplicates("gene").set_index("gene")
    ml = pd.read_csv(T100 / "ml_data_score.csv").drop_duplicates("gene").set_index("gene")
    de = pd.read_csv(T100 / "baseline_ranked_all.csv")
    de = de[~de["stress_gene"].astype(bool)]                       # stress genes get no DE credit
    lr = pd.read_csv(inp("lr", "lr_gene_support.csv"))
    lr = lr[(lr["p_null"] < 0.05) & lr["gene_sig_up"].astype(bool)]  # significant pair, gene itself up
    prior = pd.read_csv(T100 / "prior_targets_v2.csv").drop_duplicates("symbol").set_index("symbol")

    t = pd.DataFrame(index=v.index)
    t["H"] = v["H"]
    t["clinical_negative"] = v["clinical_negative"].fillna(0)
    t["c_clinical"] = v["c_clinical"].fillna(0)
    t["c_genetics"] = v["c_genetics"].fillna(0)
    t["c_clinical_raw"] = prior["c_clinical"].reindex(t.index).fillna(0)
    t["drug"], t["stage"] = v["drug"], v["stage"]
    t["label"] = v["label"].fillna(0).astype(int)
    t["hard_exclude"] = v["hard_exclude"].notna()
    t["v2_eligible"] = v["eligible"].astype(bool)
    t["v2_score"] = v["score"]
    t["in_atlas"] = t.index.isin(det.index)
    t["max_pct_any_celltype"] = det["anylabel_max_pct"].reindex(t.index)
    t["expressed"] = t["max_pct_any_celltype"].fillna(0) >= MIN_PCT

    s = pd.DataFrame(index=t.index)
    s["A_v2"] = v["A"]
    s["ml"] = ml["ml_score_pct"].reindex(t.index)                  # NaN = gene not scored by the ML model
    s["de"] = pd.Series(1 - (np.arange(len(de))) / len(de), index=de["gene"]).groupby(level=0).max().reindex(t.index).fillna(0)
    s["composite"] = list_score(T100 / "geneformer_top100.csv").reindex(t.index).fillna(0)
    s["fm_ko"] = list_score(T100 / "model_top100.csv").reindex(t.index).fillna(0)
    lrs = (lr.groupby("gene")["pair_score"].max() / lr["pair_score"].max())
    s["lr"] = lrs.reindex(t.index).fillna(0)

    t["n_lines"] = ((s["A_v2"] >= SUPPORT_PCT).astype(int) + (s["ml"].fillna(0) >= SUPPORT_PCT).astype(int)
                    + (s[["de", "composite", "fm_ko", "lr"]] > 0).sum(axis=1))
    t["lines"] = [";".join(n for n, ok in zip(LINES, [r.A_v2 >= SUPPORT_PCT, (r.ml or 0) >= SUPPORT_PCT,
                                                     r.de > 0, r.composite > 0, r.fm_ko > 0, r.lr > 0]) if ok)
                  for r in s.fillna({"ml": 0}).itertuples()]
    return t, s


def measure_weights(t, s):
    """AUROC of each line on the 93 v2 clinical labels, atlas-expressed non-artefact genes."""
    uni = t["in_atlas"] & t["expressed"] & ~t["hard_exclude"]
    rows = []
    for ln in LINES:
        m = uni & s[ln].notna()
        auc = roc_auc_score(t.loc[m, "label"], s.loc[m, ln])
        rows.append({"line": ln, "n_genes_scored": int((s.loc[m, ln] > 0).sum()), "n_labels": int(t.loc[m, "label"].sum()),
                     "auroc": auc, "independence": INDEPENDENCE[ln], "raw_weight": max(auc - 0.5, 0) * INDEPENDENCE[ln]})
    w = pd.DataFrame(rows).set_index("line")
    w["weight"] = w["raw_weight"] / w["raw_weight"].sum()
    return w


def consensus(s, w):
    w = pd.Series(w).reindex(LINES)
    have = s[LINES].notna()
    return (s[LINES].fillna(0) * w).sum(axis=1) / (have * w).sum(axis=1)


def score(t, a):
    return t["H"] * (C_BASE + C_A * a) + C_ENTRY * a * (1 - t["H"]) - C_NEG * t["clinical_negative"]


def select(t, S, anchored, strict=False):
    ok = t["in_atlas"] & t["expressed"] & ~t["hard_exclude"] & (t["clinical_negative"] == 0)
    if strict:
        ok &= t["n_lines"] >= 1
    forced_out = [g for g in anchored if not ok.get(g, False)]
    cur = [g for g in anchored if g not in forced_out]
    pool = S[ok & t["v2_eligible"] & ~t.index.isin(anchored)].sort_values(ascending=False)
    incoming = list(pool.index)
    log = []
    for g in forced_out:                                   # fill the slots of removed genes
        new = incoming.pop(0)
        cur.append(new)
        log.append({"in": new, "out": g, "S_in": S[new], "S_out": S.get(g, np.nan), "why": "out fails a gene rule"})
    low = [g for g in S[cur].sort_values().index if t.at[g, "c_clinical"] < PROTECT_CLIN and g in anchored][:SWAP_POOL]
    n = 0
    for g in low:
        if n >= SWAP_CAP or not incoming:
            break
        new = incoming[0]
        if S[new] - S[g] > SWAP_GAIN:
            incoming.pop(0)
            cur[cur.index(g)] = new
            log.append({"in": new, "out": g, "S_in": S[new], "S_out": S[g], "why": "swap rule (gain > 0.05)"})
            n += 1
        else:
            break
    final = list(S[cur].sort_values(ascending=False).index)
    return final, pd.DataFrame(log)


def eval_sets(t):
    kegg, on = set(), False
    for line in (inp("reference", "kegg_hsa05321.txt")).read_text().splitlines():
        if line.startswith("GENE"):
            on, line = True, line[4:]
        elif line[:1].strip():
            on = False
        if on and ";" in line:
            kegg.add(line.split(";")[0].split()[-1])
    return {
        "approved": set(t.index[t["c_clinical_raw"] >= 0.9]),
        "phase3_plus": set(t.index[t["c_clinical_raw"] >= 0.8]),
        "genetics_only": set(t.index[(t["c_genetics"] >= 0.5) & (t["c_clinical_raw"] < 0.45)]),
        "kegg": kegg & set(t.index),
    }


def ndcg(lst, ref):
    disc = 1 / np.log2(np.arange(2, len(lst) + 2))
    dcg = sum(d for g, d in zip(lst, disc) if g in ref)
    return dcg / disc[:min(len(ref), len(lst))].sum()


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    t, s = load()
    anchored = pd.read_csv(T100 / "submission_v2_anchored_Montana.csv")["gene"].tolist()
    sub1 = pd.read_csv(T100 / "Submission_1.csv")["gene"].tolist()
    mltail = pd.read_csv(T100 / "Submission_LR_ml_tail.csv")["gene"].tolist()

    w = measure_weights(t, s)
    t["A_star"] = consensus(s, w["weight"])
    t["S"] = score(t, t["A_star"])
    final, swaps = select(t, t["S"], anchored)                       # submitted list
    relaxed, swaps_rel = select(t, t["S"], anchored, strict=True)    # alternative with rule 2
    assert len(final) == 100 == len(set(final))

    pd.DataFrame({"rank": range(1, 101), "gene": final}).to_csv(OUT / "Submission_2_final.csv", index=False)
    pd.DataFrame({"rank": range(1, 101), "gene": final}).to_csv(T100 / "Submission_2_final.csv", index=False)
    pd.DataFrame({"rank": range(1, 101), "gene": relaxed}).to_csv(OUT / "Submission_2_alt_strict_atlas_support.csv", index=False)

    ev = t.loc[final, ["S", "H", "A_star", "v2_score", "c_clinical", "c_genetics", "drug", "stage",
                       "max_pct_any_celltype", "n_lines", "lines"]].join(s.loc[final].add_prefix("s_"))
    ev.insert(0, "rank", range(1, 101))
    ev.insert(1, "rank_anchored", [anchored.index(g) + 1 if g in anchored else np.nan for g in final])
    ev.insert(2, "rank_sub1", [sub1.index(g) + 1 if g in sub1 else np.nan for g in final])
    ev.round(4).to_csv(OUT / "Submission_2_final_evidence.csv")
    allg = t.join(s.add_prefix("s_")).sort_values("S", ascending=False)
    allg.round(4).to_csv(OUT / "final_all_genes.csv")

    sets = eval_sets(t)
    lists = {"Submission 1 (scored 61.22)": sub1, "v2 anchored": anchored, "LR + ML tail": mltail,
             "Submission 2 final": final, "alt: strict atlas support (rule 2)": relaxed}
    rows = []
    for name, lst in lists.items():
        r = {"list": name, "overlap_sub1": len(set(lst) & set(sub1)), "overlap_anchored": len(set(lst) & set(anchored))}
        for k, ref in sets.items():
            r[f"{k} (n={len(ref)})"] = f"{len(set(lst) & ref)} / {ndcg(lst, ref):.3f}"
        r["atlas-expressed"] = int(sum(t["expressed"].get(g, False) for g in lst))
        r[">=1 atlas line"] = int(sum(t["n_lines"].get(g, 0) >= 1 for g in lst))
        r[">=2 atlas lines"] = int(sum(t["n_lines"].get(g, 0) >= 2 for g in lst))
        rows.append(r)
    ev_tab = pd.DataFrame(rows)

    # sensitivity: line weights x U(0.5, 1.5); leave one line out
    rng = np.random.default_rng(SEED)
    ov, freq = [], pd.Series(0, index=final)
    for _ in range(N_DRAWS):
        wd = w["weight"] * rng.uniform(0.5, 1.5, len(w))
        f, _ = select(t, score(t, consensus(s, wd / wd.sum())), anchored)
        ov.append(len(set(f) & set(final)))
        freq[[g for g in final if g in f]] += 1
    loo = []
    for ln in LINES:
        wd = w["weight"].copy(); wd[ln] = 0
        f, _ = select(t, score(t, consensus(s, wd / wd.sum())), anchored)
        rho = pd.Series(range(100), index=final).reindex(f).corr(pd.Series(range(100), index=f), method="spearman")
        loo.append({"line dropped": ln, "top-100 genes changed": 100 - len(set(f) & set(final)), "rank correlation (shared genes)": round(rho, 3)})
    Sv2 = t["v2_score"]
    moved = pd.DataFrame({"gene": final, "rank_final": range(1, 101)})
    moved["rank_anchored"] = [anchored.index(g) + 1 if g in anchored else np.nan for g in final]
    moved["moved"] = moved["rank_anchored"] - moved["rank_final"]
    moved = moved.join(t[["H", "A_star", "lines"]], on="gene").join(s["A_v2"], on="gene")

    md = ["# Submission 2 final combination: numbers\n", "Made by `scripts/final_combination.py`.\n",
          "## Line weights (measured, not set by hand)\n", md_table(w.round(3).reset_index()),
          "\n## Genes removed from the anchored list and swaps\n",
          md_table(swaps.round(3)) if len(swaps) else "none",
          "\n## Evaluation (hits@100 / NDCG@100; partly circular through H)\n", md_table(ev_tab),
          "\n## Sensitivity\n",
          f"- line weights x U(0.5, 1.5), {N_DRAWS} draws: top-100 overlap with the final list median {int(np.median(ov))}, 5th pct {int(np.percentile(ov, 5))}, min {min(ov)}",
          f"- genes in the top 100 in >= 95% of draws: {(freq >= 0.95 * N_DRAWS).sum()}",
          f"- least stable: {', '.join(f'{g} {v / N_DRAWS:.0%}' for g, v in freq.sort_values().head(8).items())}\n",
          md_table(pd.DataFrame(loo)),
          "\n## Largest moves against the anchored order\n",
          md_table(pd.concat([moved.dropna().sort_values("moved").head(10), moved.dropna().sort_values("moved").tail(10)]).round(3)),
          "\n## Gene rules on the final list\n",
          f"- in atlas: {int(t.loc[final, 'in_atlas'].sum())}/100; expressed (>= {MIN_PCT}% of one cell type): {int(t.loc[final, 'expressed'].sum())}/100",
          f"- atlas/model lines per gene: min {int(t.loc[final, 'n_lines'].min())}, median {t.loc[final, 'n_lines'].median():.0f}; genes with >= 2 lines: {int((t.loc[final, 'n_lines'] >= 2).sum())}",
          f"- H < 0.5 in the final list: {int((t.loc[final, 'H'] < 0.5).sum())}",
          "- final genes with no atlas/model line (kept; A* pushes them down): " + ", ".join(
              f"{g} (#{final.index(g) + 1}, max pct {t.at[g, 'max_pct_any_celltype']:.1f})" for g in final if t.at[g, "n_lines"] == 0),
          "- anchored genes removed for failing rule 1 or 3: " + ", ".join(
              f"{g} (max pct in any cell type {t['max_pct_any_celltype'].get(g, float('nan')):.2f})"
              for g in (swaps.loc[swaps["why"].str.startswith("out fails"), "out"] if len(swaps) else [])),
          "\n## Alternative with rule 2 (every gene needs >= 1 atlas/model line): `Submission_2_alt_strict_atlas_support.csv`\n",
          md_table(swaps_rel.round(3)) if len(swaps_rel) else "none", ""]
    (OUT / "report.md").write_text("\n".join(md))
    print("\n".join(md))


if __name__ == "__main__":
    main()
