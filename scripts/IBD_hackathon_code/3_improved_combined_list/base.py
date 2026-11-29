"""Local reproduction of the team's combine_rankings.py logic (same functions), for testing variants."""
import re, os
import numpy as np, pandas as pd
D = os.path.expanduser("~/Desktop/"); B = os.path.expanduser("~/biohack_out/")
K = 60
WEIGHTS = {"prior": 1.0, "de": 0.4, "readme2": 0.25, "fm_ko": 0.15, "v1": 0.0}
PRIOR_SUPPORT_MAX = 1000
NEVER = re.compile(
    r"^MT-|^(RPL|RPS|MRPL|MRPS)\d|^RPLP\d$|^(IG[HKL][VDJC]|IGH[AGMDE]P?\d*$|JCHAIN$)"
    r"|^HB[ABDEGMQZ]\d?$|^(A[CLP]\d{6}\.\d+|LINC\d+|.*-AS\d)$"
    r"|^MIR\d+.*HG$|^SNHG\d+$|^(NEAT1|MALAT1|PVT1|XIST)$")

def raw_inputs():
    pr = pd.read_csv(D + "prior_targets_v2.csv").drop_duplicates("symbol").set_index("symbol")
    de = pd.read_csv(D + "baseline_ranked_all.csv").sort_values("rank")
    lists = {"prior": pr.sort_values("score", ascending=False).index.tolist(), "de": de.gene.tolist(),
             "fm_ko": pd.read_csv(D + "model_top100.csv").sort_values("rank").gene.tolist(),
             "readme2": pd.read_csv(D + "SUBMISSION_FINAL_top100.csv").sort_values("rank").gene.tolist(),
             "v1": pd.read_csv(D + "submission_v1_Montana.csv").sort_values("rank").gene.tolist()}
    return lists, pr, de

def exclusions(lists, pr, de):
    excl = pr["exclude_reason"].dropna().to_dict(); gen = pr["c_genetics"].to_dict()
    stress = set(de.loc[de["stress_gene"], "gene"])
    for g in set().union(*lists.values()):
        if g in excl: continue
        if NEVER.match(g): excl[g] = "never-target"
        elif g in stress and gen.get(g, 0) < 0.5: excl[g] = "stress"
    return excl, stress

def as_ranks(genes, drop=()):
    genes = [g for g in dict.fromkeys(genes) if g not in drop]
    return pd.Series(np.arange(1, len(genes) + 1), index=genes, dtype=float)

def build(lists, pr, de):
    excl, stress = exclusions(lists, pr, de)
    R = {n: as_ranks(g, excl) for n, g in lists.items()}
    R["de"] = as_ranks([g for g in lists["de"] if g not in stress], excl)
    return R, excl

def rrf(R, w, k=K):
    s = pd.Series(dtype=float)
    for n, r in R.items():
        if w.get(n, 0) > 0: s = s.add(w[n] / (k + r), fill_value=0)
    return s

def support_table(R, fam_a=("de", "fm_ko"), fam_b=("readme2",)):
    genes = sorted(set().union(*[R[n].index for n in R]))
    t = pd.DataFrame({f"rank_{n}": R[n].reindex(genes) for n in R}, index=genes)
    a = np.zeros(len(t), bool); b = np.zeros(len(t), bool)
    for n in fam_a:
        if n in R: a |= t[f"rank_{n}"].notna().to_numpy()
    for n in fam_b:
        if n in R: b |= t[f"rank_{n}"].notna().to_numpy()
    t["n_atlas_families"] = a.astype(int) + b.astype(int)
    t["prior_support"] = t["rank_prior"] <= PRIOR_SUPPORT_MAX
    t["single_data_line"] = ~t["prior_support"] & (t["n_atlas_families"] < 2)
    return t

def ordered(score, t):
    flag = t["single_data_line"].reindex(score.index).astype("boolean").fillna(True).astype(bool)
    df = pd.DataFrame({"score": score, "flag": flag})
    return df.sort_values(["flag", "score"], ascending=[True, False]).index.tolist()

def top(R, w, t=None, n=100, **kw):
    t = support_table(R, **kw) if t is None else t
    return ordered(rrf(R, w), t)[:n]
