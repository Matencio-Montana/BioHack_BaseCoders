import re
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "out" / "Ranking"
VAL = OUT / "validation"
EDA_TAB = ROOT / "out" / "DataAnalysis" / "tables"
EDA_DATA = ROOT / "out" / "DataAnalysis" / "data"

W_DATA_GRID = [0.0, 0.3, 0.5, 0.7]
MAX_KEGG_LOSS = 2
TOP = 100
DIVERSITY_CAP = 20
DIVERSITY_PENALTY = 0.9
PRIOR_RESCUE = 0.3
PRIOR_WEIGHTS = {"c_clinical": 0.90, "c_genetics": 0.80, "c_animal": 0.20, "c_literature": 0.20}
# Trials of dietary or symptom-relief compounds say nothing about IBD target biology
# (caffeine -> adenosine receptors, plecanatide -> GUCY2C for constipation).
NON_IBD_CLINICAL_DRUGS = {"CAFFEINE", "PLECANATIDE"}

HARD_PATTERNS = {
    "mitochondrial": r"^MT-",
    "ribosomal": r"^(RPL|RPS|MRPL|MRPS)\d|^RPLP\d$",
    "immunoglobulin": r"^(IG[HKL][VDJC]|IGH[AGMDE]P?\d*$|JCHAIN$)",
    "haemoglobin": r"^HB[ABDEGMQZ]\d?$",
    "unannotated": r"^(A[CLP]\d{6}\.\d+|LINC\d+|.*-AS\d|MALAT1|NEAT1)$",
    "epithelial_ambient": r"^(DEFA5|DEFA6|REG[134][AB]?|PLA2G2A|OLFM4|FABP[126]|APOA[14]|RBP2)$",
}
STRESS = re.compile(
    r"^(FOS\w*|JUN\w*|EGR\d|IER\d|ATF3|DUSP1|ZFP36|ZFP36L[12]|HSPA1[AB]|HSPA6|HSPA8|HSPH1|"
    r"HSP90AA1|DNAJB1|KLF[246]|NR4A[123]|PPP1R15A|CYR61|CCN1|BTG2|GADD45[BG]|RHOB|SRF)$"
)


def base_symbol(genes: pd.Series, known: set) -> pd.Series:
    stripped = genes.str.replace(r"-1$", "", regex=True)
    return stripped.where(genes.str.endswith("-1") & stripped.isin(known), genes)


def hard_exclusion(gene: str) -> str:
    for name, pat in HARD_PATTERNS.items():
        if re.search(pat, gene):
            return name
    return "stress" if STRESS.match(gene) else ""


def load_sets() -> dict:
    sets = {}
    for name, fname in [("kegg", "kegg_ibd.csv"), ("approved", "approved_ibd_targets.csv"),
                        ("controls", "controls.csv")]:
        f = VAL / fname
        if f.exists():
            sets[name] = set(pd.read_csv(f)["gene"].dropna().astype(str))
    return sets


def ndcg(ranked: list, rel: set, k: int) -> float:
    gains = [1 / np.log2(i + 2) for i, g in enumerate(ranked[:k]) if g in rel]
    ideal = sum(1 / np.log2(i + 2) for i in range(min(len(rel), k)))
    return sum(gains) / ideal if ideal else np.nan


def evaluate(ranked: list, table: pd.DataFrame, sets: dict) -> dict:
    top = table.set_index("gene").loc[ranked[:TOP]]
    row = {"data_supported_top100": int((top["c_data"] > 0).sum()),
           "prior_only_share_top100": float(((top["c_data"] <= 0) & (top["prior"] > 0)).mean()),
           "n_pathways_top100": int(top["pathway"].nunique()),
           "max_pathway_count_top100": int(top.loc[top["pathway"] != "other", "pathway"].value_counts().max()
                                           if (top["pathway"] != "other").any() else 0)}
    for name, rel in sets.items():
        for k in (20, 50, 100):
            row[f"{name}_hits@{k}"] = len(set(ranked[:k]) & rel)
            row[f"{name}_recall@{k}"] = len(set(ranked[:k]) & rel) / len(rel)
        row[f"{name}_ndcg@100"] = ndcg(ranked, rel, TOP)
    return row


def assign_pathway(genes: pd.Index, kegg: set) -> pd.Series:
    net = pd.read_csv(EDA_DATA / "q3_progeny_net.csv")
    net = net[net["weight"] > 0].sort_values("weight", ascending=False).drop_duplicates("target")
    progeny = net.set_index("target")["source"]
    path = pd.Series("other", index=genes)
    path[genes.isin(kegg)] = "KEGG_IBD"
    hit = genes.isin(progeny.index)
    path[hit] = progeny.reindex(genes[hit]).to_numpy()
    return path


def diversity_rerank(table: pd.DataFrame, score_col: str, n_out: int) -> list:
    pool = table.sort_values(score_col, ascending=False).head(n_out * 4)
    scores = pool.set_index("gene")[score_col].to_dict()
    path = pool.set_index("gene")["pathway"].to_dict()
    counts, chosen = {}, []
    remaining = list(pool["gene"])
    while remaining and len(chosen) < n_out:
        adj = {g: scores[g] * (DIVERSITY_PENALTY if path[g] != "other" and counts.get(path[g], 0) >= DIVERSITY_CAP
                               else 1.0) for g in remaining}
        best = max(remaining, key=lambda g: adj[g])
        chosen.append(best)
        remaining.remove(best)
        counts[path[best]] = counts.get(path[best], 0) + 1
    return chosen


def build_table() -> pd.DataFrame:
    prior = pd.read_csv(OUT / "prior_score.csv")
    drug = prior["clinical_source"].fillna("").str.split(":").str[1]
    strip = drug.isin(NON_IBD_CLINICAL_DRUGS)
    prior.loc[strip, "c_clinical"] = 0.0
    recomputed = 1 - np.prod([1 - w * prior[c].fillna(0) for c, w in PRIOR_WEIGHTS.items()], axis=0)
    prior.loc[strip, "prior"] = recomputed[strip]
    prior.loc[strip, "clinical_source"] = "stripped:" + prior.loc[strip, "clinical_source"]
    data = pd.read_csv(OUT / "data_score.csv")
    gene_table = pd.read_csv(EDA_TAB / "genefilter_gene_table.csv", usecols=["gene"])
    known = set(gene_table["gene"]) | set(prior["gene"])

    data["gene"] = base_symbol(data["gene"].astype(str), known)
    data = data.sort_values("c_data", ascending=False).drop_duplicates("gene")
    prior = prior.sort_values("prior", ascending=False).drop_duplicates("gene")

    t = prior.rename(columns={"exclude_reason": "prior_exclude"}).merge(
        data.rename(columns={"exclude_reason": "data_exclude"}), on="gene", how="outer")
    t["prior"] = t["prior"].fillna(0.0)
    t["c_data"] = t["c_data"].fillna(0.0)
    t["gene_filter_keep"] = t["gene_filter_keep"].astype("boolean").fillna(False)

    t["hard_exclude"] = t["gene"].map(hard_exclusion)
    filt_fail = ~t["gene_filter_keep"].astype(bool) & (t["prior"] < PRIOR_RESCUE)
    t.loc[(t["hard_exclude"] == "") & filt_fail, "hard_exclude"] = "gene_filter_no_prior"
    has_prior_excl = t["prior_exclude"].notna() & (t["prior_exclude"].astype(str) != "")
    t.loc[(t["hard_exclude"] == "") & has_prior_excl, "hard_exclude"] = "prior:" + t["prior_exclude"].astype(str)
    if "stress_gene" in t:
        t.loc[(t["hard_exclude"] == "") & t["stress_gene"].astype("boolean").fillna(False).astype(bool),
              "hard_exclude"] = "stress"
    return t


def main():
    t = build_table()
    sets = load_sets()
    t["pathway"] = assign_pathway(pd.Index(t["gene"]), sets.get("kegg", set())).to_numpy()
    cand = t[t["hard_exclude"] == ""].copy()
    print(f"universe {len(t)}, hard-excluded {int((t['hard_exclude'] != '').sum())}, candidates {len(cand)}")
    print(t.loc[t["hard_exclude"] != "", "hard_exclude"].str.split(":").str[0].value_counts().to_string())

    rows, rankings = [], {}
    for w in W_DATA_GRID:
        col = f"score_w{w}"
        cand[col] = 1 - (1 - cand["prior"]) * (1 - w * cand["c_data"])
        ranked = list(cand.sort_values([col, "prior", "c_data"], ascending=False)["gene"])
        rankings[w] = ranked
        pd.DataFrame({"rank": range(1, TOP + 1), "gene": ranked[:TOP]}).to_csv(OUT / f"alt_top100_w{w}.csv", index=False)
        rows.append({"w_data": w, "rerank": False, **evaluate(ranked, cand, sets)})
    val = pd.DataFrame(rows)

    ref_kegg = val.loc[val["w_data"] == 0, "kegg_hits@100"].iloc[0] if "kegg" in sets else None
    ok = val if ref_kegg is None else val[val["kegg_hits@100"] >= ref_kegg - MAX_KEGG_LOSS]
    w_best = float(ok["w_data"].max())
    print(f"chosen w_data = {w_best}")

    col = f"score_w{w_best}"
    reranked = diversity_rerank(cand, col, TOP)
    val = pd.concat([val, pd.DataFrame([{"w_data": w_best, "rerank": True, **evaluate(reranked, cand, sets)}])],
                    ignore_index=True)
    val.to_csv(OUT / "validation_table.csv", index=False)
    print(val.T.to_string())

    before = cand.set_index("gene").loc[rankings[w_best][:TOP], "pathway"].value_counts()
    after = cand.set_index("gene").loc[reranked, "pathway"].value_counts()
    pd.DataFrame({"before_rerank": before, "after_rerank": after}).fillna(0).astype(int) \
        .sort_values("after_rerank", ascending=False).to_csv(OUT / "pathway_counts_top100.csv")

    final = cand.set_index("gene").loc[reranked].reset_index()
    final.insert(0, "rank", np.arange(1, len(final) + 1))
    final["score"] = final[col]
    final["w_data"] = w_best
    final.to_csv(OUT / "ranking_final.csv", index=False)
    cand.sort_values(col, ascending=False).to_csv(OUT / "ranking_all_candidates.csv", index=False)
    t.loc[t["hard_exclude"] != ""].to_csv(OUT / "hard_excluded.csv", index=False)

    comp = {"prior_only_w0": set(rankings[0.0][:TOP])}
    base_f = OUT / "pseudobulk" / "baseline_top100.csv"
    if base_f.exists():
        comp["de_baseline"] = set(pd.read_csv(base_f)["gene"])
    final_set = set(final["gene"])
    overlap = pd.DataFrame([{"comparator": k, "overlap_top100": len(final_set & v),
                             **{f"{s}_hits@100": len(v & rel) for s, rel in sets.items()}}
                            for k, v in comp.items()])
    overlap.to_csv(OUT / "comparison_overlap.csv", index=False)
    print(overlap.to_string(index=False))


if __name__ == "__main__":
    main()
