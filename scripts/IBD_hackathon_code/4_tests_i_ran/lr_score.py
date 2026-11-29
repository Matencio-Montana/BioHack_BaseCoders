"""Crosstalk line: ligand-receptor pairs active between inflamed macrophages and fibroblasts."""
import re, os, numpy as np, pandas as pd
B = os.path.expanduser("~/biohack_out/")
lr = pd.read_csv("lr/omnipath_ligrec.tsv", sep="\t")
lr["n_src"] = lr.sources.str.count(";") + 1
lr = lr[(lr.n_src >= 5) & lr.source_genesymbol.notna() & lr.target_genesymbol.notna()]
lr = lr[~lr.source_genesymbol.str.contains("_") & ~lr.target_genesymbol.str.contains("_")]           # drop complexes
ECM = re.compile(r"^(COL\d|LAM[ABC]\d|FN1$|FBN\d|HSPG2$|VTN$|TNC$|TNXB$|NID\d|AGRN$|VCAN$|THBS\d|SPARC$|DCN$|BGN$|LUM$|ELN$|FBLN\d|VWF$|RELN$|HLA-|B2M$|CALM\d|APP$|PSAP$|GNAI\d|GNAS$)")
lr = lr[~lr.source_genesymbol.str.match(ECM) & ~lr.target_genesymbol.str.match(ECM)]
pairs = lr[["source_genesymbol", "target_genesymbol"]].drop_duplicates().rename(columns={"source_genesymbol": "L", "target_genesymbol": "R"})

d = pd.read_csv(B + "pseudobulk_de.csv"); d = d[(d.contrast == "CD_inflamed_vs_Healthy") & d.group.isin(["fibroblast", "macrophage"])]
T = d.pivot_table(index="gene", columns="group", values="t"); F = d.pivot_table(index="gene", columns="group", values="fdr")
up = {}
for g in ["fibroblast", "macrophage"]:
    sig = (F[g] < 0.05) & (T[g] > 0)
    up[g] = T[g].where(sig).rank(pct=True).fillna(0)          # 0..1 strength of induction; 0 if not significantly up
expr = {g: set(T.index[T[g].notna()]) for g in ["fibroblast", "macrophage"]}

rows = []
for L, R in pairs.itertuples(index=False):
    for S, Tg in [("macrophage", "fibroblast"), ("fibroblast", "macrophage"), ("macrophage", "macrophage"), ("fibroblast", "fibroblast")]:
        if L in expr[S] and R in expr[Tg]:
            uL, uR = up[S].get(L, 0), up[Tg].get(R, 0)
            if uL > 0 or uR > 0:
                s = (uL + uR) / 2 * (1.0 if S != Tg else 0.7)   # cross-type signalling counts fully, same-type 70%
                rows.append((L, R, S, Tg, uL, uR, s))
P = pd.DataFrame(rows, columns=["ligand", "receptor", "sender", "receiver", "ligand_up", "receptor_up", "score"]).sort_values("score", ascending=False)
P.to_csv("lr/crosstalk_pairs.csv", index=False)
g = pd.concat([P.groupby("ligand").score.max(), P.groupby("receptor").score.max()], axis=1).max(axis=1).sort_values(ascending=False)
best = {}
for r in P.itertuples():
    for x in (r.ligand, r.receptor):
        best.setdefault(x, f"{r.ligand}->{r.receptor} ({r.sender[:3]}->{r.receiver[:3]})")
out = pd.DataFrame({"gene": g.index, "crosstalk_score": g.values, "best_pair": [best[x] for x in g.index]})
out.to_csv("lr/crosstalk_genes.csv", index=False)
if __name__ == "__main__":
    print("well-supported ligand-receptor pairs:", len(pairs), "| active pairs:", len(P), "| genes scored:", len(out))
    print("\nTop 25 pairs:"); print(P.head(25).round(2).to_string(index=False))
    print("\nTop 40 genes:", ", ".join(out.gene.head(40)))
