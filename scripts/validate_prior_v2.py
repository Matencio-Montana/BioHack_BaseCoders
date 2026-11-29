"""Validation of the v2 prior-evidence ranking.

1. Parameter variants: Phase 3 = 0.7 vs 0.8, academic factor 0.5 vs 0.7.
   Reports top-100 turnover and where watched genes land.
2. Weight sensitivity: 1,000 draws, each weight independently multiplied by
   U(0.75, 1.25) (capped at 0.99). Reports top-100 overlap with the baseline
   and how often each gene stays in the top 100 (stable core vs borderline).
   Drop-one-component: each weight set to 0 in turn.
3. Recall against references:
   a. KEGG pathway hsa05321 "Inflammatory bowel disease" (curated outside Open
      Targets; also a rough proxy for functional coverage).
   b. FDA/EMA-approved IBD drug targets: active authorisations whose indication
      text names Crohn's disease / ulcerative colitis (Amass RegulatoryCore),
      mapped to targets through Open Targets drug mechanisms. Independent of the
      Open Targets indication mapping used in scoring.
   c. Leave-one-source-out: rank by genetics alone / clinical alone and measure
      recall of the other source's positives, to see how far each predicts the other.
   Recall@20/50/100 for v2, and v1 for comparison.
4. Circularity: share of the top 100 whose support comes only from Open Targets.

Cost: two RegulatoryCore searches at limit 100 (~$0.50), cached after the first run.
Output: results/prior_evidence/v2/validation_report.md
        results/prior_evidence/v2/sensitivity_gene_frequency.csv
        results/reference/  (KEGG and regulatory reference sets)
"""
import copy
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import requests

import merge_prior_evidence_v2 as v2

REF = v2.RES / "reference"
OUT = v2.OUT
OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"
WATCH = ["CCR9", "MADCAM1", "IL36R", "NOD2", "IL23R", "TNFSF15", "IL6", "PTGS2", "PPARG", "JAK1"]
IBD_IND = re.compile(r"crohn|ulcerative colitis|inflammatory bowel", re.I)


def top_set(ranked, n=100):
    return list(ranked[ranked["rank"].notna()].index[:n])


def rank_of(ranked, g):
    return int(ranked.at[g, "rank"]) if g in ranked.index and pd.notna(ranked.at[g, "rank"]) else None


# ---------------------------------------------------------------- references
def kegg_ibd():
    path = REF / "kegg_hsa05321.txt"
    if not path.exists():
        txt = requests.get("https://rest.kegg.jp/get/hsa05321", timeout=60).text
        path.write_text(txt)
    txt, genes, in_gene = path.read_text(), set(), False
    for line in txt.splitlines():
        if line.startswith("GENE"):
            in_gene, line = True, line[4:]
        elif line[:1] != " ":
            in_gene = False
        if in_gene:
            m = re.match(r"\s+\d+\s+([A-Za-z0-9\-]+);", line)
            if m:
                genes.add(m.group(1))
    return genes


def regulatory_ibd_targets():
    path = REF / "regcore_ibd_approved.json"
    if not path.exists():
        sys.path.insert(0, str(Path(__file__).parent))
        import amass_ibd_targets as am
        api = am.Amass(am.load_key())
        recs = []
        for q in ["Crohn's disease", "ulcerative colitis"]:
            recs += api.call("GET", "/cores/regulatorycore/records", params={
                "query": q, "limit": 100, "authorizationStatus": ["ACTIVE", "CONDITIONAL"]})
        print(f"RegulatoryCore credits used: {api.credits:.0f}")
        path.write_text(json.dumps(recs))
    recs = json.loads(path.read_text())
    subs = set()
    for r in recs:
        if IBD_IND.search(r.get("therapeuticIndication") or ""):
            for s in re.split(r",|;| and |/", r.get("activeSubstance") or ""):
                if s.strip():
                    subs.add(v2.SALT_RE.sub(" ", s).strip().upper())
    # map substances -> targets via Open Targets drug search + mechanisms (free API)
    cache = REF / "ot_drug_targets.json"
    m = json.loads(cache.read_text()) if cache.exists() else {}
    q = """query($q:String!){ search(queryString:$q, entityNames:["drug"], page:{index:0,size:1}){
            hits{ id name object{ ... on Drug { mechanismsOfAction{ rows{ targets{ approvedSymbol } } } } } } } }"""
    for s in sorted(subs - set(m)):
        hits = requests.post(OT_URL, json={"query": q, "variables": {"q": s}}, timeout=60).json()["data"]["search"]["hits"]
        rows = (((hits[0].get("object") or {}).get("mechanismsOfAction") or {}).get("rows") or []) if hits else []
        m[s] = {"ot_name": hits[0]["name"] if hits else None,
                "targets": sorted({t["approvedSymbol"] for r in rows for t in r.get("targets") or []
                                   if len(r.get("targets") or []) <= v2.PARAMS["max_moa_genes"]})}
    cache.write_text(json.dumps(m, indent=1))
    targets = {t for s in subs for t in m.get(s, {}).get("targets", [])}
    return targets, {s: m[s] for s in sorted(subs)}


def recall(ranked_genes, ref, ks=(20, 50, 100)):
    ref = set(ref)
    return {f"@{k}": f"{len(set(ranked_genes[:k]) & ref)}/{len(ref)}" for k in ks}


# ---------------------------------------------------------------- main
def main():
    REF.mkdir(parents=True, exist_ok=True)
    df, _, _ = v2.build(v2.PARAMS)
    base = v2.score(df, v2.PARAMS)
    base_top = top_set(base)
    lines = ["# v2 prior-evidence ranking: validation report", ""]

    # 1. parameter variants
    lines += ["## 1. Parameter variants (vs v2 baseline: Phase 3 = 0.8, academic = 0.7)", "",
              "| Variant | Genes changed in top 100 | " + " | ".join(WATCH) + " |",
              "|---|---|" + "---|" * len(WATCH)]
    variants = {"v2 baseline": v2.PARAMS}
    p = copy.deepcopy(v2.PARAMS); p["stage"]["PHASE3"] = 0.7; variants["Phase 3 = 0.7"] = p
    p = copy.deepcopy(v2.PARAMS); p["academic_factor"] = 0.5; variants["academic = 0.5"] = p
    for name, params in variants.items():
        d, _, _ = v2.build(params) if params is not v2.PARAMS else (df, None, None)
        r = v2.score(d, params)
        changed = len(set(top_set(r)) - set(base_top))
        lines.append(f"| {name} | {changed} | " + " | ".join(str(rank_of(r, g)) for g in WATCH) + " |")
    lines.append("")

    # 2. weight sensitivity
    rng = np.random.default_rng(0)
    freq, overlaps = pd.Series(0, index=df.index, dtype=float), []
    for _ in range(1000):
        p = copy.deepcopy(v2.PARAMS)
        p["w"] = {k: min(0.99, w * rng.uniform(0.75, 1.25)) for k, w in v2.PARAMS["w"].items()}
        t = top_set(v2.score(df, p))
        overlaps.append(len(set(t) & set(base_top)))
        freq[t] += 1
    freq = (freq / 1000).sort_values(ascending=False)
    freq[freq > 0].rename("top100_frequency").to_csv(OUT / "sensitivity_gene_frequency.csv", header=True)
    in_base = freq.reindex(base_top)
    lines += ["## 2. Weight sensitivity (1,000 draws, each w x U(0.75, 1.25))", "",
              f"- Top-100 overlap with baseline: median {int(np.median(overlaps))}, "
              f"5th percentile {int(np.percentile(overlaps, 5))}, min {min(overlaps)}",
              f"- Stable core (in top 100 in >= 95% of draws): {(in_base >= 0.95).sum()} of the baseline top 100",
              f"- Borderline (in < 50% of draws): {(in_base < 0.5).sum()}: "
              + ", ".join(in_base[in_base < 0.5].index),
              f"- Genes outside the baseline top 100 that appear in >= 50% of draws: "
              + (", ".join(freq[(freq >= 0.5) & ~freq.index.isin(base_top)].index) or "none"), "",
              "Drop one component (w = 0):", "", "| Dropped | Genes changed in top 100 |", "|---|---|"]
    for k in v2.PARAMS["w"]:
        p = copy.deepcopy(v2.PARAMS); p["w"][k] = 0.0
        lines.append(f"| {k} | {len(set(top_set(v2.score(df, p))) - set(base_top))} |")
    lines.append("")

    # 3. recall
    kegg = kegg_ibd()
    reg_targets, reg_map = regulatory_ibd_targets()
    v1 = pd.read_csv(v2.RES / "prior_evidence/prior_targets.csv")
    v1_genes = list(v1[v1["rank"].notna()].sort_values("rank").symbol)
    v2_genes = top_set(base, len(base))
    gen_only = list(df.sort_values("c_genetics", ascending=False).index)
    clin_only = list(df.sort_values("c_clinical", ascending=False).index)
    gen_pos = set(df.index[df.c_genetics >= 0.7])
    clin_pos = set(df.index[df.c_clinical >= 0.8])
    lines += ["## 3. Recall", "",
              f"References: KEGG hsa05321 ({len(kegg)} genes); FDA/EMA-approved IBD drug targets "
              f"({len(reg_targets)} genes from {len(reg_map)} active substances); genetics-positive "
              f"(genetics >= 0.7, {len(gen_pos)} genes); clinical-positive (clinical >= 0.8, i.e. Phase 3+, {len(clin_pos)} genes).", "",
              "| Ranking | Reference | @20 | @50 | @100 |", "|---|---|---|---|---|"]
    for rname, genes in [("v2", v2_genes), ("v1", v1_genes)]:
        for refname, ref in [("KEGG hsa05321", kegg), ("FDA/EMA IBD targets", reg_targets)]:
            r = recall(genes, ref)
            lines.append(f"| {rname} | {refname} | {r['@20']} | {r['@50']} | {r['@100']} |")
    for rname, genes, refname, ref in [("genetics only", gen_only, "clinical-positive", clin_pos),
                                       ("clinical only", clin_only, "genetics-positive", gen_pos),
                                       ("v2", v2_genes, "clinical-positive", clin_pos),
                                       ("v2", v2_genes, "genetics-positive", gen_pos)]:
        r = recall(genes, ref)
        lines.append(f"| {rname} | {refname} | {r['@20']} | {r['@50']} | {r['@100']} |")
    missed = sorted(reg_targets - set(v2_genes[:100]))
    lines += ["", f"FDA/EMA IBD targets missing from the v2 top 100: "
              + (", ".join(f"{g} (#{rank_of(base, g)})" for g in missed) or "none"),
              "", "Substance -> target mapping used:", ""]
    lines += [f"- {s}: {v['targets'] or 'no target'}" for s, v in reg_map.items()]
    lines.append("")

    # 4. circularity
    top = base.loc[base_top]
    amass_support = (top.clin_amass >= 0.4)
    ot_only = (~amass_support).sum()
    lines += ["## 4. Circularity", "",
              f"- Top-100 genes whose support comes only from Open Targets (no Amass clinical >= 0.4): {ot_only}",
              f"- Top-100 genes with Amass clinical support: {amass_support.sum()} "
              f"(of which Amass is the *only* clinical source: {((top.clin_amass >= 0.4) & (top.clin_ot < 0.4)).sum()})",
              "- The hidden list ('genetic, clinical and experimental evidence') is likely built from the same "
              "source types, so agreement with it is partly by construction.", ""]

    (OUT / "validation_report.md").write_text("\n".join(lines))
    print("\n".join(lines))


if __name__ == "__main__":
    main()
