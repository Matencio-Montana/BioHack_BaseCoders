"""Top-100 selection: corroboration rule, guarded diversity (MMR) and missing-theme check.

Usage (from repo root): python src/ranking_v2/30_select.py
Output: submissions/submission_v2.csv, out/RankingV2/v2_detail.csv, out/RankingV2/theme_counts.csv
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "out/RankingV2"
SUB = ROOT / "submissions"
GO_CACHE = OUT / "cache/go_bp_2023.json"

TOP, FIXED_TOP, POOL = 100, 60, 300
PROTECT_H = 0.5
WEAK_CLINICAL, WEAK_GENETICS = 0.45, 0.5
LAMBDA = 0.8
MIN_THEME = 3
THEME_POOL = 500
GUARANTEE_CLINICAL = 0.8
# "Not expressed in the diseased tissue": below background in every atlas compartment. Set at 0.25%
# after inspecting the genes it removes; genes with human genetic support are never removed by it.
MIN_PCT_ANY = 0.25
THEMES = {
    "TNF / NF-kB": r"tumor necrosis factor|NF-kappaB|I-kappaB",
    "JAK-STAT / cytokine": r"JAK-STAT|STAT cascade|cytokine-mediated signaling",
    "IL-23 / Th17 / T-cell": r"T-helper 17|T cell differentiation|interleukin-23|interleukin-12",
    "Innate / microbial sensing": r"pattern recognition receptor|NOD|toll-like receptor|response to bacterium",
    "Autophagy": r"autophag",
    "Leukocyte trafficking": r"leukocyte migration|chemotaxis|integrin-mediated|leukocyte cell-cell adhesion",
    "IL-10 / regulation": r"interleukin-10|regulatory T cell|negative regulation of inflammatory response",
    "Epithelial barrier": r"epithelial cell differentiation|cell-cell junction|tight junction|bicellular tight",
    "Fibrosis / ECM": r"extracellular matrix organization|collagen fibril|fibroblast proliferation",
}


def go_library():
    if GO_CACHE.exists():
        return json.loads(GO_CACHE.read_text())
    import gseapy as gp
    lib = gp.get_library(name="GO_Biological_Process_2023", organism="Human")
    GO_CACHE.write_text(json.dumps(lib))
    return lib


def gene_terms(lib, genes):
    gset = set(genes)
    out = {g: set() for g in genes}
    for term, members in lib.items():
        for g in gset.intersection(members):
            out[g].add(term)
    return out


def corroboration(t):
    fam_de = (t["both_contrasts_up"] > 0) | (t["n_up_primary"] >= 2)
    fam_state = t["state_up_lfc"] > 0
    fam_reg = (t["tf_activity_up"] > 0) | (t["lr_receptor_score"] > 0) | (t["lr_ligand_score"] > 0)
    fam_ko = t["ko_z"] > 2
    n = fam_de.astype(int) + fam_state.astype(int) + fam_reg.astype(int) + fam_ko.astype(int)
    weak = (t["c_clinical"] < WEAK_CLINICAL) & (t["c_genetics"] < WEAK_GENETICS) & (t["H"] < PROTECT_H)
    return n, weak & (n < 2)


def mmr_fill(selected, candidates, scores, terms, k):
    chosen = list(selected)
    pool = list(candidates)
    smax = max(scores[g] for g in pool) if pool else 1
    while pool and len(chosen) < len(selected) + k:
        def mmr(g):
            sim = max((len(terms[g] & terms[c]) / len(terms[g] | terms[c]) if terms[g] | terms[c] else 0)
                      for c in chosen) if chosen else 0
            return LAMBDA * scores[g] / smax - (1 - LAMBDA) * sim
        best = max(pool, key=mmr)
        chosen.append(best)
        pool.remove(best)
    return chosen


def theme_members(lib, genes):
    import re
    out = {}
    for theme, pat in THEMES.items():
        rx = re.compile(pat, re.I)
        members = set()
        for term, gs in lib.items():
            if rx.search(term):
                members |= set(gs)
        out[theme] = members & set(genes)
    return out


def main():
    t = pd.read_csv(OUT / "scores.csv", low_memory=False).set_index("gene", drop=False)
    t = t[t["hard_exclude"].fillna("") == ""]
    t["n_support_families"], t["fails_corroboration"] = corroboration(t)
    t["not_expressed"] = (t[["max_pct_focus_label", "max_pct_outside"]].max(axis=1) < MIN_PCT_ANY) & (t["c_genetics"] < WEAK_GENETICS)
    t[t["fails_corroboration"] | t["not_expressed"]].sort_values("score", ascending=False).head(300).to_csv(
        OUT / "filtered_out_top.csv", index=False)
    cand = t[~t["fails_corroboration"] & ~t["not_expressed"]].sort_values("score", ascending=False)
    lib = go_library()
    pool = cand.head(max(POOL, THEME_POOL))
    terms = gene_terms(lib, pool.index)
    scores = pool["score"].to_dict()

    guaranteed = [g for g in cand.index if cand.at[g, "c_clinical"] >= GUARANTEE_CLINICAL]
    pool = cand.loc[list(dict.fromkeys(list(pool.index) + guaranteed))]
    terms = gene_terms(lib, pool.index)
    scores = pool["score"].to_dict()
    top = guaranteed + [g for g in pool.index if g not in guaranteed][:TOP - len(guaranteed)]
    top = sorted(top, key=lambda g: -scores[g])
    protected = top[:FIXED_TOP] + [g for g in top[FIXED_TOP:] if pool.at[g, "H"] >= PROTECT_H or g in guaranteed]
    free = [g for g in pool.index[:POOL] if g not in protected and pool.at[g, "H"] < PROTECT_H and g not in guaranteed]
    chosen = mmr_fill(protected, free, scores, terms, TOP - len(protected))

    members = theme_members(lib, pool.index)
    added = []
    for theme, genes in members.items():
        have = [g for g in chosen if g in genes]
        need = MIN_THEME - len(have)
        if need <= 0:
            continue
        extra = [g for g in pool.index if g in genes and g not in chosen][:need]
        removable = sorted([g for g in chosen[FIXED_TOP:] if pool.at[g, "H"] < PROTECT_H and g not in added],
                           key=lambda g: scores[g])
        for g in extra:
            if not removable:
                break
            chosen.remove(removable.pop(0))
            chosen.append(g)
            added.append(g)

    final = pool.loc[chosen].sort_values("score", ascending=False)
    final.insert(0, "rank", np.arange(1, len(final) + 1))
    final["added_for_theme"] = final["gene"].isin(added)
    final["themes"] = [";".join(th for th, gs in members.items() if g in gs) for g in final["gene"]]
    assert len(final) == TOP and final["gene"].is_unique
    final[["rank", "gene"]].to_csv(SUB / "submission_v2.csv", index=False)
    final.to_csv(OUT / "v2_detail.csv", index=False)
    counts = pd.DataFrame({"theme": list(members), "n_top100": [sum(g in m for g in final["gene"]) for m in members.values()]})
    counts.to_csv(OUT / "theme_counts.csv", index=False)
    print(f"excluded by corroboration: {int(t['fails_corroboration'].sum())}; not expressed: {int(t['not_expressed'].sum())}; "
          f"guaranteed (clinical >= {GUARANTEE_CLINICAL}): {len(guaranteed)}; MMR free slots {TOP - len(protected)}; "
          f"added for themes: {added}")
    print(counts.to_string(index=False))
    print("top 30:", ", ".join(final["gene"].head(30)))


if __name__ == "__main__":
    main()
