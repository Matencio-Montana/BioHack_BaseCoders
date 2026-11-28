"""Prior-evidence ranking of IBD targets, v2 (Open Targets + Amass, no DE).

v1 (scripts/merge_prior_evidence.py, results/prior_evidence/) is left untouched.

What changed from v1 and why
----------------------------
* Combination is a probabilistic OR, not a weighted sum:
      score = 1 - prod_k (1 - w_k * c_k)
  so one strong line of evidence is enough to rank high (an approved IBD drug
  target with no genetic signal is no longer capped at 0.35).
      w_clinical 0.90  approved target alone -> 0.90
      w_genetics 0.80  top GWAS gene alone (~0.95) -> ~0.76
      w_animal   0.20  weak proxies, can never carry a gene alone
      w_literature 0.20
* Clinical = best over the gene's drugs of  stage x mechanism confidence x source factor.
  - Stage: approved 1.0, pre-approval 0.9, Phase 3 0.8, Phase 2/3 0.6, Phase 2 0.45,
    Phase 1/2 0.35, Phase 1 0.25, early Phase 1 0.15.
  - "Approved" only from Open Targets' indication-specific stage (APPROVAL for
    IBD / CD / UC), corrected by a RegulatoryCore check (REG_OVERRIDES
    downgrades mycophenolate, corticotropin, mercaptopurine to Phase 3;
    REG_UPGRADES adds methotrexate, tofacitinib, filgotinib approvals).
    Amass Phase 4 trials count as Phase 3: a Phase 4 trial only shows the drug is
    approved for *something*.
  - Mechanism confidence: 1.0 if the drug's mechanism rows form one connected
    group (shared target or same mechanism family, e.g. upadacitinib's JAK1/2/3/
    TYK2 rows); 0.3 if they are unrelated proposed mechanisms (mesalamine:
    5-LOX, PPARG, COX).
  - Amass source factor: 1.0 industry-sponsored trial, 0.7 academic. The drug
    must be named among the trial's interventions (name, synonym, research code
    or brand), which removes DrugCore mis-links such as aspirin on balsalazide trials.
  - Mechanisms annotated at family level (>6 genes) give no credit.
* Trial-count breadth term removed (it double-counted trial volume).
* Exclusions: v1 co-medication classes + nutritional supplements (VDR), unless
  the gene has strong IBD genetics (>= 0.5).
* Tie-breaker: score (3 dp) -> clinical -> genetics -> evidence lines -> raw score.

Inputs:  results/opentargets/ibd_associations.csv, ibd_drug_candidates.json
         results/amass/trials_raw.json, results/amass/cache/drugs.json
Outputs: results/prior_evidence/v2/
           prior_targets_v2.csv        all genes, components, sources, exclusions
           prior_top100_v2.csv         rank, gene
           drug_mechanism_audit.csv    every drug -> stage, confidence, targets
           amass_link_audit.csv        every Amass trial-drug link, matched or dropped
"""
import json
import re
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

from merge_prior_evidence import exclude_reason as v1_exclude_reason

REPO = Path(__file__).resolve().parents[1]
RES = REPO / "results"
OUT = RES / "prior_evidence" / "v2"

PARAMS = {
    "w": {"genetics": 0.80, "clinical": 0.90, "animal": 0.20, "literature": 0.20},
    "stage": {"APPROVAL": 1.0, "PREAPPROVAL": 0.9, "PHASE3": 0.8, "PHASE2/PHASE3": 0.6,
              "PHASE2": 0.45, "PHASE1/PHASE2": 0.35, "PHASE1": 0.25, "EARLY_PHASE1": 0.15},
    "uncertain_conf": 0.3,
    "academic_factor": 0.7,
    "max_moa_genes": 6,
}

# RegulatoryCore check (2026-11-28) of Open Targets "APPROVAL" calls we doubted.
# Used-but-not-approved drugs are scored as Phase 3.
REG_OVERRIDES = {
    "MYCOPHENOLIC ACID": ("PHASE3", "FDA/EMA labels: transplant only (Myfortic, CellCept, Myfenax, Myclausen)"),
    "MYCOPHENOLATE MOFETIL": ("PHASE3", "FDA/EMA labels: transplant only"),
    "CORTICOTROPIN ZINC HYDROXIDE": ("PHASE3", "Only withdrawn Cortrophin-Zinc listed UC; current Acthar/Cortrophin Gel labels do not"),
    "CORTICOTROPIN": ("PHASE3", "Current Acthar/Cortrophin Gel labels do not list IBD"),
    "MERCAPTOPURINE": ("PHASE3", "FDA/EMA labels: ALL only (Purinethol, Purixan, Xaluprine)"),
    # Azathioprine stays APPROVAL: EMA Jayempi (AMRC_AasDdSPLxi7vB9JQtcgjoGKS06Q) lists IBD.
}
# Approvals Open Targets misses, found by the RegulatoryCore cross-check in
# validate_prior_v2.py (active FDA/EMA labels naming CD/UC in the indication).
REG_UPGRADES = {
    "METHOTREXATE": "EMA Nordimet: induction of remission in steroid-dependent Crohn's disease",
    "METHOTREXATE SODIUM": "EMA Nordimet: steroid-dependent Crohn's disease",
    "TOFACITINIB": "FDA Xeljanz / EMA: ulcerative colitis",
    "TOFACITINIB CITRATE": "FDA Xeljanz / EMA: ulcerative colitis",
    "FILGOTINIB": "EMA Jyseleca: ulcerative colitis",
    "FILGOTINIB MALEATE": "EMA Jyseleca: ulcerative colitis",
}

EXTRA_EXCLUDE = {"VDR": "nutritional supplement / vitamin"}
IBD_RE = re.compile(r"crohn|ulcerative|inflammatory bowel|\bibd\b|pouchitis|ileitis", re.I)
CODE_RE = re.compile(r"^[A-Za-z]{1,6}[- ]?\d{2,}")
# Salt / hydrate / ester words stripped before name matching, so
# "UPADACITINIB HEMIHYDRATE" matches an intervention called "Upadacitinib".
SALT_RE = re.compile(
    r"\b(anhydrous|hemihydrate|monohydrate|dihydrate|trihydrate|hydrate|hydrochloride|dihydrochloride|"
    r"hcl|sodium|disodium|potassium|calcium|magnesium|phosphate|succinate|acetate|tosylate|mesylate|"
    r"maleate|citrate|tartrate|bitartrate|fumarate|sulfate|sulphate|besylate|bromide|chloride|"
    r"arginine|meglumine|ethyl|etiprate|pegol|zinc hydroxide)\b", re.I)


def norm_stage(s):
    """Open Targets uses PHASE_2_3 etc.; Amass uses PHASE2/PHASE3."""
    s = (s or "").upper()
    return {"PHASE_3": "PHASE3", "PHASE_2_3": "PHASE2/PHASE3", "PHASE_2": "PHASE2",
            "PHASE_1_2": "PHASE1/PHASE2", "PHASE_1": "PHASE1", "EARLY_PHASE_1": "EARLY_PHASE1",
            "PHASE4": "PHASE3"}.get(s, s)  # Amass Phase 4 trial -> Phase 3


def coherent(moas):
    """moas: [(mechanism text, set(targets))]. One connected group via a shared
    target or the same first word of the mechanism text -> coherent."""
    moas = [(m or "", t) for m, t in moas if t]
    if len(moas) <= 1:
        return True
    parent = list(range(len(moas)))

    def find(i):
        while parent[i] != i:
            i = parent[i]
        return i
    for i in range(len(moas)):
        for j in range(i + 1, len(moas)):
            (mi, ti), (mj, tj) = moas[i], moas[j]
            if ti & tj or (mi and mj and mi.split()[0] == mj.split()[0]):
                parent[find(i)] = find(j)
    return len({find(i) for i in range(len(moas))}) == 1


def ot_drug_links(params):
    """Open Targets indication-specific drug list -> per-drug audit rows."""
    data = json.loads((RES / "opentargets/ibd_drug_candidates.json").read_text())
    best = {}  # drug name -> row with the highest stage across IBD/CD/UC
    for efo, block in data.items():
        for r in block["rows"]:
            d = r.get("drug") or {}
            name = d.get("name")
            moas = [(m["mechanismOfAction"], {t["approvedSymbol"] for t in m.get("targets") or []})
                    for m in (d.get("mechanismsOfAction") or {}).get("rows") or []]
            stage = norm_stage(r["maxClinicalStage"])
            override = ""
            if name in REG_OVERRIDES and stage == "APPROVAL":
                stage, override = REG_OVERRIDES[name]
            elif name in REG_UPGRADES:
                stage, override = "APPROVAL", "upgraded: " + REG_UPGRADES[name]
            s = params["stage"].get(stage, 0.0)
            if name not in best or s > best[name]["stage_score"]:
                best[name] = {"source": "OpenTargets", "drug": name, "stage": stage,
                              "stage_score": s, "override": override, "moas": moas,
                              "indication": block["name"]}
    return list(best.values())


def amass_links(params):
    """Amass trial-drug links -> (per-link audit rows, per-drug best rows)."""
    trials = json.loads((RES / "amass/trials_raw.json").read_text())
    drugs = json.loads((RES / "amass/cache/drugs.json").read_text())

    def moa_drug(aid):
        d = drugs.get(aid) or {}
        if not any(m.get("targets") for m in d.get("mechanismsOfAction") or []) and d.get("parent"):
            return drugs.get(d["parent"]) or d
        return d

    def nrm(x):
        return re.sub(r"[^a-z0-9]", "", x.lower())

    audit, best = [], {}
    for t in trials.values():
        if not IBD_RE.search(" ".join((t.get("conditions") or []) + (t.get("conditionMeshTerms") or []))):
            continue
        iv_raw = t.get("interventionNames") or []
        iv = nrm(" ".join(iv_raw))
        industry = t.get("sponsorType") == "INDUSTRY"
        for aid in t.get("referencesDrugCore") or []:
            orig, d = drugs.get(aid) or {}, moa_drug(aid)
            recs3 = [orig, d, drugs.get(orig.get("parent") or "") or {}]
            via = ""
            for label, recs in (("name", [r.get("name") for r in recs3]),
                                ("synonym/code", [x for r in recs3 for x in r.get("synonyms") or []]),
                                ("brand", [x for r in recs3 for x in r.get("tradeNames") or []])):
                cands = [v for x in recs if x for v in {x, SALT_RE.sub(" ", x).strip()}]
                for x in cands:
                    if x and len(nrm(x)) > 3 and nrm(x) in iv:
                        via = label if label != "synonym/code" else ("code" if CODE_RE.match(x) else "synonym")
                        break
                if via:
                    break
            moas = [(m.get("mechanismOfAction"), {g.get("symbol") for g in m.get("targets") or [] if g.get("symbol")})
                    for m in d.get("mechanismsOfAction") or []]
            audit.append({"trial": t.get("nctId") or t.get("registryId"), "phase": t.get("phase"),
                          "sponsor": t.get("sponsorType"), "drug": d.get("name") or aid,
                          "linked_record": orig.get("name"), "has_moa": any(ts for _, ts in moas),
                          "matched_via": via or "DROPPED", "interventions": " | ".join(iv_raw)[:200],
                          "title": (t.get("briefTitle") or "")[:120]})
            if not via:
                continue
            stage = norm_stage(t.get("phase"))
            s = params["stage"].get(stage, 0.0) * (1.0 if industry else params["academic_factor"])
            name = d.get("name") or aid
            if name not in best or s > best[name]["stage_score"]:
                best[name] = {"source": "Amass", "drug": name, "stage": stage, "stage_score": s,
                              "override": "" if industry else f"academic x{params['academic_factor']}",
                              "moas": moas, "indication": t.get("nctId") or t.get("registryId")}
    return audit, list(best.values())


def clinical_by_gene(drug_rows, params):
    clin, src, audit = defaultdict(float), {}, []
    for r in drug_rows:
        conf = 1.0 if coherent(r["moas"]) else params["uncertain_conf"]
        targets = sorted({g for _, ts in r["moas"] if len(ts) <= params["max_moa_genes"] for g in ts})
        family = sorted({g for _, ts in r["moas"] if len(ts) > params["max_moa_genes"] for g in ts})
        audit.append({"source": r["source"], "drug": r["drug"], "stage": r["stage"],
                      "stage_score": round(r["stage_score"], 3), "mechanism_conf": conf,
                      "n_mechanism_rows": len([1 for _, ts in r["moas"] if ts]),
                      "n_targets": len(targets), "targets": ";".join(targets),
                      "family_level_targets_ignored": len(family),
                      "mechanisms": " | ".join(sorted({m for m, ts in r["moas"] if ts and m})),
                      "note": r["override"], "evidence": r["indication"]})
        for g in targets:
            v = r["stage_score"] * conf
            if v > clin[g]:
                clin[g] = v
                src[g] = f"{r['source']}:{r['drug']}:{r['stage']}:conf{conf}" + (f":{r['override']}" if r["override"] else "")
    return clin, src, pd.DataFrame(audit)


def build(params=PARAMS):
    """Return (gene table with components, drug audit, Amass link audit)."""
    ot = pd.read_csv(RES / "opentargets/ibd_associations.csv")

    def rmax(sfx):
        return ot[[c for c in ot.columns if c.endswith(sfx) and c[:3] in ("ibd", "cd_", "uc_")]].max(axis=1)
    genes = pd.DataFrame({"symbol": ot.symbol, "ensembl_id": ot.ensembl_id,
                          "c_genetics": ot.max_genetic_association.fillna(0),
                          "c_animal": rmax("_dt_animal_model").fillna(0),
                          "c_literature": rmax("_ds_europepmc").fillna(0)})
    genes = genes.sort_values("c_genetics", ascending=False).drop_duplicates("symbol").set_index("symbol")

    link_audit, am_rows = amass_links(params)
    ot_clin, ot_src, ot_audit = clinical_by_gene(ot_drug_links(params), params)
    am_clin, am_src, am_audit = clinical_by_gene(am_rows, params)

    allg = sorted(set(genes.index) | set(ot_clin) | set(am_clin))
    df = genes.reindex(allg)
    for c in ("c_genetics", "c_animal", "c_literature"):
        df[c] = df[c].fillna(0)
    df["clin_ot"] = pd.Series(ot_clin, dtype=float).reindex(allg).fillna(0)
    df["clin_amass"] = pd.Series(am_clin, dtype=float).reindex(allg).fillna(0)
    df["c_clinical"] = df[["clin_ot", "clin_amass"]].max(axis=1)
    df["clinical_source"] = [
        (ot_src.get(g, "") if df.at[g, "clin_ot"] >= df.at[g, "clin_amass"] else am_src.get(g, ""))
        if df.at[g, "c_clinical"] > 0 else "" for g in allg]
    df.index.name = "symbol"
    return df, pd.concat([ot_audit, am_audit], ignore_index=True), pd.DataFrame(link_audit)


def score(df, params=PARAMS):
    """Score + exclusions + tie-broken rank. Returns a new, sorted DataFrame."""
    w = params["w"]
    out = df.copy()
    out["score"] = 1 - np.prod([1 - w[k] * out[f"c_{k}"] for k in w], axis=0)
    out["n_lines"] = ((out.c_genetics >= 0.5).astype(int) + (out.c_clinical >= 0.4).astype(int)
                      + ((out.c_animal >= 0.5) | (out.c_literature >= 0.5)).astype(int))
    out["evidence"] = [
        "+".join(k for k, ok in (("genetic", g >= 0.5), ("clinical", c >= 0.4),
                                 ("experimental", a >= 0.5 or l >= 0.5)) if ok) or "weak"
        for g, c, a, l in zip(out.c_genetics, out.c_clinical, out.c_animal, out.c_literature)]
    out["exclude_reason"] = ["" if g >= 0.5 else (EXTRA_EXCLUDE.get(s) or v1_exclude_reason(s))
                             for s, g in zip(out.index, out.c_genetics)]
    out["score_3dp"] = out.score.round(3)
    out = out.sort_values(["score_3dp", "c_clinical", "c_genetics", "n_lines", "score"], ascending=False)
    keep = out.exclude_reason == ""
    out = pd.concat([out[keep], out[~keep]])
    out.insert(0, "rank", pd.array(list(range(1, int(keep.sum()) + 1)) + [None] * int((~keep).sum()), dtype="Int64"))
    return out


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    df, drug_audit, link_audit = build()
    ranked = score(df)
    cols = ["rank", "ensembl_id", "score", "evidence", "c_clinical", "c_genetics", "c_animal",
            "c_literature", "clinical_source", "clin_ot", "clin_amass", "n_lines", "exclude_reason"]
    ranked[cols].to_csv(OUT / "prior_targets_v2.csv")
    top = ranked[ranked["rank"].notna()].head(100)
    top.reset_index()[["rank", "symbol"]].rename(columns={"symbol": "gene"}).to_csv(
        OUT / "prior_top100_v2.csv", index=False)
    drug_audit.sort_values(["mechanism_conf", "stage_score"], ascending=[True, False]).to_csv(
        OUT / "drug_mechanism_audit.csv", index=False)
    link_audit.to_csv(OUT / "amass_link_audit.csv", index=False)

    print(f"{len(ranked)} genes -> {OUT / 'prior_targets_v2.csv'}")
    print("Top-100 evidence mix:", top.evidence.value_counts().to_dict())
    print(top[["rank", "score", "evidence", "c_clinical", "c_genetics", "clinical_source"]].head(30).to_string())


if __name__ == "__main__":
    main()
