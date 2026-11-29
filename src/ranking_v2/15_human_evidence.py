"""Human-evidence block H with generic clinical-credit rules (no drug or gene list written by hand,
except the one documented negative-outcome flag).

Usage (from repo root): python src/ranking_v2/15_human_evidence.py
Output: out/RankingV2/human_evidence.csv, out/RankingV2/clinical_rule_log.csv
"""
import json
from collections import Counter
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
PRIOR = ROOT / "results/prior_evidence/v2/prior_targets_v2.csv"
DRUGS = ROOT / "out/RankingV2/cache/drug_annotations.json"
OUT = ROOT / "out/RankingV2"

WEIGHTS = {"c_clinical": 0.90, "c_genetics": 0.80, "c_animal": 0.20, "c_literature": 0.20}
MIN_SHARED_APPROVED = 2
COMPLEX_MIN_SUBUNITS = 3
COMPLEX_FACTOR = 0.5
# The only hand-coded outcome: IL-17 blockade worsened Crohn's disease in trials, which Open Targets
# records as ordinary Phase 2 evidence. A generic stop-reason rule could not be built tonight.
NEGATIVE_OUTCOME = {"IL17A": "IL-17 blockade worsened Crohn's disease (secukinumab, brodalumab trials)",
                    "IL17RA": "IL-17 blockade worsened Crohn's disease (secukinumab, brodalumab trials)"}


def allowed_classes(drugs, approved):
    l2 = Counter(c[:3] for d in approved for c in {x[:3] for x in drugs[d]["atc"]})
    l1 = Counter(c[0] for d in approved for c in {x[0] for x in drugs[d]["atc"]})
    with_atc = sum(bool(drugs[d]["atc"]) for d in approved)
    dominant = {g for g, n in l1.items() if n >= with_atc / 2}
    return {c for c, n in l2.items() if n >= MIN_SHARED_APPROVED}, dominant


def main():
    drugs = json.loads(DRUGS.read_text())
    pr = pd.read_csv(PRIOR).rename(columns={"symbol": "gene"})
    parts = pr["clinical_source"].fillna("").str.split(":")
    pr["drug"] = parts.str[1]
    pr["stage"] = parts.str[2]
    approved = sorted(d for d in set(pr.loc[pr["stage"] == "APPROVAL", "drug"]) if d in drugs)
    l2_ok, l1_ok = allowed_classes(drugs, approved)

    log = []
    pr["c_clinical_raw"] = pr["c_clinical"]
    for i, r in pr[pr["c_clinical"] > 0].iterrows():
        rec = drugs.get(r["drug"], {})
        atc = rec.get("atc", [])
        if atc and not any(c[:3] in l2_ok or c[0] in l1_ok for c in atc):
            pr.at[i, "c_clinical"] = 0.0
            log.append({"gene": r["gene"], "drug": r["drug"], "rule": "therapeutic_class",
                        "detail": ";".join(sorted({c[:3] for c in atc})), "before": r["c_clinical_raw"], "after": 0.0})
            continue
        for m in rec.get("moa", []):
            name = m["target_name"].lower()
            is_complex = "complex" in name or "ligase" in name
            if r["gene"] in m["targets"] and len(m["targets"]) >= COMPLEX_MIN_SUBUNITS and is_complex:
                pr.at[i, "c_clinical"] = r["c_clinical_raw"] * COMPLEX_FACTOR
                log.append({"gene": r["gene"], "drug": r["drug"], "rule": "multi_subunit_complex",
                            "detail": m["target_name"], "before": r["c_clinical_raw"], "after": pr.at[i, "c_clinical"]})
                break
    pr["clinical_negative"] = pr["gene"].map(lambda g: 1.0 if g in NEGATIVE_OUTCOME else 0.0)
    for g, why in NEGATIVE_OUTCOME.items():
        log.append({"gene": g, "drug": "", "rule": "negative_outcome", "detail": why, "before": None, "after": None})

    h = 1.0
    for c, w in WEIGHTS.items():
        h = h * (1 - w * pr[c].fillna(0))
    pr["H"] = 1 - h
    cols = ["gene", "ensembl_id", "H", "c_clinical", "c_clinical_raw", "c_genetics", "c_animal", "c_literature",
            "clinical_negative", "drug", "stage", "clinical_source", "exclude_reason"]
    pr[cols].sort_values("H", ascending=False).to_csv(OUT / "human_evidence.csv", index=False)
    pd.DataFrame(log).to_csv(OUT / "clinical_rule_log.csv", index=False)
    print(f"approved-drug ATC classes kept: level-2 {sorted(l2_ok)}, level-1 groups {sorted(l1_ok)}")
    lg = pd.DataFrame(log)
    print(lg["rule"].value_counts().to_string())
    print("stripped genes with c_clinical >= 0.45:",
          ", ".join(lg.loc[(lg["rule"] == "therapeutic_class") & (lg["before"] >= 0.45), "gene"]))
    print("complex rule:", ", ".join(lg.loc[lg["rule"] == "multi_subunit_complex", "gene"]))


if __name__ == "__main__":
    main()
