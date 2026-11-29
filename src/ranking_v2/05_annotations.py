"""Generic, disease-agnostic annotations: drug ATC classes (ChEMBL), drug mechanism target types
(Open Targets) and curated ligand-receptor pairs (OmniPath). Cached in out/RankingV2/cache/.

Usage (from repo root): python src/ranking_v2/05_annotations.py
"""
import json
import time
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[2]
PRIOR = ROOT / "results/prior_evidence/v2/prior_targets_v2.csv"
CACHE = ROOT / "out/RankingV2/cache"
CHEMBL = "https://www.ebi.ac.uk/chembl/api/data/molecule/search.json"
OT = "https://api.platform.opentargets.org/api/v4/graphql"
HEADERS = {"User-Agent": "target-ranking/0.2 (python-requests)"}
MOA_QUERY = """query($id: String!) { drug(chemblId: $id) { name
  mechanismsOfAction { rows { mechanismOfAction targetName targets { approvedSymbol } } } } }"""


def drug_names():
    pr = pd.read_csv(PRIOR)
    src = pr["clinical_source"].dropna()
    return sorted(set(src.str.split(":").str[1].str.strip()))


def chembl_lookup(name):
    r = requests.get(CHEMBL, params={"q": name, "limit": 10}, headers=HEADERS, timeout=30)
    r.raise_for_status()
    mols = r.json()["molecules"]
    exact = [m for m in mols if (m.get("pref_name") or "").upper() == name.upper()]
    exact += [m for m in mols if m not in exact and any(
        (s.get("molecule_synonym") or "").upper() == name.upper() for s in m.get("molecule_synonyms") or [])]
    if not exact:
        return {"drug": name, "chembl_id": None, "atc": []}
    m = exact[0]
    atc = list(m.get("atc_classifications") or [])
    parent = (m.get("molecule_hierarchy") or {}).get("parent_chembl_id")
    return {"drug": name, "chembl_id": parent or m["molecule_chembl_id"], "atc": atc}


def fill_parent_atc(rec):
    if rec["atc"] or not rec["chembl_id"]:
        return rec
    r = requests.get(f"https://www.ebi.ac.uk/chembl/api/data/molecule/{rec['chembl_id']}.json",
                     headers=HEADERS, timeout=30)
    if r.ok:
        rec["atc"] = list(r.json().get("atc_classifications") or [])
    return rec


def ot_mechanisms(chembl_id):
    r = requests.post(OT, json={"query": MOA_QUERY, "variables": {"id": chembl_id}}, headers=HEADERS, timeout=30)
    r.raise_for_status()
    drug = (r.json().get("data") or {}).get("drug")
    if not drug:
        return []
    return [{"moa": row["mechanismOfAction"], "target_name": row["targetName"],
             "targets": [t["approvedSymbol"] for t in row["targets"]]}
            for row in drug["mechanismsOfAction"]["rows"]]


def drugs_table():
    out = CACHE / "drug_annotations.json"
    recs = json.loads(out.read_text()) if out.exists() else {}
    for name in drug_names():
        if name in recs and not recs[name].get("error") and not recs[name].get("moa_error"):
            continue
        try:
            rec = fill_parent_atc(chembl_lookup(name))
        except requests.RequestException as e:
            rec = {"drug": name, "chembl_id": None, "atc": [], "error": str(e)}
        try:
            rec["moa"] = ot_mechanisms(rec["chembl_id"]) if rec["chembl_id"] else []
        except requests.RequestException as e:
            rec["moa"], rec["moa_error"] = [], str(e)
        recs[name] = rec
        out.write_text(json.dumps(recs, indent=1))
        time.sleep(0.2)
    return recs


def ligand_receptor_pairs():
    out = CACHE / "ligrec_pairs.csv"
    if out.exists():
        return pd.read_csv(out)
    import omnipath as op
    d = op.interactions.LigRecExtra.get(genesymbols=True)
    d = d[d["curation_effort"] >= 2][["source_genesymbol", "target_genesymbol", "curation_effort"]]
    d = d.rename(columns={"source_genesymbol": "ligand", "target_genesymbol": "receptor"}).drop_duplicates()
    d.to_csv(out, index=False)
    return d


def main():
    CACHE.mkdir(parents=True, exist_ok=True)
    recs = drugs_table()
    n_atc = sum(bool(r["atc"]) for r in recs.values())
    print(f"drugs {len(recs)}, with ATC {n_atc}, with MoA {sum(bool(r.get('moa')) for r in recs.values())}")
    lr = ligand_receptor_pairs()
    print(f"ligand-receptor pairs {len(lr)}")


if __name__ == "__main__":
    main()
