"""Pull Open Targets Platform target-disease associations for IBD, CD and UC.

Free public GraphQL API, no key. For each disease we page through every
associated target (indirect evidence on, so IBD inherits CD/UC/monogenic
IBD subtype evidence) and keep the overall score plus every evidence-type
score (genetic_association, clinical, literature, animal_model, ...) and
every data-source score (gwas_credible_sets, gene_burden, eva, ...).

The genetics columns are the main thing we want: they capture GWAS
fine-mapping (locus-to-gene), rare-variant burden, ClinVar and monogenic
IBD genes. That evidence is independent of expression, so it can rank
targets that DE cannot see.

It also saves the per-indication drug list (drugAndClinicalCandidates): each
drug's highest clinical stage *for IBD / CD / UC specifically*, with its
mechanisms of action. This is the source for "approved for an IBD indication".

Usage:  python scripts/opentargets_ibd.py [--drugs-only]
Output: results/opentargets/ibd_associations.csv (one row per gene, wide)
        results/opentargets/ibd_drug_candidates.json (raw per-disease drug lists)
"""
import argparse
import json
import time
from pathlib import Path

import pandas as pd
import requests

URL = "https://api.platform.opentargets.org/api/v4/graphql"
OUT = Path(__file__).resolve().parents[1] / "results" / "opentargets"
DISEASES = {"ibd": "MONDO_0005265", "cd": "MONDO_0005011", "uc": "MONDO_0005101"}
PAGE = 3000  # API maximum

QUERY = """
query($id: String!, $index: Int!, $size: Int!) {
  disease(efoId: $id) {
    name
    associatedTargets(enableIndirect: true, page: {index: $index, size: $size}) {
      count
      rows {
        target { id approvedSymbol }
        score
        datatypeScores { id score }
        datasourceScores { id score }
      }
    }
  }
}"""


def gql(variables):
    for attempt in range(4):
        r = requests.post(URL, json={"query": QUERY, "variables": variables}, timeout=120)
        if r.ok and "errors" not in r.json():
            return r.json()["data"]
        time.sleep(2 ** attempt)
    raise RuntimeError(f"Open Targets query failed: {r.status_code} {r.text[:300]}")


def pull(prefix, efo):
    """Page through all associated targets.

    Paging is not stable: rows with tied scores can shuffle across page
    boundaries, so a single pass returns some genes twice and misses others.
    We repeat full passes and take the union until every gene the API counts
    has been seen (max 6 passes).
    """
    rows, count = {}, None
    for attempt in range(6):
        index = 0
        while True:
            d = gql({"id": efo, "index": index, "size": PAGE})["disease"]
            at = d["associatedTargets"]
            count = at["count"]
            for r in at["rows"]:
                row = {"ensembl_id": r["target"]["id"], "symbol": r["target"]["approvedSymbol"],
                       f"{prefix}_overall": r["score"]}
                row.update({f"{prefix}_dt_{x['id']}": x["score"] for x in r["datatypeScores"]})
                row.update({f"{prefix}_ds_{x['id']}": x["score"] for x in r["datasourceScores"]})
                rows[row["ensembl_id"]] = row
            index += 1
            if index * PAGE >= count:
                break
        if len(rows) >= count:
            break
    print(f"{prefix}: {d['name']} ({efo}): {len(rows)}/{count} targets after {attempt + 1} pass(es)")
    return pd.DataFrame(list(rows.values()))


DRUG_QUERY = """
query($id: String!) {
  disease(efoId: $id) {
    name
    drugAndClinicalCandidates {
      count
      rows {
        maxClinicalStage
        drug { id name drugType
               mechanismsOfAction { rows { mechanismOfAction actionType targetName
                                           targets { id approvedSymbol } } } }
      }
    }
  }
}"""


def pull_drug_candidates():
    out = {}
    for prefix, efo in DISEASES.items():
        r = requests.post(URL, json={"query": DRUG_QUERY, "variables": {"id": efo}}, timeout=120)
        r.raise_for_status()
        d = r.json()["data"]["disease"]
        out[efo] = {"name": d["name"], "rows": d["drugAndClinicalCandidates"]["rows"]}
        print(f"{prefix}: {len(out[efo]['rows'])} drug/clinical candidates")
    (OUT / "ibd_drug_candidates.json").write_text(json.dumps(out, indent=1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--drugs-only", action="store_true", help="only refresh ibd_drug_candidates.json")
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    if args.drugs_only:
        pull_drug_candidates()
        return
    pull_drug_candidates()
    meta = requests.post(URL, json={"query": "{ meta { dataVersion { year month } } }"},
                         timeout=60).json()["data"]["meta"]["dataVersion"]
    print(f"Open Targets release {meta['year']}.{meta['month']}")

    df = None
    for prefix, efo in DISEASES.items():
        part = pull(prefix, efo)
        df = part if df is None else df.merge(part, on=["ensembl_id", "symbol"], how="outer")

    # Summary columns: best score across IBD / CD / UC
    # Drug evidence is "clinical" (clinical_precedence) from release 26.x; "known_drug" before.
    summary = {"overall": ["overall"], "genetic_association": ["dt_genetic_association"],
               "gwas_credible_sets": ["ds_gwas_credible_sets"],
               "clinical": ["dt_clinical", "dt_known_drug"]}
    for name, srcs in summary.items():
        cols = [f"{p}_{s}" for p in DISEASES for s in srcs if f"{p}_{s}" in df]
        df[f"max_{name}"] = df[cols].max(axis=1)

    df = df.sort_values("max_genetic_association", ascending=False, na_position="last")
    lead = ["symbol", "ensembl_id", "max_genetic_association", "max_gwas_credible_sets",
            "max_clinical", "max_overall"]
    df = df[lead + [c for c in df.columns if c not in lead]]
    df.to_csv(OUT / "ibd_associations.csv", index=False)

    g = df["max_genetic_association"]
    print(f"\nWrote {len(df)} genes to {OUT / 'ibd_associations.csv'}")
    print(f"Genes with any genetic evidence: {g.notna().sum()} | >=0.5: {(g >= 0.5).sum()}"
          f" | >=0.7: {(g >= 0.7).sum()}")
    print(f"Genes with clinical (drug) evidence: {df['max_clinical'].notna().sum()}")
    print(df[lead].head(40).to_string(index=False))


if __name__ == "__main__":
    main()
