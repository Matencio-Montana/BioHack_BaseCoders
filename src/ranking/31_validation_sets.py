import json
import time
from datetime import date
from pathlib import Path

import pandas as pd
import requests

REPO = Path(__file__).resolve().parents[2]
OUT = REPO / "out" / "Ranking" / "validation"
RAW = OUT / "raw"
PRIOR = REPO / "out" / "Ranking" / "prior_score.csv"
TEAMMATE_PRIOR = REPO / "results" / "prior_evidence" / "v2" / "prior_targets_v2.csv"
ATLAS_GENES = REPO / "out" / "DataAnalysis" / "tables" / "genefilter_gene_table.csv"
CONTROLS = REPO / "out" / "DataAnalysis" / "tables" / "genefilter_control_targets.csv"

HEADERS = {"User-Agent": "ibd-target-ranking/0.1 (python-requests)"}
KEGG_LINK = "https://rest.kegg.jp/link/hsa/hsa05321"
KEGG_LIST = "https://rest.kegg.jp/list/hsa"
OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"
# Open Targets moved these indications from EFO to MONDO IDs; the EFO IDs now resolve to null.
OT_DISEASES = {"ibd": ("EFO_0003767", "MONDO_0005265"),
               "cd": ("EFO_0000384", "MONDO_0005011"),
               "uc": ("EFO_0000729", "MONDO_0005101")}
# Same rule as the teammate prior: mechanisms annotated at family level (>6 genes) are not target-specific.
MAX_MOA_GENES = 6

OT_QUERY = """
query($id: String!) {
  disease(efoId: $id) {
    id
    name
    drugAndClinicalCandidates {
      count
      rows {
        maxClinicalStage
        drug { id name drugType
               mechanismsOfAction { rows { mechanismOfAction actionType
                                           targets { id approvedSymbol } } } }
      }
    }
  }
}"""


def retrieved_on(path):
    return date.fromtimestamp(path.stat().st_mtime).isoformat()


def with_retries(fn, tries=3):
    for attempt in range(tries):
        try:
            return fn()
        except (requests.RequestException, ValueError, KeyError) as e:
            print(f"  attempt {attempt + 1}/{tries} failed: {e}")
            time.sleep(2 ** attempt)
    return None


def cached_text(url, path):
    if not path.exists():
        def get():
            r = requests.get(url, headers=HEADERS, timeout=120)
            r.raise_for_status()
            return r.text
        text = with_retries(get)
        if text is None:
            raise RuntimeError(f"download failed: {url}")
        path.write_text(text, encoding="utf-8")
    return path.read_text(encoding="utf-8")


def write_set(genes, name):
    df = pd.DataFrame({"gene": sorted(set(genes))})
    df.to_csv(OUT / name, index=False)
    return df["gene"].tolist()


def kegg_ibd():
    link = cached_text(KEGG_LINK, RAW / "kegg_link_hsa05321.tsv")
    listing = cached_text(KEGG_LIST, RAW / "kegg_list_hsa.tsv")
    entrez = {line.split("\t")[1] for line in link.splitlines() if line.strip()}
    symbol = {}
    for line in listing.splitlines():
        f = line.split("\t")
        if len(f) >= 4 and f[0] in entrez and ";" in f[3]:
            symbol[f[0]] = f[3].split(";")[0].split(",")[0].strip()
    missing = sorted(entrez - symbol.keys())
    if missing:
        print(f"  KEGG entries without a symbol: {missing}")
    genes = write_set(symbol.values(), "kegg_ibd.csv")
    print(f"kegg_ibd: {len(entrez)} KEGG genes -> {len(genes)} symbols")
    return genes, retrieved_on(RAW / "kegg_link_hsa05321.tsv")


def ot_disease(efo_ids):
    for efo in efo_ids:
        def post():
            r = requests.post(OT_URL, json={"query": OT_QUERY, "variables": {"id": efo}},
                              headers=HEADERS, timeout=120)
            r.raise_for_status()
            j = r.json()
            if "errors" in j:
                raise ValueError(j["errors"][0]["message"][:300])
            return j["data"]["disease"]
        d = with_retries(post)
        if d is not None:
            return d
        print(f"  Open Targets: {efo} returned nothing, trying next ID")
    return None


def ot_drug_candidates():
    path = RAW / "ot_drug_candidates.json"
    if not path.exists():
        out = {}
        for key, ids in OT_DISEASES.items():
            d = ot_disease(ids)
            if d is None:
                return None, None
            out[key] = d
            print(f"  Open Targets {key}: {d['id']} {d['name']}, {d['drugAndClinicalCandidates']['count']} drugs")
        path.write_text(json.dumps(out, indent=1), encoding="utf-8")
    return json.loads(path.read_text(encoding="utf-8")), retrieved_on(path)


def approved_targets(data):
    rows = []
    for key, d in data.items():
        for r in d["drugAndClinicalCandidates"]["rows"]:
            if r["maxClinicalStage"] != "APPROVAL":
                continue
            drug = r.get("drug") or {}
            for m in (drug.get("mechanismsOfAction") or {}).get("rows") or []:
                targets = {t["approvedSymbol"] for t in m.get("targets") or []}
                for g in targets:
                    rows.append({"indication": key, "drug": drug.get("name"), "drug_type": drug.get("drugType"),
                                 "mechanism": m["mechanismOfAction"], "n_moa_targets": len(targets), "gene": g})
    audit = pd.DataFrame(rows).sort_values(["drug", "gene", "indication"])
    audit.to_csv(RAW / "ot_approved_drug_target_links.csv", index=False)
    print(f"  {audit.drug.nunique()} approved drugs, {len(audit)} drug-target-indication links")
    return audit


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    RAW.mkdir(parents=True, exist_ok=True)
    teammate = pd.read_csv(TEAMMATE_PRIOR, keep_default_na=False, na_values=[""])
    clinical_1 = set(teammate.loc[teammate.c_clinical >= 1.0, "symbol"])

    sets, meta = {}, {}
    sets["kegg_ibd"], kegg_date = kegg_ibd()
    meta["kegg_ibd"] = ("KEGG hsa05321 Inflammatory bowel disease", f"{KEGG_LINK} ; {KEGG_LIST}", kegg_date)

    data, ot_date = ot_drug_candidates()
    if data is not None:
        audit = approved_targets(data)
        ot_src = ("Open Targets drugAndClinicalCandidates, maxClinicalStage == APPROVAL, "
                  + ", ".join(d["id"] for d in data.values()))
        sets["approved_ibd_targets"] = write_set(audit.gene, "approved_ibd_targets.csv")
        core = audit[audit.n_moa_targets <= MAX_MOA_GENES]
        sets["approved_ibd_targets_core"] = write_set(core.gene, "approved_ibd_targets_core.csv")
        meta["approved_ibd_targets"] = (ot_src, OT_URL, ot_date)
        meta["approved_ibd_targets_core"] = (ot_src + f"; mechanisms with > {MAX_MOA_GENES} targets dropped",
                                             OT_URL, ot_date)
        dropped = audit[audit.n_moa_targets > MAX_MOA_GENES].groupby("drug").n_moa_targets.max()
        print(f"  family-level mechanisms dropped from core: {dropped.to_dict()}")
    else:
        banner = "!" * 70
        print(f"{banner}\nOPEN TARGETS UNREACHABLE AFTER 3 TRIES: approved set built from "
              f"teammate prior c_clinical >= 1.0 (source teammate_v2_clinical)\n{banner}")
        for name in ("approved_ibd_targets", "approved_ibd_targets_core"):
            sets[name] = write_set(clinical_1, f"{name}.csv")
            meta[name] = ("teammate_v2_clinical (c_clinical >= 1.0)", TEAMMATE_PRIOR.relative_to(REPO).as_posix(),
                          retrieved_on(TEAMMATE_PRIOR))

    sets["controls"] = write_set(pd.read_csv(CONTROLS).gene, "controls.csv")
    meta["controls"] = ("EDA control targets", CONTROLS.relative_to(REPO).as_posix(), retrieved_on(CONTROLS))

    prior = pd.read_csv(PRIOR, keep_default_na=False, na_values=[""]).set_index("gene")["prior"]
    atlas = set(pd.read_csv(ATLAS_GENES, usecols=["gene"]).gene)
    summary = []
    for name, genes in sets.items():
        src, url, retrieved = meta[name]
        in_prior = [g for g in genes if g in prior.index]
        summary.append({"set": name, "size": len(genes), "source": src, "url": url, "retrieval_date": retrieved,
                        "n_in_prior": len(in_prior), "n_in_atlas": sum(g in atlas for g in genes),
                        "n_prior_ge_0.5": int((prior.loc[in_prior] >= 0.5).sum()),
                        "n_teammate_clinical_1": len(set(genes) & clinical_1)})
        print(f"{name}: {len(genes)} genes; not in atlas: {sorted(set(genes) - atlas)}; "
              f"not in prior: {sorted(set(genes) - set(prior.index))}")
    summary = pd.DataFrame(summary)
    summary.to_csv(OUT / "summary.csv", index=False)
    with pd.option_context("display.width", 200):
        print(summary.drop(columns=["source", "url"]).to_string(index=False))

    for name in ("approved_ibd_targets", "approved_ibd_targets_core"):
        s = set(sets[name])
        print(f"{name} vs teammate c_clinical == 1 ({len(clinical_1)} genes): overlap {len(s & clinical_1)}; "
              f"only OT approved: {sorted(s - clinical_1)}; only teammate: {sorted(clinical_1 - s)}")


if __name__ == "__main__":
    main()
