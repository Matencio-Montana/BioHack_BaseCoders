"""Build a prior-evidence table of IBD drug targets from the Amass API.

Route: TrialCore (indication filter) -> DrugCore (molecules) -> GeneCore (targets).

v1 searched DrugCore by disease text, which ranks by description wording and
missed the real IBD drugs (infliximab, vedolizumab, ustekinumab, ...). Trials
carry structured conditions, so we use them as the indication filter instead.

  1. Search TrialCore for interventional drug/biological trials in Crohn's
     disease and ulcerative colitis. Each search returns at most 300 trials
     ranked by relevance, so we split by phase bucket to see more of them:
     2 conditions x 4 phase buckets = 8 searches.
  2. Keep trials whose conditions really are IBD, and collect the DrugCore IDs
     each one links to.
  3. Fetch each drug and read its mechanism-of-action target genes. Salts and
     other child forms often carry no MoA, so we fall back to the parent drug.
  4. Mark links from mechanisms annotated at family level (>6 genes) as
     non-specific; *_specific columns ignore them.
  5. Score each gene by the highest phase it reached in an IBD trial, then by
     the number of trials and drugs behind it.
  6. Enrich the top --n-genes genes from GeneCore (tractability, safety, LOEUF,
     essentiality).

Records are cached in results/amass/cache/, so reruns don't pay twice.

Cost ($0.05 per 20 search results, billed by limit; $0.01 per get/lookup):
  8 searches x 300 = $6.00, plus ~$0.01 per unique drug and per gene fetched.

Key: AMASS_API_KEY from the environment, or from .env at the repo root.

Usage:  python scripts/amass_ibd_targets.py [--limit 300] [--n-genes 100]
Output: results/amass/ibd_trial_targets.csv (+ trials_raw.json)
"""
import argparse
import json
import os
import re
import sys
import time
from collections import defaultdict
from pathlib import Path

import pandas as pd
import requests

BASE = "https://api.amass.tech/api/v1"
REPO = Path(__file__).resolve().parents[1]
OUT = REPO / "results" / "amass"
CACHE = OUT / "cache"

CONDITIONS = ["Crohn's disease", "ulcerative colitis"]
PHASE_BUCKETS = [
    ["EARLY_PHASE1", "PHASE1", "PHASE1/PHASE2"],
    ["PHASE2"],
    ["PHASE2/PHASE3", "PHASE3"],
    ["PHASE4"],
]
PHASE_SCORE = {"EARLY_PHASE1": 0.5, "PHASE1": 1, "PHASE1/PHASE2": 1.5, "PHASE2": 2,
               "PHASE2/PHASE3": 2.5, "PHASE3": 3, "PHASE4": 4}
# A single mechanism that maps to more genes than this is a family/complex-level
# annotation (e.g. "GABA-A receptor positive modulator" -> 19 subunits, "complex I
# inhibitor" -> ~60 NDUF genes). Those links are kept but marked non-specific.
MAX_SPECIFIC_MOA_GENES = 6
IBD_RE = re.compile(r"crohn|ulcerative|inflammatory bowel|\bibd\b|pouchitis|ileitis", re.I)


def load_key():
    key = os.environ.get("AMASS_API_KEY")
    env_file = REPO / ".env"
    if not key and env_file.exists():
        for line in env_file.read_text().splitlines():
            if line.strip().startswith("AMASS_API_KEY="):
                key = line.split("=", 1)[1].strip().strip('"').strip("'")
    if not key:
        sys.exit("AMASS_API_KEY not set (env var or .env at repo root).")
    return key


class Amass:
    def __init__(self, key):
        self.s = requests.Session()
        self.s.headers["Authorization"] = f"Bearer {key}"
        self.credits = 0

    def call(self, method, path, allow_404=False, **kw):
        for attempt in range(5):
            r = self.s.request(method, f"{BASE}{path}", timeout=60, **kw)
            if r.status_code == 429 or r.status_code >= 500:
                wait = float(r.headers.get("Retry-After", 2 ** attempt * 5))
                print(f"  {r.status_code} on {path}; waiting {wait:.0f}s")
                time.sleep(wait)
                continue
            self.credits += float(r.headers.get("X-Amass-Credit-Cost", 0) or 0)
            if r.status_code == 404 and allow_404:
                return None
            if r.status_code >= 400:
                sys.exit(f"{r.status_code} on {path}: {r.text[:500]}")
            # Pace proactively: 60 requests / 60 s per user.
            if int(r.headers.get("X-RateLimit-Remaining", 10)) < 3:
                time.sleep(15)
            return r.json()["data"]
        sys.exit(f"Gave up on {path} after retries")


class Cache:
    """amassId -> record, persisted as JSON."""
    def __init__(self, name):
        self.path = CACHE / f"{name}.json"
        self.data = json.loads(self.path.read_text()) if self.path.exists() else {}

    def save(self):
        self.path.write_text(json.dumps(self.data))


def has_moa(d):
    return any(m.get("targets") for m in (d or {}).get("mechanismsOfAction") or [])


def get_drug(api, cache, aid):
    """Drug record with MoA, falling back to the parent form if the child has none."""
    d = cache.data.get(aid)
    if d is None or ("parent" not in d and not has_moa(d)):
        d = api.call("GET", f"/cores/drugcore/records/{aid}",
                     params={"include": "parent"}, allow_404=True) or {}
        cache.data[aid] = d
    if not has_moa(d) and d.get("parent"):
        p = d["parent"]
        if p not in cache.data:
            cache.data[p] = api.call("GET", f"/cores/drugcore/records/{p}",
                                     params={"include": "parent"}, allow_404=True) or {}
        if has_moa(cache.data[p]):
            return cache.data[p]
    return d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=300, help="trials per search (max 300)")
    ap.add_argument("--n-genes", type=int, default=100, help="top genes to enrich in GeneCore")
    args = ap.parse_args()
    CACHE.mkdir(parents=True, exist_ok=True)
    api = Amass(load_key())

    # 1-2. TrialCore searches
    trials_path = OUT / "trials_raw.json"
    if trials_path.exists():
        trials = json.loads(trials_path.read_text())
        print(f"Loaded {len(trials)} cached trials from {trials_path.name}")
    else:
        trials = {}
        for cond in CONDITIONS:
            for bucket in PHASE_BUCKETS:
                recs = api.call("GET", "/cores/trialcore/records", params={
                    "query": cond, "studyType": "INTERVENTIONAL",
                    "interventionType": ["DRUG", "BIOLOGICAL"], "phase": bucket,
                    "include": "referencesDrugCore", "limit": args.limit})
                print(f"TrialCore '{cond}' {'/'.join(bucket)}: {len(recs)} trials"
                      f"{'  (hit limit)' if len(recs) >= args.limit else ''}")
                for t in recs:
                    trials[t["amassId"]] = t
        trials_path.write_text(json.dumps(trials, indent=1))

    def is_ibd(t):
        text = " ".join((t.get("conditions") or []) + (t.get("conditionMeshTerms") or []))
        return bool(IBD_RE.search(text))

    ibd = {k: t for k, t in trials.items() if is_ibd(t)}
    with_drugs = {k: t for k, t in ibd.items() if t.get("referencesDrugCore")}
    drug_ids = sorted({d for t in with_drugs.values() for d in t["referencesDrugCore"]})
    print(f"Unique trials: {len(trials)} | IBD conditions: {len(ibd)} | "
          f"with linked drugs: {len(with_drugs)} | unique drugs: {len(drug_ids)}")

    # 3. DrugCore records -> MoA targets
    dcache = Cache("drugs")
    for n, aid in enumerate(drug_ids, 1):
        get_drug(api, dcache, aid)
        if n % 50 == 0:
            print(f"  drugs {n}/{len(drug_ids)}")
            dcache.save()
    dcache.save()
    drugs = {aid: get_drug(api, dcache, aid) for aid in drug_ids}
    print(f"Drugs with MoA targets: {sum(has_moa(d) for d in drugs.values())}/{len(drugs)}")

    # 4. Aggregate per target gene
    tg = defaultdict(lambda: {"symbol": None, "trials": set(), "drugs": set(),
                              "actions": set(), "max_phase": 0.0, "cd": 0, "uc": 0,
                              "industry_trials": set(), "spec_trials": set(),
                              "spec_max_phase": 0.0, "moa_size": 99})
    for tid, t in with_drugs.items():
        ph = PHASE_SCORE.get(t.get("phase"), 0)
        cond_text = " ".join((t.get("conditions") or []) + (t.get("conditionMeshTerms") or [])).lower()
        for aid in t["referencesDrugCore"]:
            d = drugs.get(aid) or {}
            for moa in d.get("mechanismsOfAction") or []:
                n_moa = len({g.get("ensemblId") for g in moa.get("targets") or []})
                specific = n_moa <= MAX_SPECIFIC_MOA_GENES
                for g in moa.get("targets") or []:
                    eid = g.get("ensemblId")
                    if not eid:
                        continue
                    r = tg[eid]
                    r["symbol"] = g.get("symbol")
                    if tid not in r["trials"]:
                        r["cd"] += "crohn" in cond_text
                        r["uc"] += "ulcerative" in cond_text
                    r["trials"].add(tid)
                    r["drugs"].add(d.get("name") or aid)
                    if moa.get("actionType"):
                        r["actions"].add(moa["actionType"])
                    if t.get("sponsorType") == "INDUSTRY":
                        r["industry_trials"].add(tid)
                    r["max_phase"] = max(r["max_phase"], ph)
                    r["moa_size"] = min(r["moa_size"], n_moa)
                    if specific:
                        r["spec_trials"].add(tid)
                        r["spec_max_phase"] = max(r["spec_max_phase"], ph)

    rows = [{
        "symbol": r["symbol"], "ensembl_id": eid,
        "max_ibd_phase": r["max_phase"],
        "n_ibd_trials": len(r["trials"]),
        "max_ibd_phase_specific": r["spec_max_phase"],
        "n_ibd_trials_specific": len(r["spec_trials"]),
        "min_moa_genes": r["moa_size"],
        "n_industry_trials": len(r["industry_trials"]),
        "n_cd_trials": r["cd"], "n_uc_trials": r["uc"],
        "n_drugs": len(r["drugs"]),
        "action_types": ";".join(sorted(r["actions"])),
        "drugs": ";".join(sorted(r["drugs"])),
    } for eid, r in tg.items()]
    df = (pd.DataFrame(rows)
            .sort_values(["max_ibd_phase_specific", "n_ibd_trials_specific", "max_ibd_phase", "n_drugs"], ascending=False)
            .reset_index(drop=True))
    print(f"Unique target genes: {len(df)}")

    # 5. GeneCore enrichment for the top genes
    gcache = Cache("genes")  # keyed by Ensembl ID
    old = OUT / "v1_drugcore_search" / "genes_raw.json"
    if old.exists():
        for k, v in json.loads(old.read_text()).items():
            gcache.data.setdefault(k, v)
    top = [e for e in df["ensembl_id"].head(args.n_genes) if e not in gcache.data]
    for i in range(0, len(top), 100):
        res = api.call("POST", "/cores/genecore/records/lookup",
                       json={"items": [{"ensemblGeneId": e} for e in top[i:i + 100]]})
        for item in res:
            if "error" not in item and item.get("amassIds"):
                eid = item["input"]["ensemblGeneId"]
                gcache.data[eid] = api.call("GET", f"/cores/genecore/records/{item['amassIds'][0]}")
    gcache.save()

    def gfield(eid, fn):
        g = gcache.data.get(eid)
        return fn(g) if g else None

    df["name"] = df.ensembl_id.map(lambda e: gfield(e, lambda g: g.get("name")))
    df["target_class"] = df.ensembl_id.map(lambda e: gfield(
        e, lambda g: " > ".join((g.get("targetClass") or {}).get("path") or [])))
    df["n_safety_liabilities"] = df.ensembl_id.map(lambda e: gfield(
        e, lambda g: len(g.get("safetyLiabilities") or [])))
    df["loeuf"] = df.ensembl_id.map(lambda e: gfield(
        e, lambda g: ((g.get("gnomadConstraint") or {}).get("lossOfFunction") or {}).get("loeuf")))
    df["is_essential"] = df.ensembl_id.map(lambda e: gfield(
        e, lambda g: (g.get("depmapEssentiality") or {}).get("isEssential")))

    df.insert(0, "rank", range(1, len(df) + 1))
    df.to_csv(OUT / "ibd_trial_targets.csv", index=False)
    print(f"\nWrote {len(df)} genes to {OUT / 'ibd_trial_targets.csv'}")
    print(f"Credits reported by X-Amass-Credit-Cost this run: {api.credits:.0f}")
    print(df[["rank", "symbol", "max_ibd_phase_specific", "n_ibd_trials_specific", "n_drugs"]]
          .head(40).to_string(index=False))


if __name__ == "__main__":
    main()
