"""Download Open Targets target-disease evidence for Crohn's disease and IBD -> results/composite/ot_scores.csv"""
import json, os, urllib.request
import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
# paths: repo-relative by default; override with BIOHACK_ATLAS / BIOHACK_OUT
OUT = os.environ.get("BIOHACK_OUT", os.path.join(REPO, "results", "composite"))
os.makedirs(OUT, exist_ok=True)
API = "https://api.platform.opentargets.org/api/v4/graphql"
DISEASES = {"MONDO_0005011": "Crohn disease", "MONDO_0005265": "inflammatory bowel disease",
            "MONDO_0005101": "ulcerative colitis"}
Q = """query($id:String!,$i:Int!,$n:Int!){ disease(efoId:$id){ associatedTargets(page:{index:$i,size:$n}){
      count rows{ target{ approvedSymbol id } score datatypeScores{ id score } } } } }"""

def post(q, v):
    req = urllib.request.Request(API, json.dumps({"query": q, "variables": v}).encode(),
                                 {"Content-Type": "application/json"})
    return json.load(urllib.request.urlopen(req, timeout=60))

rows = []
for did, name in DISEASES.items():
    i, n = 0, 1000
    while True:
        at = post(Q, {"id": did, "i": i, "n": n})["data"]["disease"]["associatedTargets"]
        for r in at["rows"]:
            d = {"gene": r["target"]["approvedSymbol"], "ensembl": r["target"]["id"],
                 "disease": name, "overall": r["score"]}
            d.update({x["id"]: x["score"] for x in r["datatypeScores"]})
            rows.append(d)
        i += 1
        if i * n >= at["count"]:
            break
    print(f"{name}: {at['count']} targets")

df = pd.DataFrame(rows).fillna(0)
# best evidence across Crohn's / IBD for each gene
agg = df.drop(columns="disease").groupby(["gene", "ensembl"]).max().reset_index()
agg.to_csv(os.path.join(OUT, "ot_scores.csv"), index=False)
print("genes:", len(agg), "| evidence types:", [c for c in agg.columns if c not in ("gene", "ensembl")])
print(agg.sort_values("overall", ascending=False).head(10)[["gene", "overall", "genetic_association", "clinical"]].round(2).to_string(index=False))
