"""IBD prior for the combined ranking: the v2 prior-evidence score with mechanism mis-links removed.

v2 (scripts/merge_prior_evidence_v2.py, results/prior_evidence/v2/) is reused unchanged and not
overwritten. Disease scope is IBD: for each gene, evidence is the max over IBD, Crohn's disease
and ulcerative colitis, exactly as in v2.

Two changes from v2:
  1. Mis-links: drug -> gene links that give clinical credit without IBD biology are removed
     (the genes keep any genetic / animal / literature evidence):
       caffeine -> ADORA1/2A/2B/3        symptom/lifestyle trial, not an anti-inflammatory hypothesis
       plecanatide, linaclotide -> GUCY2C symptomatic secretagogues for constipation
       thalidomide-class -> CUL4A, DDB1, RBX1
                                         the drug binds CRBN; these are scaffold proteins of the
                                         same E3 complex, listed by the complex-level annotation
  2. Exclusion: PTGS1 / PTGS2 (COX-1/2). Their clinical credit comes from NSAID trials (aspirin,
     celecoxib) and from mesalamine's uncertain COX mechanism. NSAIDs are painkillers, the
     co-medication class v1 already excludes. Exempt if IBD genetics >= 0.5, as in v2 (neither is).

Output: results/combined/prior_ibd/prior_targets_ibd.csv
"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import merge_prior_evidence_v2 as v2  # noqa: E402

RES = Path(__file__).resolve().parents[1] / "results"
OUT = RES / "combined" / "prior_ibd"

MISLINKS = {
    "CAFFEINE": {"ADORA1", "ADORA2A", "ADORA2B", "ADORA3"},
    "PLECANATIDE": {"GUCY2C"},
    "LINACLOTIDE": {"GUCY2C"},
    "THALIDOMIDE": {"CUL4A", "DDB1", "RBX1"},
    "LENALIDOMIDE": {"CUL4A", "DDB1", "RBX1"},
    "POMALIDOMIDE": {"CUL4A", "DDB1", "RBX1"},
}
EXTRA_EXCLUDE = {"PTGS1": "NSAID / analgesic co-medication (COX)", "PTGS2": "NSAID / analgesic co-medication (COX)"}

_orig_clinical_by_gene = v2.clinical_by_gene


def clinical_by_gene_no_mislinks(drug_rows, params):
    rows = []
    for r in drug_rows:
        drop = MISLINKS.get(str(r["drug"]).upper())
        rows.append(dict(r, moas=[(m, set(ts) - drop) for m, ts in r["moas"]]) if drop else r)
    return _orig_clinical_by_gene(rows, params)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    v2.clinical_by_gene = clinical_by_gene_no_mislinks   # used inside v2.build()
    df, _, _ = v2.build()
    ranked = v2.score(df)                                # v2 weights, tie-breaks and exclusions
    for g, why in EXTRA_EXCLUDE.items():
        if g in ranked.index and ranked.at[g, "c_genetics"] < 0.5 and ranked.at[g, "exclude_reason"] == "":
            ranked.at[g, "exclude_reason"] = why
    keep = ranked["exclude_reason"] == ""
    ranked = pd.concat([ranked[keep], ranked[~keep]])
    ranked["rank"] = pd.array(list(range(1, int(keep.sum()) + 1)) + [None] * int((~keep).sum()), dtype="Int64")

    v2rank = pd.read_csv(RES / "prior_evidence/v2/prior_targets_v2.csv", index_col="symbol")["rank"]
    ranked["rank_v2"] = v2rank.reindex(ranked.index)
    cols = ["rank", "rank_v2", "ensembl_id", "score", "evidence", "c_clinical", "c_genetics", "c_animal",
            "c_literature", "clinical_source", "n_lines", "exclude_reason"]
    ranked[cols].to_csv(OUT / "prior_targets_ibd.csv")

    t_new = set(ranked[ranked["rank"].notna()].index[:100])
    t_old = set(v2rank[v2rank <= 100].index)
    print(f"{len(ranked)} genes -> {OUT / 'prior_targets_ibd.csv'}")
    print(f"top-100 overlap with v2: {len(t_new & t_old)}; left: {sorted(t_old - t_new)}; entered: {sorted(t_new - t_old)}")


if __name__ == "__main__":
    main()
