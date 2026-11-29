import importlib.util
import re
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "out" / "Ranking"
SUB = ROOT / "submissions"
SYMBOL = re.compile(r"^[A-Za-z0-9][A-Za-z0-9\-\.]*$")

_spec = importlib.util.spec_from_file_location("fuse", ROOT / "src/ranking/40_fuse_and_validate.py")
fuse = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(fuse)


def evidence_summary(r) -> str:
    parts = []
    if r["prior"] > 0:
        parts.append(f"prior {r['prior']:.2f} ({r.get('evidence', '') if pd.notna(r.get('evidence')) else 'n/a'})")
    if pd.notna(r.get("clinical_source")) and str(r.get("clinical_source")):
        parts.append(str(r["clinical_source"]).split(":upgraded")[0])
    if pd.notna(r.get("de_primary")):
        parts.append(f"DE up {r['best_group']} (std_effect {r['de_primary']:.2f}"
                     + (", within-CD confirmed)" if bool(r.get("both_contrasts")) else ")"))
    elif pd.notna(r.get("de_within_cd")):
        parts.append(f"within-CD up {r.get('best_group_within_cd', '')} ({r['de_within_cd']:.2f})")
    if bool(r.get("substate_marker")) is True:
        parts.append("disease sub-state marker")
    return "; ".join(parts)


def main():
    final = pd.read_csv(OUT / "ranking_final.csv")
    prior_genes = set(pd.read_csv(OUT / "prior_score.csv")["gene"])
    atlas_genes = set(pd.read_csv(ROOT / "out/DataAnalysis/tables/genefilter_gene_table.csv", usecols=["gene"])["gene"])

    assert len(final) == 100, len(final)
    assert list(final["rank"]) == list(range(1, 101))
    assert final["gene"].is_unique
    bad_sym = [g for g in final["gene"] if not SYMBOL.match(g)]
    assert not bad_sym, bad_sym
    missing = [g for g in final["gene"] if g not in atlas_genes and g not in prior_genes]
    assert not missing, missing
    hard = [g for g in final["gene"] if fuse.hard_exclusion(g)]
    assert not hard, hard
    assert not final["gene"].str.match(fuse.STRESS).any()
    path_counts = final.loc[final["pathway"] != "other", "pathway"].value_counts()
    if len(path_counts) and path_counts.max() > 25:
        print(f"WARNING: pathway over-represented: {path_counts.idxmax()} = {path_counts.max()}")

    final["evidence_summary"] = final.apply(evidence_summary, axis=1)
    cols = ["rank", "gene", "score", "prior", "c_data", "de_primary", "de_within_cd", "best_group",
            "pathway", "evidence_summary"]
    SUB.mkdir(exist_ok=True)
    final[["rank", "gene"]].to_csv(SUB / "submission_v1_Montana.csv", index=False)
    final[cols].to_csv(SUB / "submission_v1_detail.csv", index=False)
    pd.set_option("display.width", 250)
    print(final[["rank", "gene", "score", "prior", "c_data", "best_group", "pathway"]].head(30).to_string(index=False))
    print("sanity checks passed; wrote", SUB / "submission_v1_Montana.csv")


if __name__ == "__main__":
    main()
