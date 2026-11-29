from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[2]
SRC = REPO / "results" / "prior_evidence" / "v2" / "prior_targets_v2.csv"
OUT = REPO / "out" / "Ranking" / "prior_score.csv"
COLS = ["gene", "ensembl_id", "prior", "c_clinical", "c_genetics", "c_animal", "c_literature",
        "clinical_source", "evidence", "n_lines", "exclude_reason", "source"]


def main():
    df = pd.read_csv(SRC, keep_default_na=False, na_values=[""])
    df = df.rename(columns={"symbol": "gene", "score": "prior"})
    df["prior"] = df["prior"].fillna(0.0)
    df["exclude_reason"] = df["exclude_reason"].fillna("")
    df["source"] = "teammate_v2"
    df = df[COLS].sort_values("prior", ascending=False, kind="mergesort")
    assert df["gene"].is_unique, "duplicate gene symbols in teammate prior"
    OUT.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT, index=False)

    print(f"wrote {OUT.relative_to(REPO)}: {len(df)} genes")
    with pd.option_context("display.width", 200, "display.max_colwidth", 60):
        print(df.head(20)[["gene", "prior", "c_clinical", "c_genetics", "evidence", "exclude_reason"]].to_string(index=False))
    for t in (0.3, 0.5, 0.9):
        print(f"prior >= {t}: {(df.prior >= t).sum()}")
    print("exclude_reason counts:")
    print(df["exclude_reason"].replace("", "<none>").value_counts().to_string())


if __name__ == "__main__":
    main()
