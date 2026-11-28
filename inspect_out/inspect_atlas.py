"""Inspect the IBD atlas before any modelling.

Usage:  python inspect_atlas.py /path/to/IBDverse_TI_atlas_300k_cells.h5ad [out_dir]

Reads the file in backed mode (obs and a small slice of X only), so it should
not need much RAM. Writes donor x cell-type counts to out_dir (default: ./inspect_out).
"""
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

FOCUS = [
    "Fibroblasts",
    "Macrophages CD163-lo",
    "Macrophages CD163-hi",
    "Macrophages ITGA4+",
    "Macrophages CCL3/4+ CXCL9/10+",
    "Monocytes S100A8/9+",
    "Monocytes SOD2+",
]
BATCH_COLS = ["bead_version", "bead_lot", "chip_version", "chip_lot",
              "enzyme_lot_BLP", "gem_lot"]


def main():
    path = Path(sys.argv[1])
    out = Path(sys.argv[2] if len(sys.argv) > 2 else "inspect_out")
    out.mkdir(parents=True, exist_ok=True)

    a = ad.read_h5ad(path, backed="r")
    obs, var = a.obs, a.var
    print(f"shape: {a.shape}")
    print(f"obs columns: {list(obs.columns)}")
    print(f"var columns: {list(var.columns)}")

    # 1. Are the counts raw integers?
    sub = a.X[:2000]
    vals = sub.data if sp.issparse(sub) else np.asarray(sub).ravel()
    vals = vals[vals != 0]
    print(f"\nX slice: nonzero values whole numbers = "
          f"{bool(np.all(vals == np.round(vals)))}, max = {vals.max():.0f}")

    # 2. Gene IDs
    dup = [g for g in var.index if g.endswith("-1")]
    print(f"\ngenes with a '-1' suffix (map these back before submitting): {len(dup)}")
    if "gene_ids" in var:
        print("example gene_ids:", var["gene_ids"].head(3).tolist())

    # 3. Donors, conditions
    donors = obs.drop_duplicates("individual_id").set_index("individual_id")
    print(f"\ndonors: {len(donors)}")
    print(pd.crosstab(donors["condition"], donors["cohort"]))

    # 4. Donor x focus-label counts
    focus = obs[obs["label"].isin(FOCUS)]
    counts = (focus.groupby(["individual_id", "label"], observed=True)
              .size().unstack(fill_value=0).reindex(columns=FOCUS, fill_value=0))
    counts["condition"] = donors.loc[counts.index, "condition"]
    counts.to_csv(out / "donor_by_focus_label_counts.csv")
    print("\nDonors with at least N cells, per focus label and condition:")
    for n in (10, 20, 50):
        print(f"\n>= {n} cells")
        print((counts[FOCUS] >= n).groupby(counts["condition"]).sum().T)

    # 5. Can the batch columns go into a DE design?
    cols = ["condition", "sex", "age_binned_10"] + [c for c in BATCH_COLS if c in donors]
    print("\nNA counts per donor-level covariate:")
    for c in cols:
        print(f"  {c}: {int((donors[c].astype(str) == 'NA').sum())} NA, "
              f"{donors[c].nunique()} levels")
    print("\nIncremental design rank check (donor level):")
    design = pd.get_dummies(donors[["condition"]].astype(str), drop_first=True)
    for c in cols[1:]:
        trial = pd.concat(
            [design, pd.get_dummies(donors[[c]].astype(str), drop_first=True)], axis=1
        ).astype(float)
        with_intercept = np.column_stack([np.ones(len(trial)), trial.values])
        rank, ncol = np.linalg.matrix_rank(with_intercept), with_intercept.shape[1]
        ok = rank == ncol
        print(f"  + {c:16s} columns={ncol:3d} rank={rank:3d} -> "
              f"{'ok' if ok else 'COLLINEAR, do not add'}")
        if ok:
            design = trial
    print(f"\nWrote {out / 'donor_by_focus_label_counts.csv'}")


if __name__ == "__main__":
    main()