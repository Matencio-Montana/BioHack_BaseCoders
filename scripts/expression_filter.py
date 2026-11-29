"""Expression filter for a ranked target list, applied as its own decision (before any LR step).

Step A  Detection table for every gene in the atlas (cached):
        % of cells with a count > 0, per focus cell group in CD_inflamed cells and per atlas
        cell type (all conditions), plus mean counts-per-10k used for the contamination floor.
Step B  Filter decisions for the list (default: results/combined/Submission_1.csv).

Rule
  FAIL    the gene is detected in < FOCUS_MIN_PCT % of inflamed cells in every focus group
          (fibroblasts and the four macrophage labels).
  EXEMPT  a failing gene is kept (and flagged) if BOTH hold:
            - it is the target of an approved or Phase 3 IBD drug (prior c_clinical >= EXEMPT_CLIN), and
            - it is detected in >= EXEMPT_ANY_PCT % of cells of at least one atlas cell type,
              i.e. the cell the drug acts on is present in the tissue even if it is not a focus cell.
  REMOVE  fails and is not exempt.

Nothing existing is overwritten. Outputs go to results/expression_filter/:
  detection.csv          one row per gene
  filter_decisions.csv   one row per list gene: detection, clinical score, decision, reason

Usage (repo root, venv active):
  python scripts/expression_filter.py [--h5ad IBDverse_TI_atlas_300k_cells.h5ad]
                                      [--list results/combined/Submission_1.csv] [--rebuild]
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
RES = REPO / "results"
OUT = RES / "expression_filter"

FOCUS_MIN_PCT = 1.0      # fail below this in every focus group (inflamed cells)
EXEMPT_CLIN = 0.8        # approved (1.0) or Phase 3 (0.8) IBD drug target
EXEMPT_ANY_PCT = 1.0     # and detected in >= this % of some atlas cell type
FLAG_PCT = 5.0           # 1-5 %: kept, reported as "low in focus cells"

FOCUS = {
    "Fibroblasts": ["Fibroblasts"],
    "Macrophages_CD163_hi": ["Macrophages CD163-hi"],
    "Macrophages_CD163_lo": ["Macrophages CD163-lo"],
    "Macrophages_ITGA4": ["Macrophages ITGA4+"],
    "Macrophages_CCL3_4": ["Macrophages CCL3/4+ CXCL9/10+"],
}
FOCUS["Macrophages_all"] = sum((v for k, v in FOCUS.items() if k.startswith("Macrophages_")), [])
# Genes that fibroblasts do not express: their level in fibroblasts measures ambient RNA / doublets.
CONTAM_MARKERS = ["PTPRC", "CD3E", "CD3D", "CD2", "TRAC", "CCL5", "NKG7", "JCHAIN", "IGKC", "CD79A",
                  "MS4A1", "LYZ", "S100A8", "S100A9", "EPCAM"]
CHUNK = 25000


def build_detection(h5ad):
    import anndata as ad
    import scipy.sparse as sp

    a = ad.read_h5ad(h5ad, backed="r")
    genes = pd.Index(a.var_names)
    labs = a.obs["label"].astype(str).to_numpy()
    cond = a.obs["condition"].astype(str).to_numpy()
    keys = pd.Index(sorted(set(zip(labs, cond))))
    kidx = keys.get_indexer(list(zip(labs, cond)))
    nk, ng = len(keys), len(genes)
    n_expr, s_cp = np.zeros((nk, ng)), np.zeros((nk, ng))
    n_cell = np.bincount(kidx, minlength=nk).astype(float)
    for s in range(0, a.n_obs, CHUNK):
        X = sp.csr_matrix(a[s:s + CHUNK].X).astype(np.float64)
        ki = kidx[s:s + X.shape[0]]
        ind = sp.csr_matrix((np.ones(len(ki)), (ki, np.arange(len(ki)))), shape=(nk, len(ki)))
        lib = np.asarray(X.sum(1)).ravel()
        n_expr += (ind @ (X > 0).astype(np.float64)).toarray()
        s_cp += (ind @ (sp.diags(1e4 / np.maximum(lib, 1)) @ X)).toarray()
        print(f"  {min(s + CHUNK, a.n_obs):,} / {a.n_obs:,} cells", flush=True)

    k_lab = np.array([k[0] for k in keys])
    k_cond = np.array([k[1] for k in keys])

    def pooled(mask):   # (% detected, mean CP10k) over all cells in the selected keys
        n = n_cell[mask].sum()
        return 100 * n_expr[mask].sum(0) / n, s_cp[mask].sum(0) / n

    d = pd.DataFrame(index=genes)
    d.index.name = "gene"
    infl = k_cond == "CD_inflamed"
    for name, labels in FOCUS.items():
        d[f"pct_infl__{name}"], d[f"cp10k_infl__{name}"] = pooled(infl & np.isin(k_lab, labels))
    single = [f"pct_infl__{n}" for n in FOCUS if n != "Macrophages_all"]
    d["focus_max_pct_infl"] = d[single].max(axis=1)
    d["focus_best"] = d[single].idxmax(axis=1).str.replace("pct_infl__", "")
    d["cp10k_infl__tissue"] = pooled(infl)[1]
    all_labels = sorted(set(k_lab))
    by_label = pd.DataFrame({l: pooled(k_lab == l)[0] for l in all_labels}, index=genes)
    d["anylabel_max_pct"] = by_label.max(axis=1)
    d["anylabel_top"] = by_label.idxmax(axis=1)
    d["n_labels_ge10pct"] = (by_label >= 10).sum(axis=1)
    d["n_labels_total"] = len(all_labels)
    # Fibroblast level relative to the whole inflamed tissue. For genes fibroblasts do not make,
    # this ratio is the contamination floor (ambient RNA + doublets).
    d["fib_tissue_ratio_infl"] = d["cp10k_infl__Fibroblasts"] / d["cp10k_infl__tissue"].replace(0, np.nan)
    floor = d.loc[[m for m in CONTAM_MARKERS if m in d.index], "fib_tissue_ratio_infl"].median()
    d["fib_x_contam_floor"] = d["fib_tissue_ratio_infl"] / floor
    return d.round(4), floor


def decide(genes, det, prior):
    rows = []
    for rank, g in enumerate(genes, start=1):
        if g not in det.index:
            rows.append({"rank": rank, "gene": g, "decision": "keep", "reason": "not in atlas var_names (not assessed)"})
            continue
        fmax, amax = det.at[g, "focus_max_pct_infl"], det.at[g, "anylabel_max_pct"]
        clin = float(prior["c_clinical"].get(g, 0.0))
        fail = fmax < FOCUS_MIN_PCT
        exempt = fail and clin >= EXEMPT_CLIN and amax >= EXEMPT_ANY_PCT
        if not fail:
            decision = "keep"
            reason = "low in focus cells (1-5%), kept" if fmax < FLAG_PCT else ""
        elif exempt:
            decision = "keep (exempt)"
            reason = (f"< {FOCUS_MIN_PCT:g}% in focus cells, but approved/Phase 3 target detected in "
                      f"{amax:.1f}% of {det.at[g, 'anylabel_top']}")
        else:
            decision = "REMOVE"
            why = []
            if clin < EXEMPT_CLIN:
                why.append(f"no approved/Phase 3 IBD drug (clinical {clin:.2f})")
            if amax < EXEMPT_ANY_PCT:
                why.append(f"< {EXEMPT_ANY_PCT:g}% in every atlas cell type (max {amax:.2f}%)")
            reason = f"< {FOCUS_MIN_PCT:g}% in focus cells; " + "; ".join(why)
        rows.append({"rank": rank, "gene": g, "focus_max_pct_infl": fmax, "focus_best": det.at[g, "focus_best"],
                     "anylabel_max_pct": amax, "anylabel_top": det.at[g, "anylabel_top"],
                     "n_labels_ge10pct": int(det.at[g, "n_labels_ge10pct"]), "c_clinical": clin,
                     "c_genetics": float(prior["c_genetics"].get(g, 0.0)), "decision": decision, "reason": reason})
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--h5ad", default=str(REPO / "IBDverse_TI_atlas_300k_cells.h5ad"))
    ap.add_argument("--list", default=str(RES / "combined/Submission_1.csv"))
    ap.add_argument("--rebuild", action="store_true", help="recompute detection.csv from the h5ad")
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)

    det_file = OUT / "detection.csv"
    if args.rebuild or not det_file.exists():
        print("Building detection table from the atlas ...")
        det, floor = build_detection(args.h5ad)
        det.to_csv(det_file)
        print(f"wrote {det_file} ({len(det):,} genes); fibroblast contamination floor = {floor:.3f}")
    det = pd.read_csv(det_file, index_col="gene")

    prior = pd.read_csv(RES / "combined/prior_ibd/prior_targets_ibd.csv", index_col="symbol")
    genes = pd.read_csv(args.list).sort_values("rank")["gene"].tolist()
    dec = decide(genes, det, prior)
    dec.to_csv(OUT / "filter_decisions.csv", index=False)

    low = dec[dec["focus_max_pct_infl"] < FLAG_PCT]
    print(f"\n{len(genes)} genes in {args.list}")
    print(f"detected in < {FLAG_PCT:g}% of inflamed cells in every focus group: {len(low)}")
    print(f"detected in < {FOCUS_MIN_PCT:g}% (fail): {int((dec['focus_max_pct_infl'] < FOCUS_MIN_PCT).sum())}")
    cols = ["rank", "gene", "focus_max_pct_infl", "anylabel_max_pct", "anylabel_top", "c_clinical", "decision", "reason"]
    print(dec.loc[dec["focus_max_pct_infl"] < FOCUS_MIN_PCT, cols].to_string(index=False))
    print("\nREMOVE:", ", ".join(dec.loc[dec["decision"] == "REMOVE", "gene"]) or "none")
    print("kept as exempt:", ", ".join(dec.loc[dec["decision"] == "keep (exempt)", "gene"]) or "none")


if __name__ == "__main__":
    main()
