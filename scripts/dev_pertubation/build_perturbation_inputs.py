"""Build combined .h5ad inputs for in-silico knockout screens (Helical in-silico-perturbation).

One file per screen. Each file holds:
  reference : healthy cells of the target label, unedited
  control   : CD_inflamed cells of the target label, unedited
  <gene>    : a copy of the control cells with <gene> knocked out (raw counts set to 0)
  null_<g>  : the same edit on a random gene matched to the candidates on detection rate
The block is recorded in obs['perturbation']. .var and existing .obs columns are unchanged.

Usage (repo root, venv active):
    python scripts/build_perturbation_inputs.py IBDverse_TI_atlas_300k_cells.h5ad
"""
import argparse
import re
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

LABEL_COL, COND_COL, DONOR_COL = "label", "condition", "individual_id"
REF_COND, CTRL_COND = "Healthy", "CD_inflamed"

SCREENS = {
    # name: (obs label, cell_type in pertubation_candidates.csv, DE table group used to pick nulls)
    "Fibroblasts": ("Fibroblasts", "Fibroblasts", "Fibroblasts"),
    "Macrophages_CD163_hi": ("Macrophages CD163-hi", "Macrophages", "Macrophages_CD163_hi"),
}

# Same exclusion patterns as scripts/pseudobulk_de.py: never used as null genes either.
EXCLUDE = re.compile(
    r"^MT-|^(RPL|RPS|MRPL|MRPS)\d|^RPLP\d$|^(IG[HKL][VDJC]|IGH[AGMDE]P?\d*$|JCHAIN$)"
    r"|^HB[ABDEGMQZ]\d?$|^(A[CLP]\d{6}\.\d+|LINC\d+|.*-AS\d)$"
)


def balanced_sample(obs: pd.DataFrame, n: int, rng) -> pd.Index:
    """Take ~n cells spread across donors: round-robin over donors in random order."""
    per_donor = [rng.permutation(g.index.to_numpy()) for _, g in obs.groupby(DONOR_COL, observed=True)]
    rng.shuffle(per_donor)
    picked, depth = [], 0
    while len(picked) < n and any(depth < len(c) for c in per_donor):
        for cells in per_donor:
            if depth < len(cells):
                picked.append(cells[depth])
                if len(picked) == n:
                    break
        depth += 1
    return pd.Index(picked)


def knockout(X: sp.csr_matrix, col: int) -> sp.csr_matrix:
    Y = X.copy()
    Y.data[Y.indices == col] = 0
    Y.eliminate_zeros()
    return Y


def pick_nulls(cand_det: pd.Series, pool_det: pd.Series, n: int, rng) -> list:
    """For n quantiles of the candidates' detection rates, take a random unused pool gene
    among the 5 closest in detection rate."""
    targets = np.quantile(cand_det.to_numpy(), np.linspace(0, 1, n))
    avail = pool_det.copy()
    out = []
    for t in rng.permutation(targets):
        closest = (avail - t).abs().nsmallest(5).index
        g = rng.choice(closest)
        out.append(g)
        avail = avail.drop(g)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("h5ad")
    ap.add_argument("--candidates", default="pertubation_candidates.csv")
    ap.add_argument("--de-dir", default="results/pseudobulk")
    ap.add_argument("--outdir", default="results/perturbation")
    ap.add_argument("--n-ref", type=int, default=500)
    ap.add_argument("--n-ctrl", type=int, default=100)
    ap.add_argument("--n-null", type=int, default=100)
    ap.add_argument("--min-detect", type=float, default=0.05)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    cands_all = pd.read_csv(args.candidates)
    adata = ad.read_h5ad(args.h5ad, backed="r")
    var = adata.var.copy()
    var_names = adata.var_names
    assert var_names.is_unique and not var["gene_ids"].duplicated().any()
    col_of = pd.Series(np.arange(len(var_names)), index=var_names)
    # Symbols where scanpy-style de-duplication created a "-1" twin (e.g. RGS5 and RGS5-1
    # are different Ensembl genes). Real names like NKX6-1 have no un-suffixed twin.
    dedup_twins = {v for v in var_names if v.endswith("-1") and v[:-2] in col_of.index}

    report = []
    for screen, (label, cell_type, de_group) in SCREENS.items():
        rng = np.random.default_rng(args.seed)
        obs = adata.obs
        ref_cells = balanced_sample(obs[(obs[LABEL_COL] == label) & (obs[COND_COL] == REF_COND)], args.n_ref, rng)
        ctrl_cells = balanced_sample(obs[(obs[LABEL_COL] == label) & (obs[COND_COL] == CTRL_COND)], args.n_ctrl, rng)
        pos = pd.Series(np.arange(adata.n_obs), index=adata.obs_names)
        ref = adata[np.sort(pos[ref_cells].to_numpy())].to_memory()
        ctrl = adata[np.sort(pos[ctrl_cells].to_numpy())].to_memory()
        Xc = sp.csr_matrix(ctrl.X)
        Xr = sp.csr_matrix(ref.X)
        det = pd.Series(np.asarray((Xc > 0).mean(axis=0)).ravel(), index=var_names)

        # ---- candidates
        genes = cands_all.loc[cands_all.cell_type == cell_type, "gene"].tolist()
        dropped = {}
        kept = []
        for g in genes:
            if g not in col_of.index:
                dropped[g] = "not in dataset var_names"
            elif det[g] < args.min_detect:
                dropped[g] = f"detected in {det[g]:.0%} of control cells (< {args.min_detect:.0%})"
            else:
                kept.append(g)

        # ---- nulls: expressed, not a candidate of any cell type, not DE in this group,
        # not on the exclusion list, not a dedup twin of a candidate
        de = pd.read_csv(Path(args.de_dir) / f"de_{de_group}__CD_inflamed_vs_Healthy.csv", index_col=0)
        de_sig = set(de.index[de["padj"] < 0.05])
        all_cands = set(cands_all["gene"])
        pool = det[(det >= args.min_detect)
                   & ~det.index.isin(all_cands | de_sig)
                   & ~det.index.str.match(EXCLUDE)
                   & ~det.index.isin(dedup_twins)]
        nulls = pick_nulls(det[kept], pool, args.n_null, rng)

        # ---- assemble
        blocks_X = [Xr, Xc]
        blocks_obs = [ref.obs.assign(perturbation="reference"), ctrl.obs.assign(perturbation="control")]
        edits = [(g, g) for g in kept] + [(f"null_{g}", g) for g in nulls]
        for tag, g in edits:
            blocks_X.append(knockout(Xc, int(col_of[g])))
            blocks_obs.append(ctrl.obs.assign(perturbation=tag))
        X = sp.vstack(blocks_X, format="csr").astype(np.float32)
        new_obs = pd.concat(blocks_obs)
        new_obs.index = [f"{c}__{p}" for c, p in zip(new_obs.index, new_obs["perturbation"])]
        new_obs["perturbation"] = new_obs["perturbation"].astype("category")
        out = ad.AnnData(X=X, obs=new_obs, var=var)
        out.uns["perturbation_info"] = {
            "edit": "knockout: raw counts of the gene set to 0 in a copy of the control cells",
            "label_column": LABEL_COL, "label": label,
            "condition_column": COND_COL, "reference": REF_COND, "control": CTRL_COND,
            "seed": args.seed,
        }
        path = outdir / f"ko_{screen}.h5ad"
        out.write_h5ad(path, compression="gzip")

        # gene manifest with Ensembl IDs
        man = pd.DataFrame(
            [(tag, g, var.loc[g, "gene_ids"], "null_control" if tag.startswith("null_") else "candidate",
              det[g], g in dedup_twins or f"{g}-1" in dedup_twins) for tag, g in edits],
            columns=["perturbation", "gene_symbol", "ensembl_id", "kind", "detect_frac_control", "has_dedup_twin"],
        )
        man.to_csv(outdir / f"ko_{screen}_genes.csv", index=False)
        pd.Series(dropped, name="reason").rename_axis("gene").to_csv(outdir / f"ko_{screen}_dropped.csv")

        size_mb = path.stat().st_size / 1e6
        report.append({
            "screen": screen, "label": label,
            "ref_cells": ref.n_obs, "ref_donors": ref.obs[DONOR_COL].nunique(),
            "ctrl_cells": ctrl.n_obs, "ctrl_donors": ctrl.obs[DONOR_COL].nunique(),
            "candidates_in": len(genes), "candidates_kept": len(kept), "candidates_dropped": len(dropped),
            "nulls": len(nulls),
            "cand_detect_median": round(float(det[kept].median()), 3),
            "null_detect_median": round(float(det[nulls].median()), 3),
            "total_cells": out.n_obs, "file_MB": round(size_mb, 1),
            "dedup_twin_genes": man.loc[man.has_dedup_twin, "gene_symbol"].tolist(),
        })
        print(report[-1], flush=True)

    pd.DataFrame(report).to_csv(outdir / "build_report.csv", index=False)


if __name__ == "__main__":
    main()
