"""Pseudobulk DESeq2 per focus cell group on the QC'd EDA subset.

Adapted from scripts/pseudobulk_de.py. Contrasts: CD_inflamed vs Healthy (primary, with
Discovery/Replication replication check) and CD_inflamed vs CD_uninflamed (CD donors only,
not confounded with sample series).

Usage (from repo root): python src/ranking/10_pseudobulk_de.py
"""
import argparse
import re
import time
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from anndata.io import read_elem
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from pydeseq2.ds import DeseqStats

ROOT = Path(__file__).resolve().parents[2]
H5AD = ROOT / "out/DataAnalysis/data/focus_subset.h5ad"
SUBSTATES = ROOT / "out/DataAnalysis/data/q3_substates.parquet"
AMBIENT = ROOT / "out/DataAnalysis/tables/q3_fibroblast_ambient_excluded_genes.csv"
OUTDIR = ROOT / "out/Ranking/pseudobulk"

MACRO_LABELS = [
    "Macrophages CD163-lo",
    "Macrophages CD163-hi",
    "Macrophages ITGA4+",
    "Macrophages CCL3/4+ CXCL9/10+",
]
GROUPS = {"Fibroblasts": ["Fibroblasts"]}
GROUPS.update({re.sub(r"[^A-Za-z0-9]+", "_", lab).strip("_"): [lab] for lab in MACRO_LABELS})
GROUPS["Macrophages_all"] = MACRO_LABELS
# Monocyte labels have only 4-9 Healthy donors: within-CD contrast only.
WITHIN_CD_ONLY = {re.sub(r"[^A-Za-z0-9]+", "_", lab).strip("_"): [lab]
                  for lab in ["Monocytes S100A8/9+", "Monocytes SOD2+"]}
GROUPS.update(WITHIN_CD_ONLY)

MIN_GENES = 200
MAX_PCT_MT = 25
BAD_DONORS = ["IBDverse-1-A98723092B1FB1", "IBDverse-1-8D29C5BD7C12C7"]
MIN_CELLS = 10
MIN_DONORS_PER_COND = 8
# Lenient pre-filter: inflammation genes are often expressed only in a subset of inflamed
# donors; a strict filter removed known IBD genes (MMP3, TWIST1, OSM).
MIN_COUNT = 3
MIN_SAMPLES = 10
PADJ = 0.05
REP_P = 0.05
DESIGN = "~ sex + age + cohort + condition"
PRIMARY = ("CD_inflamed", "Healthy")
WITHIN_CD = ("CD_inflamed", "CD_uninflamed")
N_CPUS = 4

EXCLUDE_PATTERNS = {
    "mitochondrial": r"^MT-",
    "ribosomal": r"^(RPL|RPS|MRPL|MRPS)\d|^RPLP\d$",
    # Plasma-cell transcripts leaking in as ambient RNA.
    "immunoglobulin": r"^(IG[HKL][VDJC]|IGH[AGMDE]P?\d*$|JCHAIN$)",
    "haemoglobin": r"^HB[ABDEGMQZ]\d?$",
    "unannotated": r"^(A[CLP]\d{6}\.\d+|LINC\d+|.*-AS\d)$",
    "epithelial_ambient": r"^(DEFA5|DEFA6|REG[134][AB]?|PLA2G2A|OLFM4|FABP[126]|APOA[14]|RBP2)$",
}

# Dissociation/handling-induced genes: a shift between conditions can be technical.
STRESS_GENES = re.compile(
    r"^(FOS|FOSB|FOSL[12]|JUN|JUNB|JUND|ATF3|EGR[123]|IER[235]|DUSP1|ZFP36|ZFP36L[12]|"
    r"KLF[246]|NR4A[123]|SOCS3|PPP1R15A|HSPA1[AB]|HSPA6|HSPA8|HSPH1|HSP90AA1|DNAJB1|"
    r"CYR61|CCN1|BTG2|GADD45[BG]|MCL1|RHOB|CEBPD|SRF)$"
)
STRESS_EDA = re.compile(r"^(FOS.*|JUN.*|EGR.*|IER.*|ATF3|DUSP1|ZFP36|HSPA1A|HSPA1B|HSPA8|HSP90AA1|DNAJB1|HSPH1)$")


def flag_genes(genes: pd.Index) -> pd.Series:
    reason = pd.Series("", index=genes)
    for name, pat in EXCLUDE_PATTERNS.items():
        hit = genes.str.match(pat) & (reason == "")
        reason[hit] = name
    return reason


def is_stress(genes: pd.Index) -> np.ndarray:
    return genes.str.match(STRESS_GENES) | genes.str.match(STRESS_EDA)


def build_pseudobulk(h5ad: Path, groups: dict, bad_donors: list):
    with h5py.File(h5ad, "r") as f:
        obs = read_elem(f["obs"])
        var_names = pd.Index(read_elem(f["var"]).index.astype(str))
        focus = obs["label"].isin(sum(groups.values(), [])).to_numpy()
        counts_all = read_elem(f["layers/counts"])
    X = counts_all[np.flatnonzero(focus)].tocsr()
    del counts_all
    sobs = obs.loc[focus].copy()
    print(f"Focus cells loaded: {len(sobs):,}")

    sub = pd.read_parquet(SUBSTATES, columns=["subcluster"])
    sobs["subcluster"] = sub["subcluster"].reindex(sobs.index).astype(object)
    bad_sub = sobs["subcluster"].fillna("").str.contains(r"^\S+ (?:contam:|lowQ:)")
    qc = (
        (sobs["n_genes_by_counts"] >= MIN_GENES)
        & (sobs["pct_counts_mt"] <= MAX_PCT_MT)
        & ~sobs["individual_id"].astype(str).isin(bad_donors)
        & ~bad_sub
    ).to_numpy()
    print(f"QC: fail light QC {int(((sobs['n_genes_by_counts'] < MIN_GENES) | (sobs['pct_counts_mt'] > MAX_PCT_MT)).sum()):,}, "
          f"bad donors {int(sobs['individual_id'].astype(str).isin(bad_donors).sum()):,}, "
          f"contam/lowQ {int(bad_sub.sum()):,}; kept {int(qc.sum()):,}")
    X, sobs = X[qc], sobs.loc[qc]
    cell_counts = sobs.groupby(["label", "condition"], observed=True).size().unstack(fill_value=0)
    print(cell_counts.to_string())

    donor_meta = (
        obs.drop_duplicates("individual_id")
        .set_index("individual_id")[["condition", "sex", "age_binned_10", "cohort"]]
        .rename(columns={"age_binned_10": "age"})
    )
    donor_meta.index = donor_meta.index.astype(str)
    for c in ["condition", "sex", "cohort"]:
        donor_meta[c] = donor_meta[c].astype(str)
    # Centre and scale age: PyDESeq2 GLM is ill-conditioned when a covariate has mean or SD > 5.
    age = donor_meta["age"].astype(float)
    donor_meta["age"] = (age - age.mean()) / age.std()

    out = {}
    for gname, labels in groups.items():
        m = sobs["label"].isin(labels).to_numpy()
        donors = sobs.loc[m, "individual_id"].astype(str).to_numpy()
        uniq, inv = np.unique(donors, return_inverse=True)
        ind = sp.csr_matrix((np.ones(len(inv)), (inv, np.arange(len(inv)))), shape=(len(uniq), len(inv)))
        counts = (ind @ X[m]).toarray().round().astype(np.int64)
        meta = donor_meta.loc[uniq].copy()
        meta["n_cells"] = np.bincount(inv)
        out[gname] = (pd.DataFrame(counts, index=uniq, columns=var_names), meta)
    return out, cell_counts


def run_deseq(counts, meta, design, ref_level, test_level, shrink=True):
    keep = meta["condition"].isin([ref_level, test_level])
    counts, meta = counts.loc[keep], meta.loc[keep].copy()
    n_per = meta["condition"].value_counts()
    if (n_per.reindex([ref_level, test_level]).fillna(0) < MIN_DONORS_PER_COND).any():
        return None, n_per
    gkeep = (counts >= MIN_COUNT).sum(axis=0) >= MIN_SAMPLES
    counts = counts.loc[:, gkeep]

    meta["condition"] = pd.Categorical(meta["condition"], categories=[ref_level, test_level])
    if meta["cohort"].nunique() < 2:
        design = design.replace("+ cohort ", "")

    inference = DefaultInference(n_cpus=N_CPUS)
    dds = DeseqDataSet(counts=counts, metadata=meta, design=design, refit_cooks=True,
                       inference=inference, quiet=True)
    dds.deseq2()
    ds = DeseqStats(dds, contrast=["condition", test_level, ref_level], inference=inference, quiet=True)
    ds.summary()
    res = ds.results_df.copy()
    if shrink:
        coeff = [c for c in dds.obsm["design_matrix"].columns if c.startswith("condition")][0]
        ds.lfc_shrink(coeff=coeff)
        res["log2FC_shrunk"] = ds.results_df["log2FoldChange"]
    return res, n_per


def annotate(res, gname, n_per, ref, test, ambient):
    # Wald stat grows with sqrt(sample size); dividing by sqrt(n_eff) makes groups comparable.
    n_eff = 1.0 / (1.0 / n_per[ref] + 1.0 / n_per[test])
    res["std_effect"] = res["stat"] / np.sqrt(n_eff)
    res["exclude_reason"] = flag_genes(res.index)
    res["stress_gene"] = is_stress(res.index)
    res["ambient_suspect"] = res.index.isin(ambient) if gname == "Fibroblasts" else False
    return res.sort_values("stat", ascending=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--h5ad", default=str(H5AD))
    ap.add_argument("--outdir", default=str(OUTDIR))
    ap.add_argument("--groups", nargs="+", choices=list(GROUPS),
                    help="run only these groups (partial run: no baseline, *_partial summary files)")
    ap.add_argument("--drop-donors", nargs="*", default=[], help="extra donors to drop (sensitivity runs)")
    args = ap.parse_args()
    groups = {g: GROUPS[g] for g in args.groups} if args.groups else GROUPS
    suffix = "_partial" if args.groups else ""
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    ambient = set(pd.read_csv(AMBIENT)["gene"])
    t0 = time.time()

    pb, cell_counts = build_pseudobulk(Path(args.h5ad), groups, BAD_DONORS + args.drop_donors)
    cell_counts.to_csv(outdir / f"cells_after_qc{suffix}.csv")
    print(f"Pseudobulk built in {time.time() - t0:.0f}s", flush=True)

    summary_rows, de_tables = [], {}
    for gname, (counts, meta) in pb.items():
        n_before = meta["condition"].value_counts()
        ok = meta["n_cells"] >= MIN_CELLS
        counts, meta = counts.loc[ok], meta.loc[ok]
        counts.to_parquet(outdir / f"counts_{gname}.parquet")
        meta.to_csv(outdir / f"meta_{gname}.csv")
        print(f"\n=== {gname}: donors kept (>= {MIN_CELLS} cells) ===")
        print(pd.DataFrame({"before": n_before, "kept": meta["condition"].value_counts()}).to_string(), flush=True)

        for test, ref in ([WITHIN_CD] if gname in WITHIN_CD_ONLY else [PRIMARY, WITHIN_CD]):
            tag = f"{gname}__{test}_vs_{ref}"
            t1 = time.time()
            primary = (test, ref) == PRIMARY
            res, n_per = run_deseq(counts, meta, DESIGN, ref, test, shrink=primary)
            if res is None:
                print(f"  {tag}: skipped (too few donors: {n_per.to_dict()})", flush=True)
                continue
            if primary:
                for coh in ["Discovery", "Replication"]:
                    cm = meta["cohort"] == coh
                    r2, _ = run_deseq(counts.loc[cm], meta.loc[cm], DESIGN, ref, test, shrink=False)
                    if r2 is not None:
                        res[f"log2FC_{coh}"] = r2["log2FoldChange"].reindex(res.index)
                        res[f"pvalue_{coh}"] = r2["pvalue"].reindex(res.index)
                if {"log2FC_Discovery", "log2FC_Replication"} <= set(res.columns):
                    # Each cohort must independently show the effect (nominal p), same direction.
                    s = np.sign(res["log2FoldChange"])
                    res["replicates"] = (
                        (np.sign(res["log2FC_Discovery"]) == s)
                        & (np.sign(res["log2FC_Replication"]) == s)
                        & (res["pvalue_Discovery"] < REP_P)
                        & (res["pvalue_Replication"] < REP_P)
                    )
            res = annotate(res, gname, n_per, ref, test, ambient)
            res.to_csv(outdir / f"de_{tag}.csv")
            de_tables[tag] = res
            sig = res["padj"] < PADJ
            up = sig & (res.log2FoldChange > 0)
            summary_rows.append({
                "analysis": tag,
                "n_ref": int(n_per.get(ref, 0)), "n_test": int(n_per.get(test, 0)),
                "genes_tested": len(res),
                "sig_up": int(up.sum()),
                "sig_down": int((sig & (res.log2FoldChange < 0)).sum()),
                "sig_up_padj0.1": int(((res["padj"] < 0.1) & (res.log2FoldChange > 0)).sum()),
                "sig_up_replicating": int((up & res["replicates"]).sum()) if "replicates" in res else pd.NA,
                "seconds": round(time.time() - t1),
            })
            print(f"  {tag}: {summary_rows[-1]}", flush=True)
            pd.DataFrame(summary_rows).to_csv(outdir / f"summary{suffix}.csv", index=False)

    if args.groups:
        return

    # Baseline: significantly up in inflamed vs healthy, replicating, not excluded,
    # scored by best standardised effect across groups.
    cands = {}
    for tag, res in de_tables.items():
        if "CD_inflamed_vs_Healthy" not in tag:
            continue
        r = res[(res.padj < PADJ) & (res.log2FoldChange > 0) & (res.exclude_reason == "") & ~res.ambient_suspect]
        if "replicates" in r:
            r = r[r.replicates]
        cands[tag.split("__")[0]] = r[["std_effect", "stat", "log2FC_shrunk", "padj", "stress_gene"]]

    # Pooled macrophages mix in the resident -> monocyte-derived composition shift:
    # keep a pooled hit only if it is also a hit in a macrophage subtype.
    subtype_hits = set().union(*(set(r.index) for g, r in cands.items()
                                 if g.startswith("Macrophages_") and g != "Macrophages_all"))
    if "Macrophages_all" in cands:
        pooled = cands["Macrophages_all"]
        cands["Macrophages_all"] = pooled[pooled.index.isin(subtype_hits)]
        print(f"\nMacrophages_all: kept {len(cands['Macrophages_all'])} of {len(pooled)} "
              "pooled hits that are also hits in a macrophage subtype")

    allc = pd.concat([r.assign(group=g) for g, r in cands.items()]).reset_index(names="gene")
    best = allc.sort_values("std_effect", ascending=False).drop_duplicates("gene")
    best = best.head(100).reset_index(drop=True)
    best.insert(0, "rank", np.arange(1, len(best) + 1))
    best.to_csv(outdir / "baseline_top100_detail.csv", index=False)
    best[["rank", "gene"]].to_csv(outdir / "baseline_top100.csv", index=False)
    print("\n=== Baseline top 30 ===")
    print(best.head(30).to_string(index=False))
    print(f"\nWrote results to {outdir}/ in {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
