"""Pseudobulk differential-expression baseline for fibroblasts and macrophages.

Steps:
  1. Load only the focus cells from the atlas (backed mode, so the full matrix never sits in RAM).
  2. Sum raw counts per donor x cell group  -> one "bulk" sample per donor.
  3. Drop donor samples with too few cells to give a stable profile.
  4. Run DESeq2 (PyDESeq2) with design ~ sex + age + cohort + condition.
     Contrasts: CD_inflamed vs Healthy (primary), CD_uninflamed vs Healthy (secondary).
  5. Re-run the primary contrast in the Discovery and Replication cohorts separately,
     to check that each gene's direction replicates.
  6. Flag genes that should never be targets (mito, ribo, immunoglobulin, ...), and
     separately flag dissociation-stress genes (kept, but marked in `stress_gene`).
  7. Write per-group DE tables and a baseline top-100 ranking. Pooled-macrophage hits
     count only if they are also hits in at least one macrophage subtype.

Usage:
  python scripts/pseudobulk_de.py IBDverse_TI_atlas_300k_cells.h5ad [--outdir results/pseudobulk]
"""
import argparse
import re
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from pydeseq2.ds import DeseqStats

# ---------------------------------------------------------------- settings
# Cell groups to analyse. Each one is a separate DE analysis, because a
# fibroblast target and a macrophage target are different questions.
MACRO_LABELS = [
    "Macrophages CD163-lo",
    "Macrophages CD163-hi",
    "Macrophages ITGA4+",
    "Macrophages CCL3/4+ CXCL9/10+",
]
GROUPS = {"Fibroblasts": ["Fibroblasts"], "Macrophages_all": MACRO_LABELS}
GROUPS.update({re.sub(r"[^A-Za-z0-9]+", "_", lab).strip("_"): [lab] for lab in MACRO_LABELS})

MIN_CELLS = 10          # min cells for a donor's pseudobulk sample to be kept
MIN_DONORS_PER_COND = 8  # skip a contrast if either side has fewer donors than this
# Gene pre-filter: keep a gene if it has >= MIN_COUNT reads in >= MIN_SAMPLES donor samples.
# Deliberately lenient: inflammation genes are often expressed only in a subset of
# inflamed donors, and a strict filter (e.g. >=10 reads in every sample of the smaller
# group) removed known IBD genes such as MMP3, TWIST1, OSM. DESeq2's own independent
# filtering (on mean expression) already handles low-count genes when computing padj.
MIN_COUNT = 3
MIN_SAMPLES = 10
PADJ = 0.05
REP_P = 0.05             # replication: nominal p < REP_P and same direction in BOTH cohorts
DESIGN = "~ sex + age + cohort + condition"
CONTRASTS = [("CD_inflamed", "Healthy"), ("CD_uninflamed", "Healthy")]

# Genes that are never sensible drug targets, or that are technical/contamination signal.
EXCLUDE_PATTERNS = {
    "mitochondrial": r"^MT-",
    "ribosomal": r"^(RPL|RPS|MRPL|MRPS)\d|^RPLP\d$",
    # V/D/J/C segments (IGKC, IGLC2, ...), heavy-chain constant genes (IGHG1, IGHA1,
    # IGHM, IGHGP, ...) and JCHAIN: plasma-cell transcripts leaking in as ambient RNA.
    "immunoglobulin": r"^(IG[HKL][VDJC]|IGH[AGMDE]P?\d*$|JCHAIN$)",
    "haemoglobin": r"^HB[ABDEGMQZ]\d?$",
    "unannotated": r"^(A[CLP]\d{6}\.\d+|LINC\d+|.*-AS\d)$",
    # Epithelial genes that leak into immune/stromal droplets as ambient RNA in gut tissue
    "epithelial_ambient": r"^(DEFA5|DEFA6|REG[134][AB]?|PLA2G2A|OLFM4|FABP[126]|APOA[14]|RBP2)$",
}


# Immediate-early / dissociation-stress genes. Induced by tissue handling and enzymatic
# digestion, so a shift between conditions can be technical (inflamed biopsies may be
# handled differently). Some are also genuine inflammatory signalling genes (SOCS3 is a
# STAT3 target), so they are FLAGGED, not excluded: keep them, but don't lead with them.
STRESS_GENES = re.compile(
    r"^(FOS|FOSB|FOSL[12]|JUN|JUNB|JUND|ATF3|EGR[123]|IER[235]|DUSP1|ZFP36|ZFP36L[12]|"
    r"KLF[246]|NR4A[123]|SOCS3|PPP1R15A|HSPA1[AB]|HSPA6|HSPA8|HSPH1|HSP90AA1|DNAJB1|"
    r"CYR61|CCN1|BTG2|GADD45[BG]|MCL1|RHOB|CEBPD|SRF)$"
)


def flag_genes(genes: pd.Index) -> pd.Series:
    reason = pd.Series("", index=genes)
    for name, pat in EXCLUDE_PATTERNS.items():
        hit = genes.str.match(pat) & (reason == "")
        reason[hit] = name
    return reason


# ---------------------------------------------------------------- pseudobulk
def build_pseudobulk(h5ad: str):
    adata = ad.read_h5ad(h5ad, backed="r")
    obs = adata.obs
    focus = obs["label"].isin(sum(GROUPS.values(), []))
    idx = np.flatnonzero(focus.to_numpy())
    print(f"Loading {len(idx):,} focus cells into memory ...")
    sub = adata[idx].to_memory()
    X = sub.X.tocsr() if sp.issparse(sub.X) else sp.csr_matrix(sub.X)
    sobs = sub.obs

    donor_meta = (
        obs.drop_duplicates("individual_id")
        .set_index("individual_id")[["condition", "sex", "age_binned_10", "cohort"]]
        .rename(columns={"age_binned_10": "age"})
    )
    for c in ["condition", "sex", "cohort"]:
        donor_meta[c] = donor_meta[c].astype(str)
    # Age bins are 20..70; centre and scale so the GLM fit is well conditioned
    # (PyDESeq2 warns when a continuous covariate has mean or SD > 5).
    age = donor_meta["age"].astype(float)
    donor_meta["age"] = (age - age.mean()) / age.std()

    out = {}
    for gname, labels in GROUPS.items():
        m = sobs["label"].isin(labels).to_numpy()
        donors = sobs.loc[m, "individual_id"].astype(str).to_numpy()
        uniq, inv = np.unique(donors, return_inverse=True)
        # Indicator matrix (donors x cells) @ counts (cells x genes) = summed counts per donor
        ind = sp.csr_matrix((np.ones(len(inv)), (inv, np.arange(len(inv)))), shape=(len(uniq), len(inv)))
        counts = (ind @ X[m]).toarray().round().astype(np.int64)
        meta = donor_meta.loc[uniq].copy()
        meta["n_cells"] = np.bincount(inv)
        out[gname] = (pd.DataFrame(counts, index=uniq, columns=sub.var_names), meta)
    return out


# ---------------------------------------------------------------- DE
def run_deseq(counts, meta, design, ref_level, test_level, n_cpus=8):
    keep = meta["condition"].isin([ref_level, test_level])
    counts, meta = counts.loc[keep], meta.loc[keep].copy()
    n_per = meta["condition"].value_counts()
    if (n_per.reindex([ref_level, test_level]).fillna(0) < MIN_DONORS_PER_COND).any():
        return None, n_per
    gkeep = (counts >= MIN_COUNT).sum(axis=0) >= MIN_SAMPLES
    counts = counts.loc[:, gkeep]

    # Put the reference level first so DESeq2's log2FC = test vs ref
    meta["condition"] = pd.Categorical(meta["condition"], categories=[ref_level, test_level])
    if meta["cohort"].nunique() < 2:
        design = design.replace("+ cohort ", "")

    dds = DeseqDataSet(
        counts=counts,
        metadata=meta,
        design=design,
        refit_cooks=True,
        inference=DefaultInference(n_cpus=n_cpus),
        quiet=True,
    )
    dds.deseq2()
    ds = DeseqStats(dds, contrast=["condition", test_level, ref_level],
                    inference=DefaultInference(n_cpus=n_cpus), quiet=True)
    ds.summary()
    res = ds.results_df.copy()
    # Shrunken LFC: stabilises fold changes for low-count genes (better for ranking)
    coeff = [c for c in dds.obsm["design_matrix"].columns if c.startswith("condition")][0]
    ds.lfc_shrink(coeff=coeff)
    res["log2FC_shrunk"] = ds.results_df["log2FoldChange"]
    return res, n_per


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("h5ad")
    ap.add_argument("--outdir", default="results/pseudobulk")
    args = ap.parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    pb = build_pseudobulk(args.h5ad)

    summary_rows, de_tables = [], {}
    for gname, (counts, meta) in pb.items():
        n_before = meta["condition"].value_counts()
        ok = meta["n_cells"] >= MIN_CELLS
        counts, meta = counts.loc[ok], meta.loc[ok]
        counts.to_parquet(outdir / f"counts_{gname}.parquet")
        meta.to_csv(outdir / f"meta_{gname}.csv")
        print(f"\n=== {gname}: donors kept (>= {MIN_CELLS} cells) ===")
        print(pd.DataFrame({"before": n_before, "kept": meta["condition"].value_counts()}).to_string())

        for test, ref in CONTRASTS:
            tag = f"{gname}__{test}_vs_{ref}"
            res, n_per = run_deseq(counts, meta, DESIGN, ref, test)
            if res is None:
                print(f"  {tag}: skipped (too few donors: {n_per.to_dict()})")
                continue
            # Replication check for the primary contrast only
            if test == "CD_inflamed":
                for coh in ["Discovery", "Replication"]:
                    cm = meta["cohort"] == coh
                    r2, _ = run_deseq(counts.loc[cm], meta.loc[cm], DESIGN, ref, test)
                    if r2 is not None:
                        res[f"log2FC_{coh}"] = r2["log2FoldChange"].reindex(res.index)
                        res[f"pvalue_{coh}"] = r2["pvalue"].reindex(res.index)
                if {"log2FC_Discovery", "log2FC_Replication"} <= set(res.columns):
                    # Each cohort must independently show the effect (nominal p) in the
                    # same direction as the full analysis -- not just the same sign.
                    s = np.sign(res["log2FoldChange"])
                    res["replicates"] = (
                        (np.sign(res["log2FC_Discovery"]) == s)
                        & (np.sign(res["log2FC_Replication"]) == s)
                        & (res["pvalue_Discovery"] < REP_P)
                        & (res["pvalue_Replication"] < REP_P)
                    )
            # Standardised effect: the Wald stat grows with sqrt(sample size), so it
            # favours big groups. Dividing by sqrt(n_eff) makes groups comparable.
            n_eff = 1.0 / (1.0 / n_per[ref] + 1.0 / n_per[test])
            res["std_effect"] = res["stat"] / np.sqrt(n_eff)
            res["exclude_reason"] = flag_genes(res.index)
            res["stress_gene"] = res.index.str.match(STRESS_GENES)
            res = res.sort_values("stat", ascending=False)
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
                # Replication is only run for the primary contrast; NA elsewhere.
                "sig_up_replicating": int((up & res["replicates"]).sum()) if "replicates" in res else pd.NA,
            })
            print(f"  {tag}: {summary_rows[-1]}")

    summary = pd.DataFrame(summary_rows)
    summary.to_csv(outdir / "summary.csv", index=False)

    # ------------------------------------------------ baseline top-100
    # Candidate = significantly UP in inflamed vs healthy (something to inhibit),
    # direction replicates in both cohorts, not on the exclusion list.
    # Score per gene = best standardised effect across cell groups (sample-size neutral).
    cands = {}
    for tag, res in de_tables.items():
        if "CD_inflamed_vs_Healthy" not in tag:
            continue
        r = res[(res.padj < PADJ) & (res.log2FoldChange > 0) & (res.exclude_reason == "")]
        if "replicates" in r:
            r = r[r.replicates]
        cands[tag.split("__")[0]] = r[["std_effect", "stat", "log2FC_shrunk", "padj", "stress_gene"]]

    # Macrophages_all pools subtypes, so part of its signal is the inflamed tissue's shift
    # from resident to monocyte-derived macrophages (composition), not a within-cell change.
    # Keep a pooled hit only if it is also a replicating up-hit in at least one subtype.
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
    print(f"\nWrote results to {outdir}/")


if __name__ == "__main__":
    main()
