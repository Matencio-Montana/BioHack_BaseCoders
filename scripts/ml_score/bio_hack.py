"""
IBD target ranking pipeline (Imperial BioHack x Helical).

Steps
  1. Stream the 300k-cell atlas once and build:
       - donor-level pseudobulk counts for focus groups (fibroblast / macrophage / monocyte)
       - per-label mean CPM across ALL cell types (for specificity)
       - a small, balanced subset of focus cells for the foundation model (Helical MCP)
  2. Pseudobulk DE (Welch t-test on donor log-CPM):
       CD_inflamed vs Healthy, CD_inflamed vs CD_uninflamed, per focus group
  3. Score genes: DE + focus-cell specificity + genetics/clinical priors + tractability
     (+ foundation-model in-silico perturbation scores if fm_scores.csv exists)
  4. Exclude junk genes (ribosomal, mito, Ig, lncRNA, housekeeping, stress), write top 100.

Run:  helical-env/bin/python bio_hack.py
Outputs go to ./biohack_out/
"""
import os
import re
import numpy as np
import pandas as pd
import anndata as ad
from scipy import sparse, stats

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
# paths: repo-relative by default; override with BIOHACK_ATLAS / BIOHACK_OUT / BIOHACK_PRIOR
ATLAS = os.environ.get("BIOHACK_ATLAS", os.path.join(REPO, "IBDverse_TI_atlas_300k_cells.h5ad"))
OUT = os.environ.get("BIOHACK_OUT", os.path.join(REPO, "results", "ml_score"))
FM_SCORES = os.path.join(OUT, "fm_scores.csv")  # optional: columns gene, fm_score
OT_SCORES = os.path.join(OUT, "ot_scores.csv")  # Open Targets evidence (fetch_opentargets.py)
USE_FM = os.environ.get("USE_FM", "0") == "1"   # include knockout scores only when switched on
TAG = os.environ.get("TAG", "")                 # output suffix, e.g. TAG=v3 -> submission_top100_v3.csv
os.makedirs(OUT, exist_ok=True)

MIN_CELLS_PER_PSEUDOBULK = 20
FM_CELLS_PER_LABEL_COND = 300
CHUNK = 20000
rng = np.random.default_rng(0)


def focus_group(label: str):
    if label == "Fibroblasts":
        return "fibroblast"
    if label.startswith("Macrophages"):
        return "macrophage"
    if label.startswith("Monocytes"):
        return "monocyte"
    return None


# --------------------------------------------------------------------------
# 1. Stream atlas
# --------------------------------------------------------------------------
def build_aggregates():
    pb_path = os.path.join(OUT, "pseudobulk.pkl")
    if os.path.exists(pb_path):
        print("Loading cached aggregates")
        return pd.read_pickle(pb_path)

    a = ad.read_h5ad(ATLAS, backed="r")
    obs = a.obs[["individual_id", "condition", "label"]].copy()
    for c in obs:
        obs[c] = obs[c].astype(str)
    obs["group"] = obs.label.map(focus_group)
    genes = a.var_names.to_numpy()
    n = a.n_obs

    # pseudobulk keys (focus cells only)
    foc = obs.group.notna().to_numpy()
    pb_key = (obs.group + "|" + obs.condition + "|" + obs.individual_id).where(foc)
    pb_cats = pd.Index(sorted(pb_key.dropna().unique()))
    pb_code = pb_cats.get_indexer(pb_key.fillna("__none__"))  # -1 for non-focus

    lab_cats = pd.Index(sorted(obs.label.unique()))
    lab_code = lab_cats.get_indexer(obs.label)

    pb_sum = np.zeros((len(pb_cats), len(genes)), dtype=np.float64)
    lab_cpm_sum = np.zeros((len(lab_cats), len(genes)), dtype=np.float64)

    for start in range(0, n, CHUNK):
        stop = min(start + CHUNK, n)
        X = a.X[start:stop]
        X = sparse.csr_matrix(X, dtype=np.float32)
        # per-label CPM (cell-normalised) sums
        lib = np.asarray(X.sum(1)).ravel()
        lib[lib == 0] = 1
        Xn = sparse.diags(1e6 / lib) @ X
        lc = lab_code[start:stop]
        ind = sparse.csr_matrix((np.ones(len(lc)), (lc, np.arange(len(lc)))),
                                shape=(len(lab_cats), len(lc)))
        lab_cpm_sum += (ind @ Xn).toarray()
        # pseudobulk raw counts
        pc = pb_code[start:stop]
        keep = pc >= 0
        if keep.any():
            idx = np.where(keep)[0]
            ind = sparse.csr_matrix((np.ones(len(idx)), (pc[idx], idx)),
                                    shape=(len(pb_cats), len(pc)))
            pb_sum += (ind @ X).toarray()
        print(f"  streamed {stop}/{n} cells", flush=True)

    pb_ncells = pd.Series(pb_code[pb_code >= 0]).value_counts().reindex(range(len(pb_cats)), fill_value=0).to_numpy()
    lab_n = np.bincount(lab_code, minlength=len(lab_cats))
    lab_mean_cpm = pd.DataFrame(lab_cpm_sum / lab_n[:, None], index=lab_cats, columns=genes)

    meta = pd.Series(pb_cats).str.split("|", expand=True)
    meta.columns = ["group", "condition", "donor"]
    meta["n_cells"] = pb_ncells
    pb = pd.DataFrame(pb_sum, index=pb_cats, columns=genes)

    # balanced subset for foundation model
    sel = []
    sub = obs[foc].copy()
    sub["i"] = np.where(foc)[0]
    for _, g in sub.groupby(["label", "condition"]):
        k = min(len(g), FM_CELLS_PER_LABEL_COND)
        sel.extend(rng.choice(g.i.to_numpy(), k, replace=False))
    sel = np.sort(np.array(sel))
    fm = a[sel].to_memory()
    fm.var["ensembl_id"] = fm.var["gene_ids"]
    fm.write_h5ad(os.path.join(OUT, "focus_subset_for_fm.h5ad"))
    print(f"Wrote FM subset: {fm.n_obs} cells")

    res = {"pb": pb, "meta": meta, "lab_mean_cpm": lab_mean_cpm,
           "ensembl": pd.Series(a.var["gene_ids"].to_numpy(), index=genes)}
    pd.to_pickle(res, pb_path)
    return res


# --------------------------------------------------------------------------
# 2. Pseudobulk DE
# --------------------------------------------------------------------------
def pseudobulk_de(pb, meta):
    ok = meta.n_cells.to_numpy() >= MIN_CELLS_PER_PSEUDOBULK
    pb, meta = pb[ok], meta[ok].reset_index(drop=True)
    lib = pb.sum(axis=1).to_numpy()
    logcpm = np.log2(pb.to_numpy() / lib[:, None] * 1e6 + 1)
    out = []
    for grp in ["fibroblast", "macrophage", "monocyte"]:
        for case, ctrl in [("CD_inflamed", "Healthy"), ("CD_inflamed", "CD_uninflamed")]:
            a_ = (meta.group == grp) & (meta.condition == case)
            b_ = (meta.group == grp) & (meta.condition == ctrl)
            A, B = logcpm[a_.to_numpy()], logcpm[b_.to_numpy()]
            if len(A) < 3 or len(B) < 3:
                continue
            expressed = ((A > 1).mean(0) >= 0.25) | ((B > 1).mean(0) >= 0.25)
            t, p = stats.ttest_ind(A, B, equal_var=False)
            t, p = np.nan_to_num(t), np.nan_to_num(p, nan=1.0)
            p[~expressed] = 1.0
            t[~expressed] = 0.0
            fdr = stats.false_discovery_control(p)
            df = pd.DataFrame({"gene": pb.columns, "group": grp, "contrast": f"{case}_vs_{ctrl}",
                               "lfc": A.mean(0) - B.mean(0), "t": t, "p": p, "fdr": fdr,
                               "mean_logcpm_case": A.mean(0), "n_case": len(A), "n_ctrl": len(B)})
            out.append(df[expressed])
            print(f"  DE {grp} {case} vs {ctrl}: {len(A)} vs {len(B)} donors, "
                  f"{(fdr[expressed] < 0.05).sum()} genes FDR<0.05")
    return pd.concat(out, ignore_index=True)


# --------------------------------------------------------------------------
# 3. Priors and exclusions
# --------------------------------------------------------------------------
# Curated from memory of IBD GWAS (Jostins 2012, Liu 2015, de Lange 2017) -- VERIFY / extend
# with Open Targets or GWAS Catalog if you have time.
GWAS = set("""
NOD2 IL23R ATG16L1 IRGM LRRK2 PTPN22 PTPN2 IL12B JAK2 TYK2 STAT3 STAT4 CARD9 IL10 IL10RA IL10RB
IL27 IL18R1 IL18RAP IL1R1 IL1R2 IL2RA IL2 IL21 IL7R CCR6 TNFSF15 TNFSF8 TNFRSF6B TNFRSF14
TNFAIP3 NFKB1 REL RIPK2 SMAD3 SMAD7 PTGER4 ITGA4 ITGAL MST1 HNF4A CDH1 LAMB1 ECM1 GPR35
ORMDL3 GSDMB FUT2 SLC22A4 SLC22A5 IRF5 IRF8 IRF1 IKZF1 IKZF3 PRDM1 CD6 CD40 CD226 ICOSLG
TAGAP NKX2-3 ZNF365 ERAP2 FCGR2A FCGR2B SP110 SP140 INAVA BACH2 IFNGR2 IFNG IL26 CREM
ZMIZ1 MAP3K8 CPEB4 SBNO2 RNF186 OTUD3 ADCY7 CCL2 CCL20 PLCG2 CYLD TNFSF11 OSMR LACC1 CARD11
NOS2 MUC1 DOK3 IL6ST CXCR2 CXCL5 TNF LTA C3 CD14 TLR4 TLR5 CEBPB SOCS1 NFKBIZ
""".split())

# Approved / clinical-stage IBD target genes (curated from memory -- verify)
CLINICAL = set("""
TNF IL12B IL23A ITGA4 ITGB7 MADCAM1 JAK1 JAK2 JAK3 TYK2 S1PR1 S1PR5 TNFSF15 TNFRSF25 IL6 IL6ST
OSM OSMR IL1RL2 IL36G PDE4B RIPK1 RIPK2 CCR9 CXCL10 SMAD7 TLR9 LANCL2 ITGAE TREM1 IL1B IL1R1
CD40 IL22 NLRP3 MMP9 IL18 GPR35 PPARG CSF1R IL7R ITGAL CD274 IL10
""".split())

# Example: avoid genes whose blockade failed/worsened IBD? IL17A/IL17RA blockade worsened CD.
AVOID_EXTRA = set("IL17A IL17RA".split())

HOUSEKEEPING = set("""
ACTB ACTG1 GAPDH B2M TMSB4X TMSB10 EEF1A1 EEF2 FTL FTH1 TPT1 MALAT1 NEAT1 XIST UBC UBB PPIA
TUBA1B TUBB MYL6 HSP90AA1 HSP90AB1 HSPA1A HSPA1B HSPA8 DNAJB1 FOS FOSB JUN JUNB JUND EGR1 IER2
IER3 ZFP36 DUSP1 ATF3 KLF2 KLF6 NFKBIA RPS4Y1 DDX3Y UTY EIF1AY KDM5D
""".split())
JUNK_RE = re.compile(r"^(RPL|RPS|MRPL|MRPS|MT-|HB[ABDEGMQZ]|IG[HKL][VJCDG]|IGH[MADGE]|IGLL|"
                     r"H1-|H2A|H2B|H3-|H4C|HIST|LINC|SNHG|MIR|SNOR|ENSG|LOC|TR[ABGD][VJC])|"
                     r"(-AS\d|-DT|-IT\d|\.\d+)$")

TRACTABLE_RE = re.compile(r"^(IL\d|IL1R|IL\d+R|TNF|CCR|CXCR|CCL|CXCL|CX3C|ITG|JAK|TYK|MAP\dK|"
                          r"MAPK|PIK3|PRKC|RIPK|IRAK|BTK|SYK|PDE\d|S1PR|GPR|P2R|PTGER|PTGS|"
                          r"MMP|ADAM|TLR|NLRP|CASP|CSF\dR|CSF\d|OSM|LIF|FGFR|PDGFR|KIT|EGFR|"
                          r"TGFB|BMP|ACVR|NOTCH|WNT|FZD|LRP|CD\d|SIGLEC|CLEC|TREM|FCGR|C3|C5|"
                          r"CHI3L|FAP|PDPN|SPP1|THBS|POSTN|LOX|SERPIN|CTS|IDO|ARG|NOS|HDAC|BRD|"
                          r"STAT|SOCS|ADORA|HTR|ADR|CHRM|SLC\d|KCN|SCN|TRP|AHR|NR\dC|PPAR|RAR|"
                          r"FFAR|HCAR|LPAR|EDNR|AGTR|CNR|VEGF|ANGPT|TEK|SELE|SELP|VCAM|ICAM|MADCAM)")


def pct_rank(s):
    return s.rank(pct=True).fillna(0)


# --------------------------------------------------------------------------
# 4. Score and rank
# --------------------------------------------------------------------------
def score(de, lab_mean_cpm, ensembl):
    up = de.assign(up_t=de.t.clip(lower=0))
    # main signal: inflamed vs healthy; supportive: inflamed vs uninflamed
    # rank WITHIN each cell group so macrophages (more donors -> bigger t) don't swamp fibroblasts;
    # monocytes down-weighted (only 5 healthy donors)
    gw = {"fibroblast": 1.0, "macrophage": 1.0, "monocyte": 0.7}

    def per_group_rank(contrast):
        m = up[up.contrast == contrast].pivot_table(index="gene", columns="group", values="up_t")
        m = m.where(m > 0).rank(pct=True) * 10  # 0-10 scale; keeps de > 2 evidence threshold meaningful
        return m.fillna(0) * pd.Series(gw).reindex(m.columns)

    ivh = per_group_rank("CD_inflamed_vs_Healthy")
    ivu = per_group_rank("CD_inflamed_vs_CD_uninflamed")
    genes = ivh.index.union(ivu.index)
    df = pd.DataFrame(index=genes)
    df["de_ivh"] = ivh.reindex(genes).max(axis=1).fillna(0)
    df["de_ivu"] = ivu.reindex(genes).max(axis=1).fillna(0)
    df["best_group"] = ivh.reindex(genes).fillna(0).idxmax(1)
    best = up[up.contrast == "CD_inflamed_vs_Healthy"].sort_values("t").drop_duplicates("gene", keep="last").set_index("gene")
    df["lfc_best"] = best.lfc.reindex(genes)
    df["fdr_best"] = best.fdr.reindex(genes)

    # specificity: share of expression in focus labels (mean over labels)
    focus_labels = [l for l in lab_mean_cpm.index if focus_group(l)]
    cpm = lab_mean_cpm[genes.intersection(lab_mean_cpm.columns)]
    df["spec"] = (cpm.loc[focus_labels].max(axis=0) / (cpm.mean(axis=0) + 1e-9)).reindex(genes).fillna(0)

    use_ot = os.path.exists(OT_SCORES)
    if use_ot:
        # Open Targets evidence (Crohn's disease + IBD, best of the two), continuous 0-1
        ot = pd.read_csv(OT_SCORES).drop_duplicates("gene").set_index("gene")
        ot = ot.reindex(genes).fillna(0)
        # union with the curated lists (which add recent trials OT lacks, e.g. TL1A, OSM)
        cur_g = pd.Series(df.index.isin(GWAS) * 0.8, index=df.index)
        cur_c = pd.Series(df.index.isin(CLINICAL) * 0.9, index=df.index)
        df["gwas"] = pd.concat([ot["genetic_association"], ot["genetic_literature"], cur_g], axis=1).max(axis=1)
        df["clinical"] = pd.concat([ot["clinical"], cur_c], axis=1).max(axis=1)
        df["experimental"] = ot["animal_model"]
        df["literature"] = ot["literature"]
        print("Using Open Targets evidence (genetic / clinical / animal model / literature)")
    else:
        df["gwas"] = df.index.isin(GWAS).astype(float)
        df["clinical"] = df.index.isin(CLINICAL).astype(float)
        print("Open Targets file not found -- using curated GWAS / clinical lists")
    df["tractable"] = [1.0 if TRACTABLE_RE.match(g) else 0.0 for g in df.index]

    if USE_FM and os.path.exists(FM_SCORES):
        fm = pd.read_csv(FM_SCORES).set_index("gene")["fm_score"]
        df["fm"] = fm.reindex(genes).rank(pct=True)  # keep NaN for genes not in the screen
        print(f"Using foundation-model scores for {fm.index.isin(genes).sum()} genes")
    else:
        df["fm"] = np.nan
        print("Foundation-model component OFF (set USE_FM=1 to include fm_scores.csv)")

    if use_ot:
        w = {"de_ivh": 0.25, "de_ivu": 0.08, "spec": 0.07, "gwas": 0.17, "clinical": 0.17,
             "experimental": 0.06, "literature": 0.05, "tractable": 0.05, "fm": 0.10}
    else:
        w = {"de_ivh": 0.30, "de_ivu": 0.10, "spec": 0.10, "gwas": 0.15, "clinical": 0.15,
             "tractable": 0.05, "fm": 0.15}
    # Safety rule: the model may BOOST a gene but not demote one with strong human evidence
    # (genetic or clinical >= 0.5) -- for those, a below-median model score is treated as "untested".
    strong = (df.gwas >= 0.5) | (df.clinical >= 0.5)
    fm_comp = df.fm.where(~(strong & (df.fm < 0.5)))
    comps = {"de_ivh": pct_rank(df.de_ivh.where(df.de_ivh > 0)),
             "de_ivu": pct_rank(df.de_ivu.where(df.de_ivu > 0)),
             "spec": pct_rank(df.spec), "gwas": df.gwas, "clinical": df.clinical,
             "experimental": df.get("experimental"), "literature": df.get("literature"),
             "tractable": df.tractable, "fm": fm_comp}
    if df.fm.isna().all():
        w.pop("fm")
    # Genes NOT in the knockout screen have no FM score: score them on the other components only
    # (per-gene weight renormalisation) instead of treating "untested" as 0.
    num = sum(comps[k].fillna(0) * v for k, v in w.items())
    if "fm" in w:
        den = sum(w.values()) - fm_comp.isna() * w["fm"]
    else:
        den = sum(w.values())
    df["score"] = num / den

    junk = [bool(JUNK_RE.search(g)) or g in HOUSEKEEPING or g in AVOID_EXTRA for g in df.index]
    df["excluded"] = junk
    # require some disease evidence: DE in data OR genetic/clinical support
    sig = de[(de.contrast == "CD_inflamed_vs_Healthy") & (de.fdr < 0.05) & (de.lfc > 0.5)].gene
    df.to_csv(os.path.join(OUT, "all_components.csv"))  # unfiltered, for eval_method.py
    thr = 0.3 if use_ot else 0.0   # OT scores are continuous: require moderate support
    df["has_evidence"] = df.index.isin(sig) | (df.gwas > thr) | (df.clinical > thr)
    ranked = df[~df.excluded & df.has_evidence].sort_values("score", ascending=False)
    ranked["ensembl_id"] = ensembl.reindex(ranked.index).to_numpy()
    return ranked


def main():
    agg = build_aggregates()
    de = pseudobulk_de(agg["pb"], agg["meta"])
    de.to_csv(os.path.join(OUT, "pseudobulk_de.csv"), index=False)
    ranked = score(de, agg["lab_mean_cpm"], agg["ensembl"])
    sfx = f"_{TAG}" if TAG else ""
    ranked.to_csv(os.path.join(OUT, f"all_scores{sfx}.csv"))
    top = ranked.head(100).reset_index().rename(columns={"index": "gene"})
    top.insert(0, "rank", range(1, len(top) + 1))
    top[["rank", "gene"]].to_csv(os.path.join(OUT, f"submission_top100{sfx}.csv"), index=False)
    print(top[["rank", "gene", "best_group", "lfc_best", "fdr_best", "gwas", "clinical", "score"]].head(40).to_string())
    print(f"\nWrote {OUT}/submission_top100{sfx}.csv")


if __name__ == "__main__":
    main()
