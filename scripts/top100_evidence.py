"""Per-gene evidence table for the combined IBD top 100 (input for the rationale).

Uses only pipeline data, with no new literature lookups:
  - Open Targets / Amass prior components and best clinical drug (results/combined/prior_ibd/)
  - Amass IBD trial NCT IDs for that drug (results/prior_evidence/v2/amass_link_audit.csv)
  - pseudobulk DESeq2 results (results/pseudobulk/de_gene_summary.csv)
  - ranks in the other input lists (results/combined/combined_all.csv)
Themes are a manual grouping (THEMES below).

Output: results/combined/top100_evidence.csv
"""
import argparse
from pathlib import Path

import pandas as pd

RES = Path(__file__).resolve().parents[1] / "results"
OUT = RES / "combined"

THEMES = {
    "JAK-STAT and cytokine-receptor signalling": [
        "IL6", "IL6ST", "STAT4", "CEBPB", "SBNO2", 
        "JAK1", "JAK2", "JAK3", "TYK2", "STAT1", "STAT3", "SOCS1", "IRF1", "IFNGR2", "IL2RA", "IL7R",
        "IL21", "IL27", "CSF2RB", "CSF2RA", "PTPN2", "PTPN22", "OSMR"],
    "IL-12/IL-23 axis and T-cell differentiation": [
        "TAGAP", "RASGRP1", "BANK1", "BCL2L11", 
        "IL12B", "IL23A", "IL12A", "IL23R", "PRDM1", "RUNX3", "BACH2", "CD6", "CD3E", "PTPRC", "IL13", "FOSL2"],
    "TNF superfamily and NF-kB": [
        "CYLD", "BIRC3", "NFKBIZ", "REL", 
        "TNF", "TNFSF15", "TNFSF11", "TNFRSF1A", "NFKB1", "NFKBIA", "TNFAIP3", "RIPK1", "MAP3K8", "LITAF",
        "ADAM17"],
    "Co-stimulation and antigen presentation": [
        "CD28", "CD226", "CD40", "CD80", "CD86", "CD274"],
    "Leukocyte trafficking (integrins, S1P, chemokines)": [
        "CCR5", "CCR1", "ITGAL", "ITGAV", "CXCL10", "CCRL2", 
        "ITGA4", "ITGB7", "ITGB1", "MADCAM1", "ICAM1", "CCR9", "S1PR1", "S1PR4", "S1PR5", "CXCR1", "CXCR2",
        "CXCL1", "CCL2", "CCL11", "CCL20", "ELANE"],
    "Innate microbial sensing, NOD2 and IL-1 family": [
        "LRRK2", "FCGR2B", "LILRB3", "SP140", 
        "NOD2", "RIPK2", "TLR4", "TLR9", "IFIH1", "LACC1", "FCGR2A", "SLC22A4", "IL1B", "IL1R2", "IL18R1",
        "GPR65"],
    "IL-10 and TGF-beta regulation": ["IL10", "IL10RA", "IL10RB", "SMAD7", "SMAD3", "TGFB1"],
    "Tissue remodelling and fibrosis": [
        "INHBA", "MMP9", "PLAU"],
    "Epithelial barrier and mucosal homeostasis": ["MST1", "GPR35", "NKX2-3", "NR5A2", "PTGER4", "FUT2"],
    "Established small-molecule immunomodulator targets": [
        "PDE4A", "PDE4B", "PDE4C", "PDE4D", "ADCY7", "NR3C1", "PPAT", "DHFR", "IMPDH2", "FKBP1A", "NCBP1",
        "PRKCB"],
    "Genetics-led, mechanism unclear": [
        "GALC", "SLC9A8", "SLC39A8", "SLC39A11", "SNX20", "KSR1", "ADO", "HSBP1", "TSPAN14", "CALHM6", "CPEB4", "TMEM163", "HELZ2", "PARK7", "CUL1", "DLD"],
}
GENE_THEME = {g: t for t, gs in THEMES.items() for g in gs}
PHASE_ORDER = {"PHASE4": 7, "PHASE3": 6, "PHASE2/PHASE3": 5, "PHASE2": 4, "PHASE1/PHASE2": 3, "PHASE1": 2,
               "EARLY_PHASE1": 1}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default=str(OUT), help="folder with combined_top100.csv + combined_all.csv")
    d_out = Path(ap.parse_args().dir)
    top = pd.read_csv(d_out / "combined_top100.csv")
    allc = pd.read_csv(d_out / "combined_all.csv", index_col="gene")
    pr = pd.read_csv(OUT / "prior_ibd/prior_targets_ibd.csv", index_col="symbol")
    de = pd.read_csv(RES / "pseudobulk/de_gene_summary.csv", index_col="gene")
    links = pd.read_csv(RES / "prior_evidence/v2/amass_link_audit.csv")
    links = links[links.matched_via != "DROPPED"].copy()
    links["p"] = links.phase.map(PHASE_ORDER).fillna(0)

    rows = []
    for _, r in top.iterrows():
        g = r.gene
        p = pr.loc[g]
        src = str(p.clinical_source) if pd.notna(p.clinical_source) else ""
        parts = src.split(":")
        drug, stage = (parts[1], parts[2]) if len(parts) > 2 else ("", "")
        ncts = links[links.drug.str.upper() == drug.upper()].sort_values("p", ascending=False).trial.drop_duplicates()
        d = de.loc[g] if g in de.index else None
        sig = d is not None and pd.notna(d.best_group) and d.n_groups_sig_up > 0
        grp = d.best_group if sig else ""
        lfc = d[f"log2FC__{grp}"] if sig else None
        padj = d[f"padj__{grp}"] if sig else None
        rep = bool(d[f"replicates__{grp}"]) if sig and pd.notna(d[f"replicates__{grp}"]) else False

        clin, gen = p.c_clinical, p.c_genetics
        if clin >= 0.9:
            strongest = f"clinical: approved IBD drug ({drug})"
        elif clin >= 0.6:
            strongest = f"clinical: {stage.replace('PHASE', 'Phase ')} IBD drug ({drug})"
        elif gen >= 0.7:
            strongest = f"genetic (Open Targets genetics {gen:.2f})"
        elif sig and rep:
            strongest = f"DE: up in inflamed {grp} (log2FC {lfc:.2f}, padj {padj:.1e}, replicated)"
        elif clin > 0:
            strongest = f"clinical: {stage.replace('PHASE', 'Phase ')} IBD drug ({drug})"
        else:
            strongest = f"genetic (Open Targets genetics {gen:.2f})" if gen > 0 else "literature/animal only"

        bits = []
        if clin > 0:
            bits.append(f"{drug.title()} ({stage.replace('APPROVAL', 'approved').replace('PHASE', 'Ph')})")
        if gen >= 0.5:
            bits.append(f"IBD genetics {gen:.2f}")
        if sig:
            bits.append(f"up in inflamed {grp.replace('_', ' ')} (log2FC {lfc:.1f}{', replicated' if rep else ''})")
        if pd.notna(allc.at[g, "rank_readme2"]):
            bits.append(f"composite list #{int(allc.at[g, 'input_rank_readme2'])}")
        if pd.notna(allc.at[g, "rank_fm_ko"]):
            bits.append(f"Geneformer KO #{int(allc.at[g, 'input_rank_fm_ko'])}")
        rows.append({
            "rank": r["rank"], "gene": g, "theme": GENE_THEME.get(g, "Other"),
            "strongest_evidence": strongest, "summary": "; ".join(bits),
            "ensembl_id": p.ensembl_id, "nct_ids": ";".join(ncts.head(2)),
            "prior_score": round(p.score, 3), "c_clinical": round(clin, 2), "c_genetics": round(gen, 2),
            "c_animal": round(p.c_animal, 2), "c_literature": round(p.c_literature, 2),
            "best_drug": drug, "best_stage": stage,
            "de_group": grp, "de_log2fc": None if lfc is None else round(lfc, 2),
            "de_padj": padj, "de_replicated": rep,
            "rank_prior": allc.at[g, "rank_prior"], "rank_de": allc.at[g, "rank_de"],
            "rank_readme2": allc.at[g, "input_rank_readme2"], "rank_fm_ko": allc.at[g, "input_rank_fm_ko"],
            "approved_or_phase3": clin >= 0.8,
        })
    out = pd.DataFrame(rows)
    out.to_csv(d_out / "top100_evidence.csv", index=False)
    missing = out[out.theme == "Other"].gene.tolist()
    print(f"wrote {d_out / 'top100_evidence.csv'}; unthemed: {missing}")
    print(out.groupby("theme").gene.apply(lambda s: ", ".join(s)).to_string())
    print("\nno approved/Phase 3 drug:", ", ".join(out[~out.approved_or_phase3].gene))


if __name__ == "__main__":
    main()
