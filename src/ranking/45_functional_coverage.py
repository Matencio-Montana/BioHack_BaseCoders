from pathlib import Path

import gseapy as gp
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "out" / "Ranking"
LIBS = ["KEGG_2021_Human", "Reactome_2022", "GO_Biological_Process_2023"]
FDR = 0.05
# Hallmarks of IBD biology the functional score most plausibly rewards; matched on term names.
THEMES = {
    "TNF/NF-kB": r"TNF|NF-kappa|NF-kB|NIK",
    "JAK-STAT / cytokine": r"JAK|STAT|Cytokine-cytokine|interleukin|Interleukin",
    "IL-23/Th17": r"Th17|IL-17|IL-23|Interleukin-23|Interleukin-17",
    "Th1/IFN": r"Th1 |interferon|Interferon",
    "Innate sensing (NOD/TLR)": r"NOD|Toll-like|Toll Like|pattern recognition",
    "Leukocyte trafficking/adhesion": r"adhesion|migration|chemotaxis|Chemokine|extravasation|integrin|Integrin",
    "Antigen presentation / T-cell activation": r"antigen processing|Antigen processing|T cell receptor|T cell activation|MHC",
    "Fibroblast / ECM remodelling": r"extracellular matrix|Extracellular matrix|collagen|Collagen|fibroblast|wound",
    "IL-10 / regulatory": r"IL-10|Interleukin-10|regulatory T",
    "IBD disease pathway": r"Inflammatory bowel disease",
}


def enrich(genes: list) -> pd.DataFrame:
    frames = []
    for lib in LIBS:
        res = gp.enrichr(gene_list=genes, gene_sets=lib, outdir=None, no_plot=True)
        frames.append(res.results.assign(library=lib))
    return pd.concat(frames, ignore_index=True)


def main():
    lists = {"final": pd.read_csv(OUT / "ranking_final.csv")["gene"].tolist(),
             "de_baseline": pd.read_csv(OUT / "pseudobulk" / "baseline_top100.csv")["gene"].tolist()}
    for alt in sorted(OUT.glob("alt_top100_w*.csv")):
        lists[alt.stem.replace("alt_top100_", "")] = pd.read_csv(alt)["gene"].tolist()

    rows, terms = [], []
    for name, genes in lists.items():
        res = enrich(genes)
        sig = res[res["Adjusted P-value"] < FDR]
        terms.append(sig.assign(list=name))
        row = {"list": name, "n_sig_terms": len(sig)}
        for lib in LIBS:
            row[f"n_sig_{lib}"] = int((sig["library"] == lib).sum())
        for theme, pat in THEMES.items():
            hit = sig[sig["Term"].str.contains(pat, regex=True)]
            row[theme] = len(hit)
        row["themes_covered"] = sum(row[t] > 0 for t in THEMES)
        kegg_ibd = res[res["Term"].str.contains("Inflammatory bowel disease")]
        row["kegg_ibd_adjp"] = float(kegg_ibd["Adjusted P-value"].min()) if len(kegg_ibd) else 1.0
        rows.append(row)
        print(name, row["n_sig_terms"], row["themes_covered"])
    table = pd.DataFrame(rows)
    table.to_csv(OUT / "functional_coverage.csv", index=False)
    pd.concat(terms).to_csv(OUT / "functional_enrichment_terms.csv", index=False)
    print(table.T.to_string())


if __name__ == "__main__":
    main()
