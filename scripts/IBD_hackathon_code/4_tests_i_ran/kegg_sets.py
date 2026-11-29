import re, glob, os
NAMES = {"hsa05321": "IBD (reference pathway)", "hsa04659": "Th17 differentiation", "hsa04658": "Th1/Th2 differentiation", "hsa04630": "JAK-STAT",
 "hsa04668": "TNF signalling", "hsa04064": "NF-kB", "hsa04621": "NOD-like receptor", "hsa04620": "Toll-like receptor", "hsa04060": "Cytokine-receptor interaction",
 "hsa04657": "IL-17 signalling", "hsa04062": "Chemokine signalling", "hsa04514": "Cell adhesion molecules", "hsa04140": "Autophagy", "hsa04350": "TGF-beta",
 "hsa04512": "ECM-receptor", "hsa04670": "Leukocyte transendothelial migration", "hsa04672": "Intestinal IgA network", "hsa04612": "Antigen presentation",
 "hsa04666": "Fc-gamma phagocytosis", "hsa04625": "C-type lectin receptor"}
def load():
    S = {}
    for f in sorted(glob.glob(os.path.expanduser("~/combine_lab/kegg/hsa*.txt"))):
        genes, on = [], False
        for line in open(f).read().splitlines():
            if line.startswith("GENE"): on, line = True, line[4:]
            elif line[:1].strip(): on = False
            if on:
                m = re.match(r"\s*\d+\s+([A-Za-z0-9-]+);", line)
                if m: genes.append(m.group(1))
        S[NAMES[os.path.basename(f)[:-4]]] = set(genes)
    return S
