# Ranking v2: Q7 report

## Model (Q5)
- Labels: 93 genes with clinical evidence >= 0.45 after the generic clinical rules; 35121 genes scored.
- Out-of-fold AUROC on clinical labels: logistic 0.839, LightGBM 0.570 (A uses the logistic model).
- AUROC of A on KEGG IBD-pathway genes never used as labels: 0.859.
- Largest positive standardised coefficients: {'max_pct_focus_label': 0.31, 'de_primary_max': 0.48, 'is_receptor': 0.53, 'is_ligand': 0.6, 'pct_all_focus': 0.69, 'gene_filter_keep': 0.71, 'pct_ref_B_cell': 0.74, 'max_pct_outside': 1.12}
- Largest negative: {'pct_ref_Myeloid': -1.09, 'state_down_lfc': -0.75, 'pct_ref_Enterocyte': -0.69, 'pct_ref_Plasma_B_cell': -0.48, 'n_down_within_cd': -0.46, 'pct_ref_Secretory': -0.34}

## Generic rules applied (Q1, Q4)
- Disease-enriched states (up vs Healthy r > 0.2, q < 0.05 AND up within CD r > 0.2, p < 0.05): F2 inflammatory VCAM1+ NNMT+ CCL2+, F3 inflammatory MMP1/3+ CHI3L1+ CXCL1+, F12 C3+ TNFSF11+ CD74+ lymphoid-associated stroma, M6 FCN1+ VCAN+ CD300E+ monocyte-derived inflammatory, M13 S100A8/9+ FCGR3B+ CSF3R+ neutrophil-like
- Depleted states: M5 CD163-hi ITGA9+ resident macrophage (high-complexity), M11 metallothionein-hi (MT2A, MT1X) C1Q+ macrophage
- Clinical-credit rules: {'therapeutic_class': 81, 'multi_subunit_complex': 4, 'negative_outcome': 2}

## Ablations (top-100 hits per reference set)
                             variant  approved_hits  phase3_plus_hits  genetics_only_hits  kegg_hits
                           v2 (full)             18                37                  51         17
       human evidence only (A = 0.5)             18                37                  51         14
         without DE (both contrasts)             18                37                  52         16
          without disease sub-states             18                37                  51         16
without regulators + ligand-receptor             18                37                  52         15
    without expression / specificity             18                37                  51         16
  without ligand/receptor annotation             18                37                  56         14
          without knockout (Helical)             18                37                  51         16

## Sensitivity (formula constants x U(0.5, 1.5), 500 draws)
- Top-100 overlap with v2: median 98, 5th percentile 96
- Genes in the top 100 in >= 95% of draws: 93

## Movement vs a human-evidence-only ranking
- Entered the top 100 thanks to atlas evidence: BANK1, CCR5, CD28, GATA3, IL12RB2, IL1R2, IRF1, JAZF1, RASGRP1, TLR4, TNFAIP3, TNFRSF1A
- Left the top 100: CCL2, CDKAL1, FUT2, GALC, HSPA1L, IAH1, PLAU, PTPN2, RNF186, SLC22A4, SLC26A3, SYK
- Most promoted (rank gain, top drivers):
  - TMEM163: +105 (de_primary_max;de_within_cd_max;pct_ref_Mesenchymal)
  - IL11RA: +103 (pct_all_focus;is_receptor;focus_specificity)
  - CD52: +96 (de_within_cd_max;de_primary_max;pct_all_focus)
  - SELPLG: +93 (is_receptor;de_within_cd_max;focus_specificity)
  - TNFRSF4: +93 (pct_ref_Myeloid;pct_all_focus;de_primary_max)
  - IL2RB: +90 (is_receptor;focus_specificity;de_within_cd_max)
  - ARHGAP45: +89 (de_within_cd_max;max_pct_focus_label;pct_all_focus)
  - IL2RG: +89 (is_receptor;de_within_cd_max;pct_all_focus)
  - ITGAV: +88 (is_receptor;de_within_cd_max;focus_specificity)
  - IL1A: +88 (pct_ref_Secretory;de_primary_min;pct_ref_B_cell)
- Most demoted:
  - PTPN2: -290 (de_within_cd_max;focus_specificity;pct_ref_T_cell)
  - SLC39A11: -286 (de_within_cd_max;pct_ref_T_cell;pct_ref_Mesenchymal)
  - RNF186: -285 (de_within_cd_max;de_primary_max;pct_ref_Myeloid)
  - HGFAC: -239 (focus_specificity;marker_specificity;pct_ref_Myeloid)
  - GPR12: -231 (pct_ref_Myeloid;de_primary_max;de_within_cd_max)
  - S1PR5: -212 (pct_ref_Myeloid;de_primary_max;de_within_cd_max)
  - HSPA1L: -108 (pct_ref_Myeloid;de_primary_max;de_within_cd_max)
  - NDFIP1: -106 (de_within_cd_max;pct_ref_B_cell;pct_ref_Enterocyte)
  - SNX20: -98 (de_within_cd_max;pct_ref_Myeloid;pct_ref_Secretory)
  - DENND1B: -92 (de_within_cd_max;de_primary_max;de_primary_min)

## DE-baseline top 100: what happened to it
reason
ranked below the top 100                                  50
no human evidence and < 2 independent atlas lines         41
kept in v2                                                 5
data credit masked (stress / ambient / excluded in DE)     3
artefact: unannotated_or_ncRNA                             1

Examples dropped: SOCS3 (data credit masked (stress / ambient / excluded in DE)), FCGR3A (no human evidence and < 2 independent atlas lines), CXCL1 (ranked below the top 100), HIF1A (ranked below the top 100), LAP3 (ranked below the top 100), NNMT (ranked below the top 100), VMP1 (ranked below the top 100), SLC2A3 (no human evidence and < 2 independent atlas lines), JUNB (data credit masked (stress / ambient / excluded in DE)), GBP1 (ranked below the top 100), NAMPT (ranked below the top 100), FCGR1A (no human evidence and < 2 independent atlas lines), PDPN (no human evidence and < 2 independent atlas lines), STAT1 (ranked below the top 100), LAMP1 (no human evidence and < 2 independent atlas lines)

## Functional themes in the top 100
                     theme  n_top100
               TNF / NF-kB        25
       JAK-STAT / cytokine        30
     IL-23 / Th17 / T-cell        27
Innate / microbial sensing        15
                 Autophagy         5
     Leukocyte trafficking        19
        IL-10 / regulation        17
        Epithelial barrier         8
            Fibrosis / ECM         6

## Example target cards
Automatic pick rule: highest-ranked gene with clinical < 0.45, disease-state marker, up in both contrasts, receptor or ligand, knockout z > 2. Pick: **None**

### OSMR (v2 rank 90)
- Human evidence: H = 0.79 (clinical 0.45, drug VIXARELIMAB; genetics 0.73; animal 0.00; literature 0.74)
- Atlas target-likeness A = 0.655 (cross-fitted; top drivers: de_primary_max;de_within_cd_max;pct_all_focus)
- Q1 where: max detection 37.5% of a focus label, 42.2% outside; disease-state marker log2FC 1.89
- Q2 what: DE std effect inflamed vs healthy 1.53 (1 groups up, replicated); within CD 0.97 (1 groups up); both contrasts: yes; ligand-receptor score receptor 0.55 / ligand 0.00; TF activity 0.00
- Q3 drives: genetics 0.73; knockout z 6.74
- Q4 targetable: receptor True, ligand False

### OSM (v2 rank not in top 100)
- Human evidence: H = 0.08 (clinical 0.00; genetics 0.00; animal 0.00; literature 0.38)
- Atlas target-likeness A = 0.867 (cross-fitted; top drivers: de_primary_max;pct_ref_Secretory;pct_ref_Myeloid)
- Q1 where: max detection 23.4% of a focus label, 0.8% outside; disease-state marker log2FC 0.00
- Q2 what: DE std effect inflamed vs healthy 0.55 (1 groups up, replicated); within CD 0.69 (1 groups up); both contrasts: yes; ligand-receptor score receptor 0.00 / ligand 0.55; TF activity 0.00
- Q3 drives: genetics 0.00; knockout z not screened
- Q4 targetable: receptor False, ligand True
