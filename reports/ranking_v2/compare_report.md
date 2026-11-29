# v2 vs reference lists

Reference: v1 (Montana) and v5 (J); submission-1 CSV not given

            approved_hits  phase3_plus_hits  genetics_only_hits  kegg_hits  approved_ndcg  phase3_plus_ndcg
v2                   18.0              37.0                51.0       17.0         0.8126            0.7139
v1_Montana           17.0              32.0                42.0       15.0         0.7529            0.6369
v5_J                 11.0              16.0                54.0       15.0         0.4240            0.3140

Losses of v2 vs the best reference on each recall proxy: {'approved_hits': -1, 'phase3_plus_hits': -5, 'genetics_only_hits': 3} (allowed <= 1)
Approved NDCG v2 0.8126 vs best 0.7529 (allowed drop 0.02)

**Verdict: KEEP submission 1 + rationale v2**

## v2 vs v1_Montana
- overlap: 59/100
- only in v2: BACH2, TGFB1, CD6, ADCY7, IL10RB, EGFR, LACC1, SH2B3, IRF5, CD3E, IMPDH2, CCL20, RUNX3, CCL11, FOSL2, IRF8, IMPDH1, ALOX5AP, CIITA, IFNG, DLD, PDGFB, RORC, NCBP1, TAGAP, TLR4, JAZF1, CARD9, FOS, TNFRSF1A, CCR5, GATA3, BANK1, RASGRP1, SATB2, PDE4D, IL1R2, CD28, IL12RB2, NCBP2, ELANE
- only in v1_Montana: PLAU, CCL2, PTPN2, SOCS1, CUL1, PTGS1, PTPRC, IL7R, IL27, RIPK2, CD274, PRKCB, IL13, LILRB3, INHBA, STAT3, STAT1, BIRC3, LITAF, IL18R1, CALHM6, SGIP1, ITGAV, CPEB4, CDYL2, DDB1, HSBP1, PRR16, TNS3, HIF1A, S100A9, CHI3L1, TSPO, HECW1, CXCL1, TIMP1, NAMPT, CEBPB, GBP1, SHC1, PDPN

## v2 vs v5_J
- overlap: 44/100
- only in v2: IL12B, ITGB7, S1PR1, ITGB1, NR3C1, IL12A, PPAT, DHFR, IFNGR2, PDE4A, TLR9, CXCR1, NFKBIA, CXCR2, MST1, IL21, ADAM17, MADCAM1, CCR9, BACH2, NKX2-3, CSF2RA, NR5A2, CD6, ADCY7, EGFR, LACC1, SH2B3, IRF5, CD3E, IMPDH2, PTPN22, IRF8, FKBP1A, IMPDH1, ALOX5AP, CIITA, IFNG, DLD, PDGFB, RORC, NCBP1, TAGAP, JAZF1, CARD9, FOS, GATA3, BANK1, RASGRP1, SATB2, PDE4D, CD28, IL12RB2, NCBP2, ELANE, S1PR5
- only in v5_J: RIPK2, IL6ST, CD274, IL7R, ITGAL, PTGS2, CXCL10, IL1B, SOCS1, TREM1, SLC22A4, OSM, STAT3, IL6, CCL2, CXCL5, TNFSF11, IL27, PRKCB, PTPN2, NLRP3, LRRK2, STAT4, PLAU, IL18R1, C3, CCR1, PTPRC, FCGR2B, NFKBIZ, PTGS1, LILRB3, CEBPB, IFIH1, TRIM22, SLC9A8, SLC7A10, REL, CYLD, SBNO2, CCR2, VDR, STAT1, ITGAE, ITGAV, CHI3L1, FAP, CCL7, LITAF, PPARG, IL1RN, CXCL1, CTSS, IL1R1, CPEB4, SOCS3

Approved IBD targets missing from v2: ALOX5, MC2R, PPARG, PTGS1, PTGS2