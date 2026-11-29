# Q1-Q7 evidence cards (anchored list)

Q1-Q4 = the readable reason from each question's table ([pass]/[fail] = its flag); Q5 = final score, human-evidence block H, atlas/model block A and the question with the largest |contribution| (logit units); Q6 = GO BP regex themes; Q7 = submission-1 rank and evaluation-set membership.

### 1. IL12B
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.82; marker_spec=0.69; pct focus=1.2% outside=0.2%; top=focus 1.2%
- **Q2** [fail] none; DE primary +0.00/+0.00 (up 0, down 0); within-CD +0.00/+0.00 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=1; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.96
- **Q4** [pass] clinical=1.00 (raw 1.00); USTEKINUMAB APPROVAL; tractability proxy=any drug
- **Q5** score 1.178; H 0.98; A 0.99; largest |contribution| Q4 (+4.41)
- **Q6** TNF / NF-kB; JAK-STAT / cytokine; IL-23 / Th17 / T-cell; Innate / microbial sensing; IL-10 / regulation
- **Q7** submission 1 rank 13; eval sets: approved, approved_core, phase3_plus, kegg

### 2. ITGA4
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.61; marker_spec=4.02; pct focus=89.9% outside=58.6%; top=focus 89.9%
- **Q2** [pass] down; DE primary -0.77/+0.31 (up 0, down 1); within-CD -0.27/+0.34 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=1; LR rec=1.30 lig=0.00
- **Q3** [pass] not screened; genetics=0.91
- **Q4** [pass] clinical=1.00 (raw 1.00); VEDOLIZUMAB APPROVAL; tractability proxy=any drug
- **Q5** score 1.176; H 0.97; A 1.00; largest |contribution| Q4 (+3.97)
- **Q6** Leukocyte trafficking
- **Q7** submission 1 rank 6; eval sets: approved, approved_core, phase3_plus

### 3. TNF
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.68; marker_spec=11.78; pct focus=30.0% outside=14.4%; top=focus 30.0%
- **Q2** [fail] none; DE primary -0.50/+0.46 (up 0, down 0); within-CD -0.40/+0.34 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=2; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=1.00 (raw 1.00); INFLIXIMAB APPROVAL; tractability proxy=any drug
- **Q5** score 1.137; H 0.93; A 1.00; largest |contribution| Q4 (+4.41)
- **Q6** TNF / NF-kB; JAK-STAT / cytokine; IL-23 / Th17 / T-cell; Leukocyte trafficking; Epithelial barrier
- **Q7** submission 1 rank 4; eval sets: approved, approved_core, phase3_plus, kegg

### 4. IL23A
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.63; marker_spec=3.58; pct focus=5.3% outside=3.1%; top=focus 5.3%
- **Q2** [fail] none; DE primary -0.09/+0.00 (up 0, down 0); within-CD -0.14/+0.00 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=1.00 (raw 1.00); USTEKINUMAB APPROVAL; tractability proxy=any drug
- **Q5** score 1.132; H 0.93; A 0.98; largest |contribution| Q4 (+4.41)
- **Q6** TNF / NF-kB; IL-23 / Th17 / T-cell; Innate / microbial sensing; IL-10 / regulation
- **Q7** submission 1 rank 7; eval sets: approved, approved_core, phase3_plus, kegg

### 5. ITGB7
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.73; marker_spec=22.53; pct focus=56.4% outside=20.7%; top=focus 56.4%
- **Q2** [pass] none; DE primary -0.53/+0.00 (up 0, down 0); within-CD -0.60/+0.00 (up 0, down 1); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=1.03 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=1.00 (raw 1.00); VEDOLIZUMAB APPROVAL; tractability proxy=any drug
- **Q5** score 1.116; H 0.92; A 0.96; largest |contribution| Q4 (+3.97)
- **Q6** Leukocyte trafficking
- **Q7** submission 1 rank 19; eval sets: approved, approved_core, phase3_plus

### 6. S1PR1
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.11; marker_spec=2.60; pct focus=3.4% outside=28.2%; top=Mesenchymal 28.2%
- **Q2** [fail] none; DE primary +0.00/+0.00 (up 0, down 0); within-CD +0.00/+0.00 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=1.00 (raw 1.00); ETRASIMOD APPROVAL; tractability proxy=any drug
- **Q5** score 1.114; H 0.91; A 0.99; largest |contribution| Q4 (+3.97)
- **Q6** no regex theme
- **Q7** submission 1 rank 26; eval sets: approved, approved_core, phase3_plus

### 7. JAK3
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.55; marker_spec=2.47; pct focus=50.2% outside=40.7%; top=focus 50.2%
- **Q2** [pass] up; DE primary +0.26/+1.13 (up 3, down 0); within-CD -0.28/+1.08 (up 3, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] knockout z=0.22 (pct 0.27 of screened); genetics=0.00
- **Q4** [pass] clinical=1.00 (raw 1.00); TOFACITINIB APPROVAL; tractability proxy=any drug
- **Q5** score 1.114; H 0.92; A 0.97; largest |contribution| Q1 (+3.23)
- **Q6** JAK-STAT / cytokine; IL-23 / Th17 / T-cell; Leukocyte trafficking; IL-10 / regulation
- **Q7** submission 1 rank 2; eval sets: approved, approved_core, phase3_plus

### 8. ITGB1
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.49; marker_spec=4.08; pct focus=82.2% outside=87.0%; top=Mesenchymal 87.0%
- **Q2** [pass] none; DE primary -0.40/+0.33 (up 0, down 0); within-CD -0.39/+0.28 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=1.30 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=1.00 (raw 1.00); NATALIZUMAB APPROVAL; tractability proxy=any drug
- **Q5** score 1.112; H 0.91; A 0.99; largest |contribution| Q4 (+3.97)
- **Q6** Leukocyte trafficking
- **Q7** submission 1 rank 29; eval sets: approved, approved_core, phase3_plus

### 9. MMP9
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.93; marker_spec=7.14; pct focus=16.1% outside=1.2%; top=focus 16.1%
- **Q2** [fail] none; DE primary -0.24/+0.40 (up 0, down 0); within-CD -0.14/+0.55 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=2; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.67
- **Q4** [pass] clinical=0.80 (raw 0.80); ANDECALIXIMAB PHASE3; tractability proxy=any drug
- **Q5** score 1.104; H 0.90; A 1.00; largest |contribution| Q4 (+4.41)
- **Q6** Epithelial barrier; Fibrosis / ECM
- **Q7** submission 1 rank 12; eval sets: phase3_plus

### 10. TYK2
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.65; marker_spec=9.21; pct focus=53.4% outside=28.9%; top=focus 53.4%
- **Q2** [fail] none; DE primary -0.25/+0.08 (up 0, down 0); within-CD -0.22/+0.13 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.92
- **Q4** [pass] clinical=1.00 (raw 1.00); TOFACITINIB APPROVAL; tractability proxy=any drug
- **Q5** score 1.101; H 0.98; A 0.80; largest |contribution| Q4 (+0.68)
- **Q6** JAK-STAT / cytokine; IL-23 / Th17 / T-cell
- **Q7** submission 1 rank 3; eval sets: approved, approved_core, phase3_plus

### 11. NR3C1
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.56; marker_spec=0.28; pct focus=84.2% outside=65.5%; top=focus 84.2%
- **Q2** [pass] down; DE primary -0.76/-0.37 (up 0, down 2); within-CD -0.58/-0.07 (up 0, down 0); both up=0 down=0; TF up=0.32 down=0.23; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.05
- **Q4** [pass] clinical=1.00 (raw 1.00); PREDNISOLONE APPROVAL; tractability proxy=any drug
- **Q5** score 1.100; H 0.92; A 0.93; largest |contribution| Q2 (+2.46)
- **Q6** no regex theme
- **Q7** submission 1 rank 22; eval sets: approved, approved_core, phase3_plus

### 12. IL12A
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.21; marker_spec=0.26; pct focus=0.5% outside=1.8%; top=Stem_cell 1.8%
- **Q2** [fail] none; DE primary +0.00/+0.00 (up 0, down 0); within-CD +0.00/+0.00 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=1.00 (raw 1.00); USTEKINUMAB APPROVAL; tractability proxy=any drug
- **Q5** score 1.090; H 0.90; A 0.94; largest |contribution| Q4 (+2.97)
- **Q6** JAK-STAT / cytokine; IL-23 / Th17 / T-cell; Innate / microbial sensing; Leukocyte trafficking
- **Q7** submission 1 rank 30; eval sets: approved, approved_core, phase3_plus, kegg

### 13. JAK2
- **Q1** [pass] state_up_lfc=2.17; focus_spec=0.58; marker_spec=6.67; pct focus=88.0% outside=64.8%; top=focus 88.0%; marks disease state M6 FCN1+ VCAN+ CD300E+ monocyte-derived inflammatory (log2FC 2.17)
- **Q2** [pass] up; DE primary +0.43/+0.92 (up 3, down 0); within-CD +0.31/+0.99 (up 2, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] knockout z=-0.82 (pct 0.07 of screened); genetics=0.90
- **Q4** [pass] clinical=1.00 (raw 1.00); TOFACITINIB APPROVAL; tractability proxy=any drug
- **Q5** score 1.076; H 0.98; A 0.74; largest |contribution| Q3 (+4.26)
- **Q6** TNF / NF-kB; JAK-STAT / cytokine; IL-23 / Th17 / T-cell
- **Q7** submission 1 rank 1; eval sets: approved, approved_core, phase3_plus

### 14. JAK1
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.53; marker_spec=1.90; pct focus=86.9% outside=78.5%; top=focus 86.9%
- **Q2** [fail] none; DE primary -0.22/+0.28 (up 0, down 0); within-CD -0.62/+0.33 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=1.00 (raw 1.00); TOFACITINIB APPROVAL; tractability proxy=any drug
- **Q5** score 1.074; H 0.91; A 0.90; largest |contribution| Q1 (+1.50)
- **Q6** JAK-STAT / cytokine; IL-23 / Th17 / T-cell; Epithelial barrier
- **Q7** submission 1 rank 14; eval sets: approved, approved_core, phase3_plus

### 15. IL2RA
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.74; marker_spec=20.34; pct focus=39.5% outside=14.1%; top=focus 39.5%
- **Q2** [pass] up; DE primary +0.00/+1.18 (up 2, down 0); within-CD +0.00/+0.85 (up 3, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.82 lig=0.00
- **Q3** [pass] knockout z=0.76 (pct 0.53 of screened); genetics=0.84
- **Q4** [pass] clinical=0.45 (raw 0.45); ALDESLEUKIN PHASE2; tractability proxy=any drug
- **Q5** score 1.066; H 0.85; A 0.99; largest |contribution| Q4 (+3.97)
- **Q6** JAK-STAT / cytokine
- **Q7** submission 1 rank 8; eval sets: none

### 16. S1PR4
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.56; marker_spec=12.23; pct focus=19.3% outside=14.9%; top=focus 19.3%
- **Q2** [fail] none; DE primary +0.00/+0.52 (up 0, down 0); within-CD -0.32/+0.35 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=1.00 (raw 1.00); ETRASIMOD APPROVAL; tractability proxy=any drug
- **Q5** score 1.064; H 0.90; A 0.87; largest |contribution| Q2 (+0.82)
- **Q6** no regex theme
- **Q7** submission 1 rank 15; eval sets: approved, approved_core, phase3_plus

### 17. CSF2RB
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.68; marker_spec=15.82; pct focus=66.6% outside=30.8%; top=focus 66.6%
- **Q2** [pass] up; DE primary +0.00/+0.78 (up 1, down 0); within-CD +0.00/+0.67 (up 2, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.67
- **Q4** [pass] clinical=0.80 (raw 0.80); SARGRAMOSTIM PHASE3; tractability proxy=any drug
- **Q5** score 1.050; H 0.89; A 0.87; largest |contribution| Q4 (+3.97)
- **Q6** JAK-STAT / cytokine
- **Q7** submission 1 rank 9; eval sets: phase3_plus

### 18. PTGER4
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.47; marker_spec=2.09; pct focus=40.2% outside=44.5%; top=Secretory 44.5%
- **Q2** [pass] none; DE primary +0.09/+0.60 (up 0, down 0); within-CD -0.11/+0.94 (up 1, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=1.23 lig=0.00
- **Q3** [pass] not screened; genetics=0.85
- **Q4** [pass] clinical=0.45 (raw 0.45); RIVENPROST PHASE2; tractability proxy=any drug
- **Q5** score 1.037; H 0.83; A 0.98; largest |contribution| Q4 (+3.97)
- **Q6** IL-10 / regulation
- **Q7** submission 1 rank 28; eval sets: none

### 19. MAP3K8
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.67; marker_spec=0.07; pct focus=56.3% outside=28.3%; top=focus 56.3%
- **Q2** [fail] up; DE primary +0.24/+0.73 (up 1, down 0); within-CD +0.24/+0.78 (up 1, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=2; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.87
- **Q4** [pass] clinical=0.45 (raw 0.45); TILPISERTIB PHASE2; tractability proxy=any drug
- **Q5** score 1.034; H 0.86; A 0.90; largest |contribution| Q1 (+1.55)
- **Q6** no regex theme
- **Q7** submission 1 rank 11; eval sets: none

### 20. PPAT
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.31; marker_spec=2.41; pct focus=14.7% outside=32.3%; top=Stem_cell 32.3%
- **Q2** [fail] none; DE primary -0.28/+0.12 (up 0, down 0); within-CD -0.20/+0.12 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=1.00 (raw 1.00); AZATHIOPRINE APPROVAL; tractability proxy=any drug
- **Q5** score 1.034; H 0.90; A 0.80; largest |contribution| Q4 (+0.68)
- **Q6** no regex theme
- **Q7** submission 1 rank 33; eval sets: approved, approved_core, phase3_plus

### 21. DHFR
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.24; marker_spec=1.46; pct focus=18.2% outside=56.2%; top=Stem_cell 56.2%
- **Q2** [fail] none; DE primary -0.09/+0.21 (up 0, down 0); within-CD -0.41/+0.28 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=1.00 (raw 1.00); METHOTREXATE APPROVAL; tractability proxy=any drug
- **Q5** score 1.033; H 0.90; A 0.80; largest |contribution| Q1 (+0.73)
- **Q6** no regex theme
- **Q7** submission 1 rank 35; eval sets: phase3_plus

### 22. IL10RA
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.73; marker_spec=5.05; pct focus=78.7% outside=28.8%; top=focus 78.7%
- **Q2** [pass] none; DE primary -0.25/+0.52 (up 0, down 0); within-CD -0.01/+0.70 (up 1, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.57 lig=0.00
- **Q3** [pass] not screened; genetics=0.90
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 1.031; H 0.82; A 0.99; largest |contribution| Q4 (+3.97)
- **Q6** JAK-STAT / cytokine; Autophagy; IL-10 / regulation
- **Q7** submission 1 rank 23; eval sets: genetics_only

### 23. RIPK1
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.44; marker_spec=2.90; pct focus=51.2% outside=64.1%; top=Enterocyte 64.1%
- **Q2** [fail] none; DE primary +0.05/+0.37 (up 0, down 0); within-CD -0.19/+0.21 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.80
- **Q4** [pass] clinical=0.45 (raw 0.45); GSK2982772 PHASE2; tractability proxy=any drug
- **Q5** score 1.027; H 0.82; A 0.98; largest |contribution| Q4 (+3.97)
- **Q6** TNF / NF-kB; JAK-STAT / cytokine
- **Q7** submission 1 rank 27; eval sets: none

### 24. IFNGR2
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.54; marker_spec=0.47; pct focus=85.2% outside=72.5%; top=focus 85.2%
- **Q2** [fail] none; DE primary -0.10/+0.56 (up 0, down 0); within-CD -0.16/+0.25 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=2; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.83
- **Q4** [pass] clinical=0.45 (raw 0.45); INTERFERON GAMMA-1B PHASE2; tractability proxy=any drug
- **Q5** score 1.022; H 0.80; A 1.00; largest |contribution| Q4 (+3.97)
- **Q6** no regex theme
- **Q7** submission 1 rank 50; eval sets: kegg

### 25. IL23R
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.12; marker_spec=0.30; pct focus=2.1% outside=16.1%; top=T_cell 16.1%
- **Q2** [fail] none; DE primary +0.00/+0.13 (up 0, down 0); within-CD -0.12/+0.00 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.95
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 1.016; H 0.80; A 0.98; largest |contribution| Q4 (+3.97)
- **Q6** JAK-STAT / cytokine; IL-23 / Th17 / T-cell; Innate / microbial sensing; IL-10 / regulation
- **Q7** submission 1 rank 39; eval sets: genetics_only, kegg

### 26. IL10
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.92; marker_spec=7.10; pct focus=10.9% outside=1.0%; top=focus 10.9%
- **Q2** [pass] up; DE primary -0.03/+0.57 (up 1, down 0); within-CD +0.00/+0.40 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.57
- **Q3** [pass] not screened; genetics=0.92
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 1.013; H 0.82; A 0.92; largest |contribution| Q4 (+4.41)
- **Q6** TNF / NF-kB; JAK-STAT / cytokine; IL-23 / Th17 / T-cell; Autophagy; IL-10 / regulation
- **Q7** submission 1 rank 17; eval sets: genetics_only, kegg

### 27. NOD2
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.82; marker_spec=2.83; pct focus=36.1% outside=8.1%; top=focus 36.1%
- **Q2** [fail] none; DE primary -0.14/+0.26 (up 0, down 0); within-CD +0.00/+0.24 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.97
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 1.011; H 0.84; A 0.89; largest |contribution| Q1 (+0.91)
- **Q6** TNF / NF-kB; Innate / microbial sensing; IL-10 / regulation
- **Q7** submission 1 rank 21; eval sets: genetics_only, kegg

### 28. TNFSF15
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.41; marker_spec=0.68; pct focus=12.2% outside=17.6%; top=Enterocyte 17.6%
- **Q2** [fail] none; DE primary -0.17/+0.48 (up 0, down 0); within-CD -0.03/+0.29 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=1; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.93
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 1.007; H 0.79; A 0.99; largest |contribution| Q4 (+4.41)
- **Q6** TNF / NF-kB
- **Q7** submission 1 rank 38; eval sets: genetics_only

### 29. OSMR
- **Q1** [pass] state_up_lfc=1.89; focus_spec=0.47; marker_spec=36.50; pct focus=37.5% outside=42.2%; top=Mesenchymal 42.2%; marks disease state F2 inflammatory VCAM1+ NNMT+ CCL2+ (log2FC 1.89)
- **Q2** [pass] up; DE primary +0.00/+1.53 (up 1, down 0); within-CD +0.00/+0.97 (up 1, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.55 lig=0.00
- **Q3** [pass] knockout z=6.74 (pct 0.99 of screened); genetics=0.73
- **Q4** [pass] clinical=0.45 (raw 0.45); VIXARELIMAB PHASE2; tractability proxy=any drug
- **Q5** score 0.998; H 0.79; A 0.97; largest |contribution| Q4 (+3.97)
- **Q6** JAK-STAT / cytokine
- **Q7** submission 1 rank 5; eval sets: none

### 30. SMAD3
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.31; marker_spec=7.45; pct focus=34.4% outside=77.8%; top=Enterocyte 77.8%
- **Q2** [pass] none; DE primary -0.34/+0.25 (up 0, down 0); within-CD -0.29/+0.30 (up 0, down 0); both up=0 down=0; TF up=0.84 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.89
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.998; H 0.78; A 0.98; largest |contribution| Q2 (+4.04)
- **Q6** IL-23 / Th17 / T-cell; Epithelial barrier; Fibrosis / ECM
- **Q7** submission 1 rank 41; eval sets: genetics_only, kegg

### 31. PDE4A
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.76; marker_spec=8.07; pct focus=38.7% outside=12.5%; top=focus 38.7%
- **Q2** [fail] none; DE primary -0.29/+0.29 (up 0, down 0); within-CD -0.55/+0.07 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.27
- **Q4** [pass] clinical=0.80 (raw 0.80); TETOMILAST PHASE3; tractability proxy=any drug
- **Q5** score 0.996; H 0.81; A 0.90; largest |contribution| Q2 (+0.87)
- **Q6** no regex theme
- **Q7** submission 1 rank 44; eval sets: phase3_plus

### 32. CD40
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.59; marker_spec=14.57; pct focus=58.1% outside=41.1%; top=focus 58.1%
- **Q2** [pass] up; DE primary +0.39/+0.81 (up 2, down 0); within-CD +0.00/+0.67 (up 2, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.90
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.996; H 0.78; A 1.00; largest |contribution| Q4 (+3.97)
- **Q6** TNF / NF-kB; IL-23 / Th17 / T-cell; Innate / microbial sensing
- **Q7** submission 1 rank 20; eval sets: genetics_only

### 33. TLR9
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.03; marker_spec=0.01; pct focus=0.0% outside=0.9%; top=Myeloid 0.9%
- **Q2** [fail] none; DE primary +0.00/+0.00 (up 0, down 0); within-CD +0.00/+0.00 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.09
- **Q4** [pass] clinical=0.80 (raw 0.80); COBITOLIMOD PHASE3; tractability proxy=any drug
- **Q5** score 0.994; H 0.82; A 0.89; largest |contribution| Q4 (+2.53)
- **Q6** TNF / NF-kB; IL-23 / Th17 / T-cell; Innate / microbial sensing; IL-10 / regulation
- **Q7** submission 1 rank 43; eval sets: phase3_plus

### 34. FCGR2A
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.95; marker_spec=12.95; pct focus=80.2% outside=4.5%; top=focus 80.2%
- **Q2** [pass] up; DE primary +0.00/+1.14 (up 3, down 0); within-CD +0.00/+0.83 (up 2, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] knockout z=1.11 (pct 0.60 of screened); genetics=0.89
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.987; H 0.77; A 0.98; largest |contribution| Q1 (+3.66)
- **Q6** no regex theme
- **Q7** submission 1 rank 16; eval sets: genetics_only

### 35. CXCR1
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.99; marker_spec=12.80; pct focus=22.7% outside=0.2%; top=focus 22.7%
- **Q2** [pass] none; DE primary +0.00/+0.00 (up 0, down 0); within-CD -0.25/+0.00 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=1.79 lig=0.00
- **Q3** [pass] not screened; genetics=0.66
- **Q4** [pass] clinical=0.45 (raw 0.45); NAVARIXIN PHASE2; tractability proxy=any drug
- **Q5** score 0.984; H 0.77; A 0.98; largest |contribution| Q4 (+3.97)
- **Q6** Leukocyte trafficking
- **Q7** submission 1 rank 58; eval sets: none

### 36. MST1
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.09; marker_spec=1.26; pct focus=2.9% outside=28.3%; top=Enterocyte 28.3%
- **Q2** [fail] none; DE primary -0.35/+0.00 (up 0, down 0); within-CD -0.10/+0.05 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.85
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.979; H 0.77; A 0.98; largest |contribution| Q4 (+4.41)
- **Q6** JAK-STAT / cytokine
- **Q7** submission 1 rank 60; eval sets: genetics_only

### 37. CD86
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.84; marker_spec=0.47; pct focus=81.1% outside=15.9%; top=focus 81.1%
- **Q2** [pass] up; DE primary +0.00/+0.71 (up 1, down 0); within-CD +0.00/+0.44 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.71
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=0.80 (raw 0.80); ABATACEPT PHASE3; tractability proxy=any drug
- **Q5** score 0.978; H 0.75; A 1.00; largest |contribution| Q4 (+7.70)
- **Q6** TNF / NF-kB
- **Q7** submission 1 rank 42; eval sets: phase3_plus

### 38. NFKBIA
- **Q1** [pass] state_up_lfc=2.25; focus_spec=0.62; marker_spec=28.61; pct focus=88.9% outside=55.3%; top=focus 88.9%; marks disease state F2 inflammatory VCAM1+ NNMT+ CCL2+ (log2FC 2.25)
- **Q2** [pass] up; DE primary -0.30/+1.20 (up 1, down 0); within-CD -0.12/+0.83 (up 1, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=3; LR rec=0.00 lig=0.00
- **Q3** [pass] knockout z=2.84 (pct 0.87 of screened); genetics=0.88
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.976; H 0.76; A 0.97; largest |contribution| Q2 (+3.92)
- **Q6** TNF / NF-kB; JAK-STAT / cytokine
- **Q7** submission 1 rank 54; eval sets: genetics_only

### 39. CD80
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.87; marker_spec=14.62; pct focus=46.4% outside=6.9%; top=focus 46.4%
- **Q2** [pass] up; DE primary +0.00/+0.88 (up 2, down 0); within-CD +0.00/+0.61 (up 1, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.88
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=0.80 (raw 0.80); ABATACEPT PHASE3; tractability proxy=any drug
- **Q5** score 0.976; H 0.77; A 0.97; largest |contribution| Q4 (+7.70)
- **Q6** no regex theme
- **Q7** submission 1 rank 24; eval sets: phase3_plus

### 40. IL21
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.20; marker_spec=0.17; pct focus=0.2% outside=0.8%; top=T_cell 0.8%
- **Q2** [fail] none; DE primary +0.00/+0.00 (up 0, down 0); within-CD +0.00/+0.00 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.63
- **Q4** [pass] clinical=0.45 (raw 0.45); NNC0114-0006 PHASE2; tractability proxy=any drug
- **Q5** score 0.974; H 0.77; A 0.94; largest |contribution| Q4 (+2.97)
- **Q6** JAK-STAT / cytokine
- **Q7** submission 1 rank 55; eval sets: kegg

### 41. ADAM17
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.56; marker_spec=2.88; pct focus=63.8% outside=50.4%; top=focus 63.8%
- **Q2** [fail] none; DE primary -0.40/+0.14 (up 0, down 0); within-CD -0.17/+0.73 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.84
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.969; H 0.75; A 0.98; largest |contribution| Q4 (+4.41)
- **Q6** Leukocyte trafficking
- **Q7** submission 1 rank 76; eval sets: genetics_only

### 42. NFKB1
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.58; marker_spec=12.06; pct focus=94.5% outside=68.6%; top=focus 94.5%
- **Q2** [pass] up; DE primary -0.12/+0.56 (up 1, down 0); within-CD -0.10/+0.61 (up 1, down 0); both up=1 down=0; TF up=0.67 down=0.00; footprints=2; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.81
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.969; H 0.75; A 0.98; largest |contribution| Q2 (+4.79)
- **Q6** TNF / NF-kB
- **Q7** submission 1 rank 36; eval sets: genetics_only, kegg

### 43. MADCAM1
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.19; marker_spec=1.59; pct focus=4.0% outside=17.5%; top=Mesenchymal 17.5%
- **Q2** [fail] none; DE primary -0.29/+0.00 (up 0, down 0); within-CD -0.01/+0.13 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=0.80 (raw 0.80); ONTAMALIMAB PHASE3; tractability proxy=any drug
- **Q5** score 0.968; H 0.75; A 0.98; largest |contribution| Q4 (+4.41)
- **Q6** Leukocyte trafficking
- **Q7** submission 1 rank 77; eval sets: phase3_plus

### 44. CCR9
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.05; marker_spec=0.26; pct focus=1.1% outside=20.4%; top=T_cell 20.4%
- **Q2** [fail] none; DE primary +0.00/+0.00 (up 0, down 0); within-CD +0.00/+0.00 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=0.80 (raw 0.80); VERCIRNON PHASE3; tractability proxy=any drug
- **Q5** score 0.967; H 0.76; A 0.96; largest |contribution| Q4 (+2.53)
- **Q6** no regex theme
- **Q7** submission 1 rank 67; eval sets: phase3_plus

### 45. SMAD7
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.46; marker_spec=10.90; pct focus=31.6% outside=37.6%; top=Enterocyte 37.6%
- **Q2** [fail] none; DE primary -0.04/+0.34 (up 0, down 0); within-CD -0.14/+0.24 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.41; footprints=1; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.40
- **Q4** [pass] clinical=0.80 (raw 0.80); MONGERSEN SODIUM PHASE3; tractability proxy=any drug
- **Q5** score 0.964; H 0.84; A 0.75; largest |contribution| Q2 (+2.27)
- **Q6** IL-23 / Th17 / T-cell; Epithelial barrier
- **Q7** submission 1 rank 25; eval sets: phase3_plus

### 46. NKX2-3
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.54; marker_spec=44.36; pct focus=44.5% outside=37.5%; top=focus 44.5%
- **Q2** [fail] none; DE primary -0.09/+0.00 (up 0, down 0); within-CD -0.26/+0.00 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.85
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.948; H 0.76; A 0.91; largest |contribution| Q1 (+1.46)
- **Q6** no regex theme
- **Q7** submission 1 rank 69; eval sets: genetics_only

### 47. BACH2
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.28; marker_spec=10.06; pct focus=21.5% outside=55.9%; top=B_cell 55.9%
- **Q2** [pass] none; DE primary -0.34/+0.04 (up 0, down 0); within-CD -0.37/+0.23 (up 0, down 0); both up=0 down=0; TF up=0.24 down=0.36; footprints=1; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.88
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.948; H 0.72; A 0.99; largest |contribution| Q1 (+4.91)
- **Q6** no regex theme
- **Q7** submission 1 rank 97; eval sets: genetics_only

### 48. CSF2RA
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.78; marker_spec=8.39; pct focus=80.9% outside=23.1%; top=focus 80.9%
- **Q2** [fail] none; DE primary -0.29/+0.00 (up 0, down 0); within-CD -0.42/+0.08 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=0.80 (raw 0.80); SARGRAMOSTIM PHASE3; tractability proxy=any drug
- **Q5** score 0.947; H 0.72; A 0.99; largest |contribution| Q4 (+3.97)
- **Q6** JAK-STAT / cytokine
- **Q7** submission 1 rank 98; eval sets: phase3_plus

### 49. GPR35
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.35; marker_spec=6.22; pct focus=26.4% outside=50.0%; top=Enterocyte 50.0%
- **Q2** [fail] none; DE primary -0.09/+0.19 (up 0, down 0); within-CD -0.17/+0.22 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.94
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.946; H 0.81; A 0.79; largest |contribution| Q4 (+0.68)
- **Q6** JAK-STAT / cytokine
- **Q7** submission 1 rank 37; eval sets: genetics_only

### 50. CXCR2
- **Q1** [pass] state_up_lfc=7.25; focus_spec=0.99; marker_spec=24.79; pct focus=52.8% outside=0.3%; top=focus 52.8%; marks disease state M13 S100A8/9+ FCGR3B+ CSF3R+ neutrophil-like (log2FC 7.25)
- **Q2** [pass] none; DE primary -0.36/+0.33 (up 0, down 0); within-CD -0.65/+0.57 (up 0, down 1); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=1.79 lig=0.00
- **Q3** [pass] not screened; genetics=0.87
- **Q4** [pass] clinical=0.45 (raw 0.45); NAVARIXIN PHASE2; tractability proxy=any drug
- **Q5** score 0.945; H 0.85; A 0.69; largest |contribution| Q4 (+3.97)
- **Q6** JAK-STAT / cytokine; Leukocyte trafficking
- **Q7** submission 1 rank 40; eval sets: none

### 51. NR5A2
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.05; marker_spec=1.37; pct focus=5.1% outside=89.4%; top=Enterocyte 89.4%
- **Q2** [pass] none; DE primary -0.58/+0.00 (up 0, down 0); within-CD -0.43/+0.00 (up 0, down 0); both up=0 down=0; TF up=0.38 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.84
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.944; H 0.75; A 0.91; largest |contribution| Q2 (+1.94)
- **Q6** no regex theme
- **Q7** submission 1 rank 73; eval sets: genetics_only

### 52. TGFB1
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.66; marker_spec=7.58; pct focus=81.0% outside=41.3%; top=focus 81.0%
- **Q2** [pass] none; DE primary -0.21/+0.45 (up 0, down 0); within-CD -0.20/+0.53 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=1.05 lig=0.00
- **Q3** [pass] not screened; genetics=0.74
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.944; H 0.72; A 1.00; largest |contribution| Q4 (+7.70)
- **Q6** IL-23 / Th17 / T-cell; Autophagy; Leukocyte trafficking; Epithelial barrier; Fibrosis / ECM
- **Q7** submission 1 rank 64; eval sets: genetics_only, kegg

### 53. CD6
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.08; marker_spec=0.15; pct focus=3.8% outside=45.6%; top=T_cell 45.6%
- **Q2** [fail] none; DE primary +0.00/+0.25 (up 0, down 0); within-CD -0.12/+0.20 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.86
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.943; H 0.73; A 0.96; largest |contribution| Q1 (+2.51)
- **Q6** no regex theme
- **Q7** submission 1 rank 84; eval sets: genetics_only

### 54. ADCY7
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.71; marker_spec=14.94; pct focus=71.4% outside=29.6%; top=focus 71.4%
- **Q2** [fail] none; DE primary -0.44/+0.00 (up 0, down 0); within-CD -0.17/+0.26 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.89
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.943; H 0.72; A 0.98; largest |contribution| Q4 (+3.97)
- **Q6** no regex theme
- **Q7** submission 1 rank 100; eval sets: genetics_only

### 55. IL10RB
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.46; marker_spec=0.40; pct focus=16.6% outside=19.5%; top=Enterocyte 19.5%
- **Q2** [pass] none; DE primary +0.03/+0.41 (up 0, down 0); within-CD -0.13/+0.37 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.57 lig=0.00
- **Q3** [pass] not screened; genetics=0.80
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.941; H 0.72; A 0.98; largest |contribution| Q4 (+3.97)
- **Q6** JAK-STAT / cytokine
- **Q7** submission 1 rank 72; eval sets: genetics_only

### 56. PDE4B
- **Q1** [pass] state_up_lfc=3.89; focus_spec=0.70; marker_spec=1.88; pct focus=86.5% outside=37.2%; top=focus 86.5%; marks disease state M13 S100A8/9+ FCGR3B+ CSF3R+ neutrophil-like (log2FC 3.89)
- **Q2** [pass] up; DE primary +0.71/+1.45 (up 4, down 0); within-CD +0.10/+1.13 (up 4, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] knockout z=0.29 (pct 0.32 of screened); genetics=0.06
- **Q4** [pass] clinical=0.80 (raw 0.80); TETOMILAST PHASE3; tractability proxy=any drug
- **Q5** score 0.941; H 0.75; A 0.90; largest |contribution| Q1 (+2.85)
- **Q6** Leukocyte trafficking
- **Q7** submission 1 rank 10; eval sets: phase3_plus

### 57. LACC1
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.77; marker_spec=45.19; pct focus=76.3% outside=22.5%; top=focus 76.3%
- **Q2** [fail] none; DE primary -0.33/+0.18 (up 0, down 0); within-CD -0.47/+0.00 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.85
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.940; H 0.73; A 0.95; largest |contribution| Q1 (+1.39)
- **Q6** Innate / microbial sensing
- **Q7** submission 1 rank 81; eval sets: genetics_only

### 58. EGFR
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.38; marker_spec=40.28; pct focus=43.7% outside=70.7%; top=Stem_cell 70.7%
- **Q2** [pass] none; DE primary -0.42/+0.00 (up 0, down 0); within-CD -0.54/+0.00 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=1.23 lig=0.00
- **Q3** [pass] not screened; genetics=0.79
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.939; H 0.71; A 1.00; largest |contribution| Q4 (+7.70)
- **Q6** TNF / NF-kB
- **Q7** not in submission 1; eval sets: genetics_only

### 59. SH2B3
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.67; marker_spec=0.15; pct focus=83.4% outside=40.9%; top=focus 83.4%
- **Q2** [fail] none; DE primary -0.48/+0.21 (up 0, down 0); within-CD -0.16/+0.34 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=1; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.89
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.933; H 0.72; A 0.96; largest |contribution| Q1 (+1.50)
- **Q6** JAK-STAT / cytokine
- **Q7** not in submission 1; eval sets: genetics_only

### 60. IRF5
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.81; marker_spec=0.33; pct focus=25.0% outside=5.9%; top=focus 25.0%
- **Q2** [pass] none; DE primary -0.44/+0.00 (up 0, down 0); within-CD -0.15/+0.43 (up 0, down 0); both up=0 down=0; TF up=0.60 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.87
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.930; H 0.72; A 0.95; largest |contribution| Q2 (+2.12)
- **Q6** JAK-STAT / cytokine; IL-23 / Th17 / T-cell
- **Q7** not in submission 1; eval sets: genetics_only

### 61. IMPDH2
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.32; marker_spec=4.59; pct focus=30.8% outside=64.9%; top=Stem_cell 64.9%
- **Q2** [fail] none; DE primary -0.54/+0.05 (up 0, down 0); within-CD -0.34/+0.00 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=0.80 (raw 0.80); MYCOPHENOLIC ACID PHASE3; tractability proxy=any drug
- **Q5** score 0.929; H 0.73; A 0.93; largest |contribution| Q1 (+1.87)
- **Q6** no regex theme
- **Q7** submission 1 rank 85; eval sets: approved, approved_core, phase3_plus

### 62. CD3E
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.06; marker_spec=1.44; pct focus=3.9% outside=65.2%; top=T_cell 65.2%
- **Q2** [fail] none; DE primary -0.04/+0.00 (up 0, down 0); within-CD -0.38/+0.00 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=0.80 (raw 0.80); VISILIZUMAB PHASE3; tractability proxy=any drug
- **Q5** score 0.929; H 0.73; A 0.93; largest |contribution| Q1 (+2.98)
- **Q6** no regex theme
- **Q7** submission 1 rank 86; eval sets: phase3_plus

### 63. CCL20
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.37; marker_spec=8.09; pct focus=10.6% outside=17.9%; top=Enterocyte 17.9%
- **Q2** [fail] none; DE primary -0.12/+0.30 (up 0, down 0); within-CD -0.11/+0.00 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=2; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.78
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.925; H 0.70; A 1.00; largest |contribution| Q4 (+4.41)
- **Q6** TNF / NF-kB; JAK-STAT / cytokine; Leukocyte trafficking
- **Q7** submission 1 rank 74; eval sets: genetics_only

### 64. GPR65
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.65; marker_spec=14.62; pct focus=48.6% outside=26.7%; top=focus 48.6%
- **Q2** [pass] up; DE primary +0.00/+0.91 (up 2, down 0); within-CD -0.13/+0.64 (up 1, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.82
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.925; H 0.72; A 0.94; largest |contribution| Q1 (+1.37)
- **Q6** no regex theme
- **Q7** submission 1 rank 46; eval sets: genetics_only

### 65. RUNX3
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.55; marker_spec=6.73; pct focus=69.2% outside=55.7%; top=focus 69.2%
- **Q2** [pass] none; DE primary -0.44/+0.00 (up 0, down 0); within-CD -0.86/+0.01 (up 0, down 1); both up=0 down=0; TF up=0.55 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.78
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.923; H 0.70; A 0.98; largest |contribution| Q1 (+4.23)
- **Q6** IL-23 / Th17 / T-cell
- **Q7** submission 1 rank 63; eval sets: genetics_only

### 66. PTPN22
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.45; marker_spec=6.26; pct focus=49.4% outside=61.1%; top=T_cell 61.1%
- **Q2** [pass] up; DE primary +0.00/+0.74 (up 2, down 0); within-CD -0.70/+0.06 (up 0, down 1); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.88
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.922; H 0.75; A 0.87; largest |contribution| Q1 (+0.95)
- **Q6** TNF / NF-kB; IL-23 / Th17 / T-cell; Innate / microbial sensing; Autophagy; Leukocyte trafficking
- **Q7** submission 1 rank 68; eval sets: genetics_only

### 67. CCL11
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.99; marker_spec=19.60; pct focus=20.1% outside=0.2%; top=focus 20.1%
- **Q2** [fail] none; DE primary +0.00/+0.41 (up 0, down 0); within-CD +0.00/+0.54 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.50
- **Q4** [pass] clinical=0.45 (raw 0.45); BERTILIMUMAB PHASE2; tractability proxy=any drug
- **Q5** score 0.921; H 0.70; A 0.97; largest |contribution| Q4 (+4.41)
- **Q6** TNF / NF-kB; JAK-STAT / cytokine; Leukocyte trafficking
- **Q7** submission 1 rank 75; eval sets: none

### 68. FOSL2
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.50; marker_spec=29.50; pct focus=61.1% outside=60.8%; top=focus 61.1%
- **Q2** [pass] none; DE primary +0.00/+0.00 (up 0, down 0); within-CD +0.00/+0.00 (up 0, down 0); both up=0 down=0; TF up=0.44 down=0.84; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.88
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.920; H 0.70; A 0.96; largest |contribution| Q2 (+3.86)
- **Q6** no regex theme
- **Q7** submission 1 rank 71; eval sets: genetics_only

### 69. IRF8
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.63; marker_spec=16.73; pct focus=76.0% outside=45.5%; top=focus 76.0%
- **Q2** [pass] none; DE primary -0.39/+0.16 (up 0, down 0); within-CD -0.45/+0.22 (up 0, down 0); both up=0 down=0; TF up=0.56 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.84
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.917; H 0.69; A 0.98; largest |contribution| Q2 (+2.79)
- **Q6** no regex theme
- **Q7** not in submission 1; eval sets: genetics_only

### 70. ALOX5AP
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.45; marker_spec=2.46; pct focus=40.5% outside=49.1%; top=Myeloid 49.1%
- **Q2** [fail] down; DE primary -0.58/+0.04 (up 0, down 1); within-CD -0.56/+0.52 (up 0, down 1); both up=0 down=0; TF up=0.00 down=0.00; footprints=1; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.64
- **Q4** [pass] clinical=0.45 (raw 0.45); FIBOFLAPON SODIUM PHASE2; tractability proxy=any drug
- **Q5** score 0.915; H 0.71; A 0.93; largest |contribution| Q4 (+4.41)
- **Q6** no regex theme
- **Q7** not in submission 1; eval sets: none

### 71. IMPDH1
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.74; marker_spec=8.24; pct focus=33.2% outside=11.5%; top=focus 33.2%
- **Q2** [fail] none; DE primary -0.09/+0.22 (up 0, down 0); within-CD -0.37/+0.21 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=0.80 (raw 0.80); MYCOPHENOLIC ACID PHASE3; tractability proxy=any drug
- **Q5** score 0.914; H 0.72; A 0.90; largest |contribution| Q1 (+1.05)
- **Q6** no regex theme
- **Q7** not in submission 1; eval sets: approved, approved_core, phase3_plus

### 72. IFNG
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.16; marker_spec=0.46; pct focus=0.6% outside=3.4%; top=T_cell 3.4%
- **Q2** [fail] none; DE primary +0.00/+0.00 (up 0, down 0); within-CD +0.00/+0.00 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.47
- **Q4** [pass] clinical=0.45 (raw 0.45); FONTOLIZUMAB PHASE2; tractability proxy=any drug
- **Q5** score 0.914; H 0.70; A 0.95; largest |contribution| Q4 (+2.97)
- **Q6** TNF / NF-kB; JAK-STAT / cytokine; IL-23 / Th17 / T-cell; Autophagy; IL-10 / regulation; Epithelial barrier
- **Q7** not in submission 1; eval sets: kegg

### 73. CIITA
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.63; marker_spec=2.66; pct focus=90.4% outside=53.2%; top=focus 90.4%
- **Q2** [pass] down; DE primary -0.83/+0.07 (up 0, down 1); within-CD -0.45/+0.16 (up 0, down 0); both up=0 down=0; TF up=0.33 down=0.25; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.80
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.914; H 0.68; A 1.00; largest |contribution| Q1 (+3.69)
- **Q6** no regex theme
- **Q7** not in submission 1; eval sets: genetics_only

### 74. FKBP1A
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.56; marker_spec=13.69; pct focus=77.7% outside=62.1%; top=focus 77.7%
- **Q2** [pass] up; DE primary +0.43/+1.05 (up 2, down 0); within-CD +0.28/+0.56 (up 1, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=0.80 (raw 0.80); TACROLIMUS ANHYDROUS PHASE3; tractability proxy=any drug
- **Q5** score 0.911; H 0.74; A 0.84; largest |contribution| Q1 (+1.22)
- **Q6** TNF / NF-kB; Innate / microbial sensing
- **Q7** submission 1 rank 53; eval sets: phase3_plus

### 75. DLD
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.40; marker_spec=4.87; pct focus=41.3% outside=63.2%; top=Enterocyte 63.2%
- **Q2** [fail] none; DE primary -0.12/+0.50 (up 0, down 0); within-CD -1.04/+0.48 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.88
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.911; H 0.72; A 0.89; largest |contribution| Q2 (+1.02)
- **Q6** no regex theme
- **Q7** submission 1 rank 94; eval sets: genetics_only

### 76. PDGFB
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.47; marker_spec=17.83; pct focus=20.7% outside=23.3%; top=Mesenchymal 23.3%
- **Q2** [fail] down; DE primary -0.56/+0.36 (up 0, down 1); within-CD +0.00/+0.61 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.83
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.910; H 0.68; A 1.00; largest |contribution| Q4 (+7.70)
- **Q6** JAK-STAT / cytokine; Leukocyte trafficking; Fibrosis / ECM
- **Q7** not in submission 1; eval sets: genetics_only

### 77. PRDM1
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.58; marker_spec=18.14; pct focus=65.5% outside=47.2%; top=focus 65.5%
- **Q2** [pass] up; DE primary +0.18/+1.23 (up 2, down 0); within-CD -0.12/+0.87 (up 1, down 0); both up=1 down=0; TF up=0.57 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] knockout z=1.38 (pct 0.68 of screened); genetics=0.79
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.908; H 0.68; A 0.99; largest |contribution| Q2 (+3.70)
- **Q6** IL-23 / Th17 / T-cell
- **Q7** submission 1 rank 48; eval sets: genetics_only

### 78. NCBP1
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.44; marker_spec=5.23; pct focus=37.2% outside=47.8%; top=Stem_cell 47.8%
- **Q2** [fail] none; DE primary -0.47/+0.27 (up 0, down 0); within-CD -0.52/+0.03 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=0.80 (raw 0.80); OBEFAZIMOD PHASE3; tractability proxy=any drug
- **Q5** score 0.899; H 0.73; A 0.85; largest |contribution| Q2 (+0.87)
- **Q6** no regex theme
- **Q7** submission 1 rank 89; eval sets: phase3_plus

### 79. TLR4
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.84; marker_spec=11.68; pct focus=63.0% outside=12.2%; top=focus 63.0%
- **Q2** [pass] none; DE primary -0.32/+0.29 (up 0, down 0); within-CD +0.00/+0.60 (up 1, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=1.49 lig=0.00
- **Q3** [pass] not screened; genetics=0.72
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.892; H 0.66; A 1.00; largest |contribution| Q4 (+3.97)
- **Q6** TNF / NF-kB; IL-23 / Th17 / T-cell; Innate / microbial sensing; IL-10 / regulation
- **Q7** submission 1 rank 93; eval sets: genetics_only, kegg

### 80. IRF1
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.55; marker_spec=3.17; pct focus=85.6% outside=69.8%; top=focus 85.6%
- **Q2** [pass] up; DE primary +0.67/+0.95 (up 4, down 0); within-CD +0.09/+0.60 (up 0, down 0); both up=0 down=0; TF up=0.60 down=0.00; footprints=3; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.73
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.885; H 0.65; A 0.99; largest |contribution| Q2 (+5.85)
- **Q6** IL-23 / Th17 / T-cell; Innate / microbial sensing; IL-10 / regulation
- **Q7** submission 1 rank 61; eval sets: genetics_only

### 81. ICAM1
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.80; marker_spec=28.34; pct focus=85.6% outside=21.5%; top=focus 85.6%
- **Q2** [pass] up; DE primary +0.00/+0.82 (up 2, down 0); within-CD -0.07/+0.75 (up 2, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=2; LR rec=0.00 lig=0.82
- **Q3** [fail] knockout z=1.82 (pct 0.77 of screened); genetics=0.08
- **Q4** [pass] clinical=0.80 (raw 0.80); ALICAFORSEN PHASE3; tractability proxy=any drug
- **Q5** score 0.882; H 0.81; A 0.62; largest |contribution| Q4 (+4.41)
- **Q6** Leukocyte trafficking
- **Q7** submission 1 rank 18; eval sets: phase3_plus

### 82. TNFAIP3
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.73; marker_spec=29.24; pct focus=87.1% outside=31.8%; top=focus 87.1%
- **Q2** [pass] up; DE primary -0.06/+1.10 (up 2, down 0); within-CD -0.36/+0.89 (up 1, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=2; LR rec=0.00 lig=0.00
- **Q3** [pass] knockout z=2.72 (pct 0.86 of screened); genetics=0.69
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.877; H 0.67; A 0.94; largest |contribution| Q2 (+2.71)
- **Q6** TNF / NF-kB; JAK-STAT / cytokine; Innate / microbial sensing; IL-10 / regulation
- **Q7** submission 1 rank 51; eval sets: genetics_only

### 83. PDE4D
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.45; marker_spec=40.11; pct focus=76.8% outside=94.2%; top=Secretory 94.2%
- **Q2** [fail] down; DE primary -0.83/+0.25 (up 0, down 1); within-CD -0.87/+0.24 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.04
- **Q4** [pass] clinical=0.80 (raw 0.80); TETOMILAST PHASE3; tractability proxy=any drug
- **Q5** score 0.871; H 0.73; A 0.76; largest |contribution| Q2 (+1.24)
- **Q6** Innate / microbial sensing
- **Q7** submission 1 rank 79; eval sets: phase3_plus

### 84. IL1R2
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.83; marker_spec=0.68; pct focus=38.5% outside=7.9%; top=focus 38.5%
- **Q2** [pass] none; DE primary -0.42/+0.28 (up 0, down 0); within-CD -0.10/+0.65 (up 1, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=1; LR rec=0.53 lig=0.00
- **Q3** [pass] not screened; genetics=0.72
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.871; H 0.64; A 0.99; largest |contribution| Q4 (+3.97)
- **Q6** no regex theme
- **Q7** submission 1 rank 99; eval sets: genetics_only

### 85. PLAU
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.74; marker_spec=7.75; pct focus=36.8% outside=13.2%; top=focus 36.8%
- **Q2** [pass] up; DE primary +0.55/+1.35 (up 2, down 0); within-CD -0.11/+1.11 (up 1, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=2; LR rec=0.00 lig=1.35
- **Q3** [pass] knockout z=5.04 (pct 0.95 of screened); genetics=0.78
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.867; H 0.72; A 0.79; largest |contribution| Q4 (+4.41)
- **Q6** no regex theme
- **Q7** submission 1 rank 31; eval sets: genetics_only

### 86. IFIH1
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.59; marker_spec=14.21; pct focus=66.0% outside=46.8%; top=focus 66.0%
- **Q2** [pass] up; DE primary +0.17/+0.68 (up 1, down 0); within-CD -0.19/+0.68 (up 2, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=2; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.77
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.865; H 0.65; A 0.94; largest |contribution| Q2 (+1.00)
- **Q6** TNF / NF-kB; Innate / microbial sensing
- **Q7** submission 1 rank 92; eval sets: genetics_only

### 87. PTPRC
- **Q1** [pass] state_up_lfc=2.46; focus_spec=0.52; marker_spec=1.92; pct focus=98.5% outside=90.5%; top=focus 98.5%; marks disease state M13 S100A8/9+ FCGR3B+ CSF3R+ neutrophil-like (log2FC 2.46)
- **Q2** [pass] up; DE primary +0.00/+0.61 (up 2, down 0); within-CD -0.54/+0.71 (up 3, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.61
- **Q3** [pass] not screened; genetics=0.68
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.864; H 0.63; A 1.00; largest |contribution| Q4 (+7.70)
- **Q6** TNF / NF-kB; JAK-STAT / cytokine; IL-23 / Th17 / T-cell
- **Q7** submission 1 rank 90; eval sets: genetics_only

### 88. SLC22A4
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.24; marker_spec=3.91; pct focus=14.4% outside=45.8%; top=Enterocyte 45.8%
- **Q2** [fail] none; DE primary +0.00/+0.24 (up 0, down 0); within-CD +0.00/+0.48 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=1; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.72
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.863; H 0.67; A 0.88; largest |contribution| Q4 (+0.68)
- **Q6** no regex theme
- **Q7** submission 1 rank 70; eval sets: genetics_only

### 89. NCBP2
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.47; marker_spec=8.88; pct focus=42.5% outside=47.8%; top=Stem_cell 47.8%
- **Q2** [fail] none; DE primary -0.20/+0.41 (up 0, down 0); within-CD -0.16/+0.59 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=0.80 (raw 0.80); OBEFAZIMOD PHASE3; tractability proxy=any drug
- **Q5** score 0.859; H 0.72; A 0.76; largest |contribution| Q4 (+0.68)
- **Q6** no regex theme
- **Q7** not in submission 1; eval sets: phase3_plus

### 90. IL18R1
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.30; marker_spec=8.42; pct focus=20.6% outside=47.7%; top=Myeloid 47.7%
- **Q2** [pass] up; DE primary -0.36/+0.78 (up 1, down 0); within-CD -0.26/+0.73 (up 1, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.75
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.855; H 0.65; A 0.91; largest |contribution| Q4 (+3.97)
- **Q6** TNF / NF-kB; JAK-STAT / cytokine
- **Q7** submission 1 rank 87; eval sets: genetics_only, kegg

### 91. FUT2
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.05; marker_spec=0.49; pct focus=3.6% outside=64.5%; top=Enterocyte 64.5%
- **Q2** [fail] none; DE primary -0.32/+0.00 (up 0, down 0); within-CD -0.49/+0.00 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.84
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.845; H 0.73; A 0.70; largest |contribution| Q4 (+0.68)
- **Q6** no regex theme
- **Q7** submission 1 rank 88; eval sets: genetics_only

### 92. STAT3
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.52; marker_spec=7.03; pct focus=89.6% outside=81.7%; top=focus 89.6%
- **Q2** [pass] up; DE primary +0.36/+0.77 (up 2, down 0); within-CD -0.05/+0.94 (up 1, down 0); both up=1 down=0; TF up=0.66 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.65
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.842; H 0.62; A 0.97; largest |contribution| Q2 (+2.85)
- **Q6** TNF / NF-kB; JAK-STAT / cytokine; IL-23 / Th17 / T-cell; Autophagy; IL-10 / regulation
- **Q7** submission 1 rank 82; eval sets: genetics_only, kegg

### 93. PRKCB
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.59; marker_spec=20.32; pct focus=89.4% outside=62.9%; top=focus 89.4%
- **Q2** [pass] up; DE primary +0.00/+0.75 (up 2, down 0); within-CD +0.00/+0.90 (up 2, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.81
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.839; H 0.66; A 0.85; largest |contribution| Q1 (+2.06)
- **Q6** TNF / NF-kB
- **Q7** submission 1 rank 66; eval sets: genetics_only

### 94. SOCS1
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.65; marker_spec=36.67; pct focus=48.8% outside=26.0%; top=focus 48.8%
- **Q2** [pass] up; DE primary +0.02/+1.21 (up 3, down 0); within-CD +0.23/+0.88 (up 2, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] knockout z=1.50 (pct 0.71 of screened); genetics=0.67
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.819; H 0.64; A 0.85; largest |contribution| Q1 (+1.14)
- **Q6** JAK-STAT / cytokine; IL-23 / Th17 / T-cell; IL-10 / regulation
- **Q7** submission 1 rank 56; eval sets: genetics_only

### 95. ELANE
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.97; marker_spec=9.62; pct focus=10.0% outside=0.3%; top=focus 10.0%
- **Q2** [fail] none; DE primary +0.00/+0.27 (up 0, down 0); within-CD +0.00/+0.38 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=0.80 (raw 0.80); SIVELESTAT PHASE3; tractability proxy=any drug
- **Q5** score 0.817; H 0.73; A 0.62; largest |contribution| Q4 (+0.68)
- **Q6** Innate / microbial sensing; Leukocyte trafficking; IL-10 / regulation; Fibrosis / ECM
- **Q7** submission 1 rank 80; eval sets: phase3_plus

### 96. CCL2
- **Q1** [pass] state_up_lfc=3.36; focus_spec=0.85; marker_spec=6.96; pct focus=26.5% outside=4.5%; top=focus 26.5%; marks disease state F2 inflammatory VCAM1+ NNMT+ CCL2+ (log2FC 3.36)
- **Q2** [pass] up; DE primary -0.32/+1.14 (up 1, down 0); within-CD -0.09/+0.90 (up 2, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=2; LR rec=0.00 lig=1.14
- **Q3** [pass] knockout z=1.92 (pct 0.78 of screened); genetics=0.76
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.813; H 0.68; A 0.73; largest |contribution| Q4 (+4.41)
- **Q6** TNF / NF-kB; JAK-STAT / cytokine; Leukocyte trafficking
- **Q7** submission 1 rank 47; eval sets: genetics_only

### 97. LITAF
- **Q1** [pass] state_up_lfc=4.24; focus_spec=0.65; marker_spec=1.58; pct focus=94.9% outside=52.0%; top=focus 94.9%; marks disease state M13 S100A8/9+ FCGR3B+ CSF3R+ neutrophil-like (log2FC 4.24)
- **Q2** [fail] up; DE primary +0.00/+1.13 (up 1, down 0); within-CD +0.00/+0.37 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [pass] not screened; genetics=0.70
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.807; H 0.58; A 0.96; largest |contribution| Q2 (+1.88)
- **Q6** TNF / NF-kB
- **Q7** submission 1 rank 91; eval sets: genetics_only

### 98. CD274
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.90; marker_spec=24.96; pct focus=77.6% outside=9.0%; top=focus 77.6%
- **Q2** [pass] up; DE primary +0.00/+0.84 (up 3, down 0); within-CD +0.00/+0.77 (up 2, down 0); both up=1 down=0; TF up=0.00 down=0.00; footprints=2; LR rec=0.00 lig=0.84
- **Q3** [pass] knockout z=0.74 (pct 0.52 of screened); genetics=0.59
- **Q4** [pass] clinical=0.00 (raw 0.00); no drug; no tractability data (proxy=any drug: none)
- **Q5** score 0.802; H 0.58; A 0.95; largest |contribution| Q4 (+4.41)
- **Q6** TNF / NF-kB; IL-10 / regulation
- **Q7** submission 1 rank 62; eval sets: genetics_only

### 99. S1PR5
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.03; marker_spec=0.02; pct focus=0.1% outside=2.5%; top=Mesenchymal 2.5%
- **Q2** [fail] none; DE primary +0.00/+0.00 (up 0, down 0); within-CD +0.00/+0.00 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [pass] clinical=1.00 (raw 1.00); ETRASIMOD APPROVAL; tractability proxy=any drug
- **Q5** score 0.730; H 0.90; A 0.02; largest |contribution| Q4 (-0.76)
- **Q6** no regex theme
- **Q7** submission 1 rank 32; eval sets: approved, approved_core, phase3_plus

### 100. PDE4C
- **Q1** [fail] state_up_lfc=0.00; focus_spec=0.55; marker_spec=0.05; pct focus=0.1% outside=0.0%; top=focus 0.1%
- **Q2** [fail] none; DE primary +0.00/+0.00 (up 0, down 0); within-CD +0.00/+0.00 (up 0, down 0); both up=0 down=0; TF up=0.00 down=0.00; footprints=0; LR rec=0.00 lig=0.00
- **Q3** [fail] not screened; genetics=0.00
- **Q4** [fail] clinical=0.80 (raw 0.80); TETOMILAST PHASE3; tractability proxy=any drug; not expressed (<0.25% everywhere, genetics<0.5)
- **Q5** score 0.587; H 0.72; A 0.02; largest |contribution| Q4 (-0.76)
- **Q6** no regex theme
- **Q7** submission 1 rank 96; eval sets: phase3_plus
