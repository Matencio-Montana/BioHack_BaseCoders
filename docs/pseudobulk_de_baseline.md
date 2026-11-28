# Pseudobulk DESeq2 baseline: method, decisions and results

Script: `scripts/pseudobulk_de.py`
Run: `python scripts/pseudobulk_de.py IBDverse_TI_atlas_300k_cells.h5ad` (takes a few minutes on a laptop; output goes to `results/pseudobulk/`)
Purpose: a rigorous, data-only differential-expression (DE) baseline for the Helical IBD target-ranking challenge. It gives a first submission and the reference point our foundation-model approach has to beat.

---

## 1. The problem DE is solving here

We want genes whose expression in **fibroblasts and macrophages** differs between **Crohn's disease (CD)** and **healthy** terminal ileum. If a gene is consistently higher in inflamed tissue, it is a candidate drug target (most drugs inhibit their target).

The atlas has 300,000 cells but only **343 donors, with one biopsy per donor**. Cells from the same person share genotype, environment, sampling day and processing batch, so they are not independent. A per-cell test treats 20,000 macrophages as 20,000 replicates, and nearly every gene comes out "significant". The real unit of replication is the **donor**.

## 2. Pseudobulk: from cells to donors

For each cell group, raw UMI counts are **summed over all of that donor's cells of that type**. That gives one "bulk RNA-seq-like" sample per donor per cell group. The single-cell problem becomes an ordinary bulk comparison between groups of people, which is what DESeq2 was built for.

- Only focus cells are loaded (54,088 cells), in backed mode, so the 2 GB file never sits fully in RAM.
- Summation is a sparse matrix product: (donor × cell indicator) @ (cell × gene counts).
- Raw counts are used. `.X` was checked to be raw integer UMIs, and DESeq2 does its own normalisation, so it must **not** be given normalised or log data.

## 3. What DESeq2 does (as applied here)

PyDESeq2 v0.5.4 is a Python port of DESeq2. For each analysis it does the following:

1. **Size factors (normalisation).** Each donor's sequencing depth differs because cell numbers and capture vary. DESeq2 uses the *median-of-ratios* method: compare each sample to a per-gene geometric mean across samples, and take the median ratio. This corrects for depth and is robust to a minority of strongly changing genes.
2. **Negative binomial model.** Counts per gene are modelled as negative binomial. That is Poisson with extra variance (*dispersion*) to capture biological variability between donors.
3. **Dispersion estimation, with sharing across genes.**
   - Estimate a dispersion for each gene.
   - Fit a trend of dispersion against mean expression.
   - Shrink each gene's estimate toward the trend (empirical Bayes).

   This step matters with modest donor numbers: noisy genes borrow strength from all genes.
4. **GLM fit.** For each gene, fit `log(expected count) = log(size factor) + β₀ + β_sex·sex + β_age·age + β_cohort·cohort + β_condition·condition`. The condition coefficient is the **log2 fold change** (CD vs Healthy), adjusted for the covariates.
5. **Wald test.** Test whether β_condition = 0. The **Wald statistic** = log2FC / standard error, which gives a p-value.
6. **Outlier handling (Cook's distance).** A single extreme donor can drive a result. Samples with high Cook's distance are replaced and the gene is refitted (`refit_cooks=True`).
7. **Independent filtering + Benjamini–Hochberg.** Genes with very low mean expression have almost no power. DESeq2 picks a mean-expression cut-off that maximises discoveries, then controls the false discovery rate with BH. That gives **padj**.
8. **LFC shrinkage.** Raw fold changes for low-count genes are noisy and can be huge. `lfc_shrink` applies an adaptive (apeGLM-style) prior that pulls unreliable fold changes toward 0. This gives `log2FC_shrunk`, used to report effect sizes. Testing still uses the unshrunk Wald test.

---

## 4. Decisions and reasons

### 4.1 Which cells
| Group | Definition | Why |
|---|---|---|
| `Fibroblasts` | `label == "Fibroblasts"` | Focus cell type in the brief. |
| `Macrophages_all` | all 4 macrophage labels pooled | Main macrophage analysis, with the most donors and the most power. |
| `Macrophages_CD163_lo`, `_CD163_hi`, `_ITGA4` | each subtype alone | Inflammatory macrophage states expand in CD (CCL3/4+ about 5×, ITGA4+ about 2×). Pooling mixes "genes change within cells" with "the mix of subtypes changes". Per-subtype runs separate the two and catch subtype-specific changes. |
| `Macrophages_CCL3_4_CXCL9_10` | that subtype alone | Attempted, but **skipped** automatically: only 6 healthy donors have 10 or more of these cells. |

Each group is a **separate DESeq2 run**, because a fibroblast target and a macrophage target are different biological questions, with different normalisation and dispersion.
Monocytes were not included (the brief names fibroblasts and macrophages). They are easy to add to `GROUPS`.

### 4.2 Minimum 10 cells per donor sample (`MIN_CELLS = 10`)
A donor with 1–3 cells of a type gives a profile that is mostly sampling noise. Ten is a common pseudobulk threshold. Cost: healthy donors have a median of only 9 fibroblasts, so 117 of 221 healthy donors are dropped from the fibroblast analysis. Those donors would add noise rather than information, and 104 healthy donors still remain.

### 4.3 Minimum 8 donors per condition (`MIN_DONORS_PER_COND = 8`)
Below this, dispersion estimates and the Wald test are unreliable. It is a safety stop, and it is what skipped the CCL3/4+ subtype.

### 4.4 Design `~ sex + age + cohort + condition`
- **sex, age:** biological confounders, available for every donor. Including them stops, for example, an age imbalance between groups appearing as a disease effect.
- **age as a numeric variable** (the 6 ten-year bins). Uses 1 degree of freedom instead of 5.
- **cohort (Discovery/Replication):** the atlas paper's donor split, which also tracks processing batch.
- **Not included: 10x reagent lots** (chip/bead/GEM/enzyme). They have many levels and missing values (`NA`), and they would use up degrees of freedom when the smallest group has about 48 donors. Cohort captures much of this batch structure. This is a possible refinement.
- `condition` is set with **Healthy as the reference level**, so a positive log2FC means higher in CD.

### 4.5 Comparisons
- **CD_inflamed vs Healthy (primary):** the strongest disease signal. The only comparison used for the ranking.
- **CD_uninflamed vs Healthy (secondary):** genes already changed without active inflammation may be more upstream or causal. Kept for later use.
- **Healthy is the reference, not "uninflamed",** because `ti_ses_inflamed == uninflamed` mixes healthy controls with CD patients.

### 4.6 Gene pre-filter: ≥3 reads in ≥10 donor samples
- **First version (rejected):** ≥10 reads in at least as many samples as the smaller group (the DESeq2 manual's suggestion). On low-depth pseudobulk this tested only 5,137 genes in fibroblasts. It removed known IBD genes (MMP3, TWIST1, FAP, CHI3L1, IL6, OSM, TREM1), because inflammation genes are often expressed in only a subset of inflamed donors.
- **Final:** ≥3 reads in ≥10 samples. This only removes genes with essentially no information. 10 donors is about the smallest subgroup that could carry a real, reproducible signal. DESeq2's independent filtering (step 7 above) still protects padj from low-count noise.
- **Effect:** genes tested rose to about 10,000–18,000 per group. OSM, MMP3, CHI3L1 and TREM1 are now tested and significant.

### 4.7 Significance threshold: padj < 0.05
This is the standard FDR level: about 5% of genes called significant are expected to be false positives.

### 4.8 Replication across cohorts
For the primary comparison, DESeq2 is **re-run separately within Discovery and within Replication** (design without the cohort term). A gene is marked `replicates = True` only if **both** cohorts show the **same direction** as the full analysis **and** nominal **p < 0.05**.
- **First version (rejected):** same sign only. Almost every significant gene passes that (551 of 568), so it filtered nothing.
- **Why nominal p, not padj:** each cohort has about half the donors. Requiring FDR significance in both halves would discard true signal. Nominal p is the usual bar for a replication check.
- **Effect:** about half of the significant up-genes pass (for example 472 of 951 in fibroblasts).

### 4.9 Genes excluded as never-targets (`exclude_reason` column)
These are flagged, not deleted, so they stay visible in the DE tables. They are removed only from the ranking:
- **mitochondrial** (`MT-`), **ribosomal** (`RPL/RPS/MRPL/MRPS`): housekeeping or technical signal.
- **immunoglobulin** (`IG[HKL][VDJC]`): plasma-cell ambient RNA. `IGKC` is among the highest-count genes.
- **haemoglobin** (`HB…`): blood contamination.
- **unannotated loci** (`AC/AL/AP######.#`, `LINC…`, antisense): not tractable targets.
- **epithelial ambient RNA** (`DEFA5/6`, `REG` family, `PLA2G2A`, `OLFM4`, `FABP1/2/6`, `APOA1/4`, `RBP2`): highly expressed gut-epithelium genes that leak into immune and stromal droplets. `DEFA5` is the top-count gene in the atlas.

This targets the brief's "avoiding certain genes" criterion. The list is a heuristic and can be extended.

### 4.10 Ranking: the baseline top 100
1. Use only **CD_inflamed vs Healthy** results.
2. Keep genes that are **significant (padj < 0.05), up-regulated (log2FC > 0), replicating and not excluded**.
   - *Up only:* most drugs (antibodies, small molecules) inhibit their target, so over-expressed genes in disease are the natural candidates. Down-regulated genes could be agonist targets but are left out of the baseline.
3. Score = **standardised effect** = Wald stat / √n_eff, where `n_eff = 1 / (1/n_healthy + 1/n_inflamed)`.
   - *Why:* the Wald stat is roughly effect × √(sample size). n_eff is 49.7 for Macrophages_all and 32.8 for Fibroblasts, so the same biological effect scores about 23% higher in macrophages just because of donor numbers. The first version, which ranked by raw stat, gave 94 macrophage genes in the top 100. Dividing by √n_eff gives a sample-size-neutral effect size (close to Cohen's d), so cell types compete on effect strength. This is **not** a forced 50/50 split.
4. Each gene keeps its **best score across groups** (it appears once, labelled with that group). This avoids double counting from the overlap between the pooled and per-subtype macrophage groups.
5. Take the top 100.

Deliberately, this baseline uses **no prior knowledge** (no genetics, druggability or literature). It shows what the expression data alone supports.

---

## 5. Results (final run)

### Donors kept (≥10 cells)
| Group | Healthy | CD_uninflamed | CD_inflamed |
|---|---|---|---|
| Fibroblasts | 104 / 221 | 35 / 47 | 48 / 64 |
| Macrophages_all | 222 / 232 | 47 / 47 | 64 / 64 |
| CD163_lo | 177 / 230 | 45 / 46 | 60 / 64 |
| CD163_hi | 148 / 227 | 41 / 47 | 57 / 64 |
| ITGA4 | 93 / 225 | 42 / 47 | 60 / 64 |
| CCL3/4+ CXCL9/10+ | 6 / 36 | 5 / 21 | 26 / 51 (skipped) |

### Significant genes (padj < 0.05)
| Analysis | Genes tested | Up | Down | Up & replicating |
|---|---|---|---|---|
| Fibroblasts, inflamed vs healthy | 14,851 | 951 | 739 | 472 |
| Fibroblasts, uninflamed vs healthy | 14,671 | 11 | 5 | (not checked) |
| Macrophages_all, inflamed vs healthy | 17,988 | 2,212 | 5,433 | 1,357 |
| Macrophages_all, uninflamed vs healthy | 17,142 | 83 | 98 | (not checked) |
| CD163_lo, inflamed vs healthy | 10,267 | 465 | 192 | 255 |
| CD163_hi, inflamed vs healthy | 15,509 | 1,991 | 1,820 | 1,037 |
| ITGA4, inflamed vs healthy | 15,922 | 841 | 1,103 | 451 |

Almost all the signal comes with **active inflammation**. Uninflamed CD is close to healthy at the RNA level.

### Baseline top 100
- Group mix: Macrophages_all 39, Fibroblasts 30, CD163_hi 29, ITGA4 2.
- Top 20: SOCS3, FCGR3A, SLC2A3, NAMPT, VMP1, STAT1, FCGR1A, LAMP1, CXCL1, TYMP, JUNB, HIF1A, TIMP1, GBP1, NNMT, RAB20, EPSTI1, IFI30, CTSB, PTPN1.
- Dominant biology: **JAK–STAT and interferon signalling** (SOCS3, STAT1, GBP1, EPSTI1, LAP3, WARS) in both cell types. This fits clinically, because JAK inhibitors (e.g. upadacitinib) are approved for CD. Also present: PDE4B (#25; PDE4 inhibitors are in IBD trials), PTGS2/COX-2 (#37), OSMR (#46), IL1RN (#51), MMP3 (#58).

---

## 6. Limitations

1. **Many established IBD drug targets aren't differentially expressed.** TNF, ITGA4 (vedolizumab), IL23A and JAK1 barely change at RNA level here, yet they are targets of approved drugs. DE alone cannot rank them. Prior evidence (genetics, known drugs, tractability) and the foundation models are needed.
2. **The ranking favours confidently measured genes.** Strong but low-expressed changes (e.g. OSM, log2FC ≈ 4, significant) get large standard errors and fall outside the top 100.
3. **DE finds association, not causation.** A gene up in inflamed tissue may be a consequence of inflammation rather than a driver.
4. **Composition vs expression.** Within pooled groups, changes in the mix of subtypes can look like expression changes. Per-subtype runs reduce this but do not cover CCL3/4+ macrophages.
5. **The fibroblast analysis loses about half of healthy donors** to the 10-cell rule.
6. **Reagent-lot batch covariates are not modelled.**
7. PyDESeq2 prints many numerical warnings (overflow in low-count genes, and a dispersion-trend fallback in some fits). These are common and handled internally, but worth knowing.

## 7. Output files (`results/pseudobulk/`)
| File | Content |
|---|---|
| `counts_<group>.parquet` | donor × gene summed counts (git-ignored, about 150 MB total) |
| `meta_<group>.csv` | donor metadata + `n_cells` |
| `de_<group>__<test>_vs_<ref>.csv` | full DESeq2 results per gene: baseMean, log2FC, lfcSE, stat, pvalue, padj, log2FC_shrunk, per-cohort log2FC/pvalue, replicates, std_effect, exclude_reason |
| `summary.csv` | one row per analysis: donor counts and numbers of significant genes |
| `baseline_top100.csv` | submission format: `rank, gene` |
| `baseline_top100_detail.csv` | top 100 with score, padj, fold change and winning group |

## 8. Next steps
1. Add a prior-evidence layer (Open Targets IBD genetic association, known drugs, tractability) to recover DE-invisible targets.
2. Use Helical foundation models: embed focus cells, then in-silico perturbation of shortlisted genes, scored by shift of inflamed cells toward the healthy state.
3. Combine DE, prior evidence and perturbation into a final score. Compare against this baseline on the leaderboard.
