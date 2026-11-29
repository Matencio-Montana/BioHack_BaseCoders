# Task: build the first ranked top-100 IBD target list (time box: 80 minutes)

You are the **lead agent**. Plan, delegate to sub-agents, integrate, verify, and deliver a submission-ready CSV of the top 100 IBD drug targets within **80 minutes of wall-clock time**. Work autonomously and do not stop to ask questions. When a step overruns its time box, take its fallback, write the choice down, and keep moving. Shipping a correct, simple ranking beats an unfinished sophisticated one.

## 0. Read first (lead, ≤ 5 min)

Read these before anything else and keep them in mind:

1. `Helical Participant Brief.pdf`: the rules and scoring.
   - **Deliverable:** CSV with `rank,gene` (symbol or Ensembl ID), exactly 100 rows, plus a ~half-page biological rationale.
   - **Scoring:**
     - hit recovery against a hidden list built from genetic, clinical and experimental evidence: 35 pts;
     - ranking quality, "top targets placed high, do you filter for the right targets?": 15 pts;
     - functional coverage of IBD biology: 25 pts;
     - rationale: data use, model use, ranking logic, avoiding certain genes, one example target: 25 pts.
   - The list must beat a simple DE baseline. There are only **two submissions**, and the best one counts.
   - **Team decision:** external prior evidence (Open Targets + clinical trials, from a teammate's work) **is accepted** and is part of the ranking.
2. `README.md`: the data provenance and its traps.
   - The donor (343, one biopsy each) is the unit of replication, not the cell.
   - Focus cells are complete, but all other labels were subsampled and balanced.
   - `uninflamed` mixes Healthy and CD, so always use `condition`.
   - 24 duplicated symbols carry a `-1` suffix; `var['gene_ids']` holds Ensembl IDs.
3. `out/DataAnalysis/README.md`: the EDA report. Its findings are binding for this task (see section 2).
4. `.claude/CLAUDE.md`: code style (minimal comments) and the environment.
5. Teammate's pseudo-bulk DE: `scripts/pseudobulk_de.py` and its doc, read with `git show origin/hdray/analysis:docs/pseudobulk_de_baseline.md`.
6. Teammate's prior-evidence pipeline on branch `origin/hdray/analysis`: `scripts/opentargets_ibd.py`, `scripts/merge_prior_evidence_v2.py`, `scripts/validate_prior_v2.py`, `scripts/amass_ibd_targets.py`. Read them with `git show origin/hdray/analysis:<path>`.
   - **Do not merge or check out that branch.**
   - If you need a file, copy it with `git show ... > src/ranking/vendor/<name>.py` and say so.

## 1. Environment and constraints

- **OS and shell:** Windows 11, 16 GB RAM, 4 to 8 CPU cores, no usable GPU. PowerShell 5.1 (no `&&`; never pass multi-line Python through `-c`, write a file instead) plus Git Bash.
- **Python:** `.venv\Scripts\python.exe`, run from the repo root. Installed: scanpy, anndata, pandas, numpy, scipy, pydeseq2, decoupler, omnipath, statsmodels, gseapy, scikit-learn, lightgbm, requests, matplotlib, seaborn. If you need a package, add it to `requirements.txt` and install it.
- **Data:**
  - Raw atlas `IBDverse_TI_atlas_300k_cells.h5ad` (2.1 GB): **never modify it**, and open it with `backed="r"`.
  - EDA subset `out/DataAnalysis/data/focus_subset.h5ad` (69,005 focus cells + references; `layers['counts']` = raw UMI, `X` = log1p-normalised). Prefer it to the raw file.
- **Memory:** **at most two memory-heavy Python processes at the same time.** Never densify a full cells × genes matrix.
- **No paid APIs.** Do not call Amass, because it needs a key and costs money. The Open Targets GraphQL API is free and allowed. Do not call Helical MCP tools (layer 2 is out of scope).
- **Code style:** minimal comments, numbered scripts in `src/ranking/` (`10_…`, `20_…`), all re-runnable from the repo root, fixed seed 0.
- **Teammates' files:** do not edit `scripts/pseudobulk_de.py` or any other teammate file, to avoid merge conflicts. Copy what you need into `src/ranking/` and change the copy.
- **Outputs:**
  - Working files, tables and figures go to `out/Ranking/` (git-ignored).
  - The final CSVs go to `submissions/` (small, committed by the user later).

## 2. Binding findings from the EDA (do not re-derive; apply)

| # | Finding | What to do |
|---|---|---|
| 1 | Healthy vs CD is confounded with sample series: 228/232 Healthy are `OTARscRNA`, 100/111 CD are `5892STDY` (Cramér's V = 0.94) | Always add the contrast **CD_inflamed vs CD_uninflamed** (same series). Prefer genes supported in both contrasts. Never put `sample_series` in a model |
| 2 | Donor effect ≈ 14× the condition effect | Statistics at donor level only (pseudo-bulk). No cell-level p-values |
| 3 | Low quality | Light QC: cells with `n_genes_by_counts >= 200` and `pct_counts_mt <= 25`. Drop donors `IBDverse-1-A98723092B1FB1` and `IBDverse-1-8D29C5BD7C12C7`. Donor `IBDverse-1-025CFA57DFB3A4` is a high-leverage point: run one sensitivity check without it if time allows |
| 4 | Contaminant / doublet sub-clusters | Drop cells whose `subcluster` starts with `contam:` or `lowQ:` in `out/DataAnalysis/data/q3_substates.parquet` (≈9% of fibroblasts, ≈5% of myeloid) |
| 5 | Ambient RNA: myeloid transcripts in inflamed fibroblasts | In the fibroblast group, treat the genes in `out/DataAnalysis/tables/q3_fibroblast_ambient_excluded_genes.csv` as **ambient-suspect**: no data credit from fibroblasts |
| 6 | Composition shift (neutrophil/monocyte influx) | Credit a gene only from **within-cell-type** contrasts. Pooled-macrophage hits count only if confirmed in a subtype (the teammate's rule already does this). Composition-only markers are listed in `out/DataAnalysis/tables/genefilter_gene_table.csv` |
| 7 | Gene filter | Use `keep` and `reason` from `out/DataAnalysis/tables/genefilter_gene_table.csv` (14,077 kept). Dissociation/stress genes (FOS*, JUN*, EGR*, IER*, ATF3, DUSP1, ZFP36, HSPA1A/B, HSPA8, HSP90AA1, DNAJB1, HSPH1) are **excluded** from the final list. The teammate's DE only flags them; JUNB was #11 in her baseline |
| 8 | Low-n labels | `Monocytes S100A8/9+`, `Monocytes SOD2+` and `Macrophages CCL3/4+ CXCL9/10+` have 4–9 Healthy donors. No within-label DE against Healthy; at most use the within-CD contrast with ≥ 8 donors per side. The two "Monocytes" labels are neutrophil-like (FCGR3B, CSF3R) |
| 9 | Disease-enriched sub-states | F2 inflammatory fibroblasts (VCAM1, NNMT, CCL2, CXCL1), F3 MMP1/3+ CHI3L1+ fibroblasts, M6 FCN1+ VCAN+ monocyte-derived, M10 CCL3/4+ CXCL10+ CD40+ activated macrophages, M12 LAMP3+ DC-like, M13 neutrophil-like. Markers are in `out/DataAnalysis/tables/q3_disease_enriched_substates.csv`, `q3_fibroblast_markers.csv`, `q3_myeloid_markers.csv` |
| 10 | Pathways | TNF/NF-κB and JAK-STAT are up in both compartments; OSM (myeloid) → OSMR (fibroblasts) is a robust cross-compartment axis. Good example target for the rationale |
| 11 | Known targets need not be DE | TNF, ITGA4, IL23A and JAK1 are weak or invisible at RNA level. That is why the prior-evidence score is needed; do not let data penalise a gene with a strong prior |

## 3. Plan and sub-agents

Use **at most 3 sub-agents in total**, with **at most 2 running at the same time**. Use the Agent tool with `subagent_type: general-purpose` and `run_in_background: true`.

Every sub-agent prompt must be self-contained. Copy into each one:
- the relevant parts of sections 1 and 2;
- its time box;
- its fallback;
- its exact output files;
- the instruction to return: the list of files, a 5 to 10 line summary with key numbers, what failed, and which fallback was used.

Sub-agents must not edit `common.py`, teammate files, or each other's files.

### Phase 1 (T+5 → T+35): two sub-agents in parallel

**Agent DE, "data evidence" (memory-heavy; 25 min box)**
1. Copy `scripts/pseudobulk_de.py` to `src/ranking/10_pseudobulk_de.py` and change the copy:
   - **Input cells:** focus cells from `out/DataAnalysis/data/focus_subset.h5ad` using `layers['counts']` (raw integers).
   - **QC:** apply the light QC filter, drop the 2 bad donors, and drop `contam:`/`lowQ:` cells (join on `obs_names` with `q3_substates.parquet`).
   - **Contrasts:** `CD_inflamed vs Healthy` (primary, with the Discovery/Replication check as in the original) and **`CD_inflamed vs CD_uninflamed`** (new; CD donors only, same design). Drop `CD_uninflamed vs Healthy` if time is short.
   - **Design:** `~ sex + age + cohort + condition` (age centred and scaled, as in the original). Add `chip_version` (chip-b vs chip-g; NA → chip-g) only if it runs without errors on the first try.
   - **Groups:** as in the original (Fibroblasts, Macrophages_all, CD163-lo, CD163-hi, ITGA4+). Use `n_cpus=4`.
   - **Annotations:** add a column `ambient_suspect` (fibroblast group, finding 5) and `stress_gene` (finding 7 list, excluded later).
2. Run it. Expected runtime is 5–15 min; run it in the background and wait for it.
3. Write `src/ranking/20_data_score.py`, which builds one row per gene in `out/Ranking/data_score.csv` with:
   - `de_primary`: max over groups of `std_effect` for genes with padj < 0.05, log2FC > 0, `replicates == True`, and not ambient-suspect in that group;
   - `de_within_cd`: max over groups of `std_effect` (CD_inflamed vs CD_uninflamed) for padj < 0.1 and log2FC > 0;
   - `both_contrasts`: True when both are present;
   - `substate_marker`: True if the gene is a top-30 marker (positive logFC) of F2, F3, M6, M10, M12 or M13;
   - `best_group`, and `gene_filter_keep` / `exclude_reason` from finding 7 plus the DE exclusion flags;
   - `c_data` in [0, 1]: the percentile rank of `de_primary`, ×1.0 if `both_contrasts`, else ×0.6; +0.15 if `substate_marker` (capped at 1); set to 0 if excluded, stress, composition-only, or not kept by the gene filter.
4. **Fallback** if the DE run fails or exceeds 20 min: use `out/DataAnalysis/tables/q4_known_targets_donor_tests.csv` style donor-level Mann-Whitney on donor means (`common.group_means` + `mwu_effect`) for the genes kept by the gene filter, for both contrasts, and compute `c_data` from the rank-biserial effects instead.

**Agent PRIOR, "prior evidence + validation sets" (light, network; 25 min box)**
1. **Prior score.** If `results/prior_evidence/v2/prior_targets_v2.csv` exists locally (the teammate may send it), use it as is.
   - It is present: 12,091 genes.
   - Columns: `symbol, rank, ensembl_id, score, evidence, c_clinical, c_genetics, c_animal, c_literature, clinical_source, clin_ot, clin_amass, n_lines, exclude_reason`.
   - `score` is the prior. Respect its `exclude_reason`.
   - Otherwise, copy `scripts/opentargets_ibd.py` from `origin/hdray/analysis` into `src/ranking/vendor/` and run it (free Open Targets API).
   - Then write `src/ranking/30_prior_score.py`, a **simplified v2 without Amass** that keeps the teammate's logic: probabilistic OR `prior = 1 - Π(1 - w_k·c_k)` with `w_clinical = 0.90`, `w_genetics = 0.80`, `w_animal = 0.20`, `w_literature = 0.20`.
   - Clinical uses the Open Targets IBD/CD/UC drug stages: approved 1.0, Phase 3 0.8, Phase 2 0.45, Phase 1 0.25.
   - Write `out/Ranking/prior_score.csv` (gene, prior, components, source = "teammate_v2" or "simplified_v2").
2. **Validation sets** in `out/Ranking/validation/`:
   - (a) the KEGG `hsa05321` Inflammatory bowel disease gene list (free KEGG REST: `https://rest.kegg.jp/link/hsa/hsa05321`, then map Entrez IDs to symbols via `https://rest.kegg.jp/list/hsa` or mygene);
   - (b) approved IBD drug targets from Open Targets' indication-specific drug list;
   - (c) the 20 EDA control targets (`out/DataAnalysis/tables/genefilter_control_targets.csv`).
   - Save each as a one-column CSV and record its size.
3. **Fallback:** if Open Targets is unreachable after 3 tries, build the prior only from a curated list of approved or late-stage IBD drug targets that you are confident about (TNF, IL12B, IL23A, ITGA4, ITGB7, MADCAM1, JAK1, JAK2, JAK3, TYK2, S1PR1, S1PR5, TNFSF15, IL6, OSM, …). Mark `source = "curated_fallback"` and say so loudly.

### Phase 2 (T+35 → T+60): lead, or one sub-agent "FUSION" if Phase 1 left you behind

Write `src/ranking/40_fuse_and_validate.py`:
1. **Universe:** genes in the prior or the data score; map symbols with the `-1` suffix back to the base symbol.
2. **Hard exclusions**, never in the final list:
   - mito, ribo, immunoglobulin, hemoglobin, unannotated/lncRNA, epithelial-ambient, dissociation/stress;
   - genes failing the gene filter that have **no** prior support (prior < 0.3);
   - nutritional or co-medication classes, as in the teammate's v2 exclusions, if available.
3. **Fused score:** `score = 1 - (1 - prior)·(1 - w_data·c_data)` for `w_data ∈ {0, 0.3, 0.5, 0.7}`. `w_data = 0` is the prior-only reference.
4. **Validation** for each `w_data`:
   - recall@20/50/100 and NDCG@100 against KEGG (a), approved targets (b) and controls (c);
   - the **number of top-100 genes with data support** (`c_data > 0`);
   - **circularity**: the share of the top 100 supported only by the prior.

   Approved targets (b) are partly circular with the prior, so **choose `w_data` mainly on KEGG recall and functional coverage**. Prefer the largest `w_data` that loses at most 2 KEGG hits in the top 100 compared with `w_data = 0`. The aim is a list that is strong on hit recovery **and** visibly data-driven for the rationale.
5. **Diversity re-rank** (only if T < 60 min; otherwise skip):
   - assign each gene its main pathway (PROGENy membership from `out/DataAnalysis/data/q3_progeny_net.csv`, top weight; else KEGG IBD membership; else "other");
   - walk down the ranking and apply a 0.9 multiplier to a gene when its pathway already has ≥ 20 genes above it;
   - report the top-100 pathway counts before and after.
6. **Baseline comparison:** the overlap of the final top 100 with the teammate's DE baseline top 100 (rebuild it from the Phase 1 primary contrast with her rule if her file is absent), and with prior-only (`w_data = 0`).

### Phase 3 (T+60 → T+80): lead, verification and delivery

1. **Sanity checks** (fail loudly if any is violated):
   - exactly 100 rows, ranks 1..100, unique genes, all valid HGNC-like symbols present in the atlas `var_names` or the prior table;
   - no gene from the hard-exclusion classes;
   - no stress gene;
   - print the top 30 with prior, c_data, best_group, pathway.
2. **Read the top 30 like a biologist.** Flag anything absurd: housekeeping, a cell-type marker with no biology, or more than ~25 genes from one pathway. Fix it with a rule, not by hand-picking.
3. **Write:**
   - `submissions/submission_v1.csv` (`rank,gene`);
   - `submissions/submission_v1_detail.csv` (rank, gene, score, prior, c_data, de_primary, de_within_cd, best_group, pathway, evidence summary);
   - `out/Ranking/README.md`, the report for a machine-learning reader. It contains:
     - TL;DR;
     - the method in five steps;
     - the chosen `w_data` and why (validation table);
     - the pathway coverage;
     - comparison to the DE baseline and to prior-only;
     - the limitations;
     - a **draft half-page biological rationale** covering data use, model use (state that layer-2 foundation-model perturbation is pending), ranking logic, avoided genes, and **one example target (OSM/OSMR, unless the data says otherwise)**.
4. **Do not submit anything** and do not commit or push. The user decides.

## 4. Checkpoints

The lead posts one short line at each checkpoint: what is done, what is late, and which fallback was taken.

| Time | Expected state |
|---|---|
| T+5 | Docs read; both Phase 1 agents launched |
| T+35 | `data_score.csv` and `prior_score.csv` exist (or fallbacks noted); validation sets exist |
| T+60 | Fused ranking + validation table done; `w_data` chosen |
| T+75 | Submission CSVs + report written; sanity checks pass |
| T+80 | Final message |

## 5. Final message to the user

Send:
- the path of `submissions/submission_v1.csv`;
- the chosen `w_data`;
- the validation numbers (KEGG recall@100, approved-target recall@100, data-supported genes in the top 100);
- the top 10 genes;
- what was skipped or replaced by a fallback;
- the 3 most useful next steps (e.g. layer-2 Helical perturbation score, ligand-receptor feature, PU-learning ranker).
