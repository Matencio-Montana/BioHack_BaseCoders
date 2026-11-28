# Task: exploratory data analysis of the IBDverse atlas

You are the lead agent for an exploratory data analysis (EDA) in this repository. Plan the work, run it end to end, check it, and write a report. Use sub-agents (the Agent tool) for independent workstreams as described below. Do not stop to ask for confirmation unless you are blocked; make sensible choices and record them in the report.

## Context

- Hackathon goal (see `Helical Participant Brief.pdf`): produce a ranked list of the 100 genes most likely to succeed as drug targets in Crohn's disease (CD), using single-cell RNA-seq and Helical foundation models. Focus cell types are **fibroblasts and macrophages**. The jury rewards overlap with known IBD targets, coverage of IBD biology, and avoiding the wrong genes.
- Data (see `README.md`): `IBDverse_TI_atlas_300k_cells.h5ad`, 300,000 cells x 33,538 genes, raw UMI counts in `X` (sparse CSR, float32), gene symbols as `var_names`, Ensembl IDs in `var['gene_ids']`. Key `obs` columns: `individual_id` (donor), `condition` (`Healthy`, `CD_uninflamed`, `CD_inflamed`), `label` (57 fine cell types), `category` (8 lineages), `sex`, `age_binned_10`, `cohort` (`Discovery`/`Replication`), and technical batch columns `bead_version`, `bead_lot`, `chip_version`, `chip_lot`, `enzyme_lot_BLP`, `gem_lot`. Missing values are the string `NA`.
- Focus labels: `Fibroblasts`, `Macrophages CD163-lo`, `Macrophages CD163-hi`, `Macrophages ITGA4+`, `Macrophages CCL3/4+ CXCL9/10+`, `Monocytes S100A8/9+`, `Monocytes SOD2+` (69,005 cells, kept in full). The other 50 labels were subsampled and balanced, so **only focus-cell proportions are meaningful for composition**.
- Unit of replication is the **donor** (343 donors: 232 Healthy, 47 CD_uninflamed, 64 CD_inflamed), not the cell. Every statistical comparison between conditions must be done at donor level (aggregate per donor first). Never report cell-level p-values as evidence.
- A teammate is running the full pseudo-bulk differential expression (DE). Do **not** run a genome-wide DE. Your job is to make that DE and the later ML trustworthy and well targeted.

## Audience

The user is a machine-learning person, not a biologist. The report must be understandable without a biology background:
- Define every biological term in one short phrase the first time it appears (e.g. "fibroblast: structural cell that builds tissue and can drive scarring").
- Use ML analogies where they help (batch effect ~ distribution shift / spurious feature; donor ~ group in grouped cross-validation; cell-type composition shift ~ label/prior shift).
- Lead with the answer, then the evidence. Numbers over adjectives.

## The four questions to answer

1. **Is the data of good quality?** Per-cell QC metrics (total counts, genes detected, % mitochondrial `MT-`, % ribosomal `RPL`/`RPS`) compared across condition, focus label and donor. Do CD cells differ technically from Healthy cells in a way that could fake biological differences?
2. **Is the comparison fair?** At donor level, is `condition` associated with `sex`, `age_binned_10`, `cohort` or any batch column (crosstabs + chi-square or Cramér's V)? Per focus label x condition, how many donors have at least 10 and at least 20 cells? On a UMAP of focus cells, do cells group by donor or batch rather than by cell type? Recommend the covariates the teammate should put in the DE design formula.
3. **What changes in patients?** Donor-level proportions of each focus label (within the myeloid compartment for macrophages/monocytes, and fibroblasts per donor total) by condition, with Mann-Whitney U tests and effect sizes. Sub-cluster fibroblasts and myeloid cells (Leiden) and describe disease-enriched states with their top marker genes. Pathway activity per label x condition with decoupler + PROGENy (TNFa, NFkB, JAK-STAT, TGFb, hypoxia, etc.), aggregated per donor. If the PROGENy resource cannot be downloaded, say so and skip it.
4. **Are known targets visible?** For this control list: `TNF, IL23A, IL12B, IL1B, IL6, OSM, OSMR, TNFSF15, JAK1, JAK2, TYK2, ITGA4, ITGB7, MADCAM1, S1PR1, TREM1, CXCL8, CCR2, IL11, IL6ST`. Report in which focus label each is expressed (% of cells expressing, mean log-normalized expression) and whether it is higher in CD_inflamed than Healthy at donor level, with effect size and number of donors. Mention the drug class behind each where you are confident (e.g. TNF -> anti-TNF, ITGA4/ITGB7 -> vedolizumab, IL23A/IL12B -> ustekinumab/risankizumab, JAK1 -> upadacitinib, S1PR1 -> ozanimod/etrasimod). This is the positive control: if known targets light up, the approach is sound.

Also produce a **gene filtering proposal**: the % of focus cells expressing each gene, a minimum-expression threshold, and an exclusion list (mitochondrial, ribosomal, dissociation/stress genes such as `FOS, FOSB, JUN, JUNB, HSPA1A, HSPA1B, DNAJB1`, hemoglobin genes, genes expressed ubiquitously across all labels, and pure cell-type markers whose apparent increase is explained by composition). Check Discovery vs Replication consistency for the main results of Q3 and Q4.

## Execution plan

### Phase 0: lead agent, sequential
1. Read `README.md`, `.claude/CLAUDE.md` and the brief. Use the venv interpreter (`.venv\Scripts\python.exe` on Windows, `.venv/bin/python` elsewhere). If a package is missing, add it to `requirements.txt` and install it.
2. Write `src/data_analysis/00_make_subset.py`. It opens the raw file with `backed="r"` and writes `out/DataAnalysis/data/focus_subset.h5ad`. The subset holds all focus cells plus a reference sample of up to 300 cells per non-focus label (seed 0). Keep raw counts in `layers["counts"]`, normalize to 10,000 counts per cell, `log1p` into `X`, and compute QC metrics into `obs`. Run it and confirm the cell counts per label match `README.md`.
3. Write `src/data_analysis/common.py` with shared paths, the focus label list, plotting defaults and a donor-level aggregation helper. All sub-agents import from it.

### Phase 1: sub-agents
Launch three sub-agents, each writing its own scripts and outputs:
- **Agent A, Q1 + Q2** (quality and fairness), including the UMAP and the batch check.
- **Agent B, Q3** (composition, sub-states, pathways).
- **Agent C, Q4 + gene filtering** (known targets, expression thresholds, exclusion list).

Constraints for every sub-agent (copy them into each prompt):
- Read only `out/DataAnalysis/data/focus_subset.h5ad`; never load the raw 2.1 GB file into memory. The machine has 16 GB RAM, so **at most two sub-agents may run memory-heavy Python at the same time**. Run Agent A and Agent C in parallel, then Agent B.
- Scripts go in `src/data_analysis/` with numbered names (`10_quality.py`, `20_fairness.py`, `30_composition.py`, `40_known_targets.py`, ...). They must be re-runnable from the repo root and use fixed seeds.
- Figures go to `out/DataAnalysis/figures/` as PNG (150 dpi), named with their question prefix (`q1_qc_violin_by_condition.png`). Tables go to `out/DataAnalysis/tables/` as CSV.
- Donor-level statistics only for condition comparisons. Report n donors with every test. Apply Benjamini-Hochberg correction across the genes or labels tested.
- Minimal code comments (see `.claude/CLAUDE.md`).
- Do not call any Helical MCP tool: those runs cost credits. This EDA is local only.
- Return to the lead: the list of files produced, a 5 to 10 line plain-language summary of findings with key numbers, a verdict (`OK`, `CAUTION` or `PROBLEM`) for each question covered, and any doubts.

### Phase 2: lead agent, verification and report
1. Re-run each script once from a clean shell to confirm it works, and spot-check two or three numbers in the tables against the raw `obs` (e.g. donors per condition, monocyte counts).
2. Check that every figure is readable: labelled axes, legend and title. Fix any that are not.
3. Write `out/DataAnalysis/README.md`, the report, with this structure:
   - **TL;DR**: five bullets at most.
   - **Q1 to Q4**: one section each. Start with the verdict (`OK` / `CAUTION` / `PROBLEM`) and a two to three sentence plain-language answer. Then the key numbers and one to three figures embedded with relative links (`figures/...`), each with one line on how to read it and one line on what it means.
   - **Gene filtering proposal**: the threshold and the exclusion list, with a link to the CSV.
   - **Conclusion**: what the data says overall about where to look for targets (which cell types and states, which pathways).
   - **Next steps**: concrete and ordered, tied to the findings. At minimum: (a) the DE design formula and covariates for the teammate; (b) which cells to send to Helical for embeddings and in-silico perturbation, with a balanced sampling plan (cells per donor per condition) and a rough cell count to price with `listModels`; (c) ML ideas on top of embeddings, e.g. a donor-grouped classifier of Healthy vs CD_inflamed and perturbation shift scores; (d) a candidate-gene pre-filter to feed the ranking.
   - **Limitations**: what this EDA cannot tell.
   - **Files**: an index of the scripts, figures and tables.
4. Add `out/DataAnalysis/data/` to `.gitignore`.

## Definition of done
- Every script in `src/data_analysis/` runs without error from the repo root.
- `out/DataAnalysis/README.md` answers all four questions with a verdict, and has a conclusion and next steps readable by a non-biologist.
- No condition comparison relies on cell-level statistics.
- The raw `.h5ad` is unchanged.

When finished, reply with the TL;DR, the four verdicts, and the path to the report.
