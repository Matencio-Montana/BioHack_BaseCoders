"""Writes demo/demo.ipynb. Run from the repo root: python demo/make_notebook.py"""
from pathlib import Path
import nbformat as nbf

md, code = nbf.v4.new_markdown_cell, nbf.v4.new_code_cell
cells = []

cells.append(md("""# Base Coders: finding IBD drug targets in the macrophage-fibroblast loop

**3-minute demo.** Each section is one step of the talk. Run all cells top to bottom (about 2 seconds)."""))

cells.append(md("""## 1. The question (20 s)

Crohn's inflammation is kept going by a loop between two cell types: **macrophages** release cytokines, and **fibroblasts** answer with chemokines that recruit more immune cells.

We looked for genes that are **switched on in these two cell types in inflamed tissue**."""))

cells.append(code("""from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

DATA = Path("data") if Path("data").exists() else Path("demo/data")
pd.set_option("display.float_format", lambda x: f"{x:.3g}")
GENE = "OSMR"

def highlight(df, col, values, color="#cce3fd"):
    \"\"\"Shade the rows whose `col` is in `values`.\"\"\"
    values = set(values)
    return df.style.apply(
        lambda r: [f"background-color: {color}; color: #191919; font-weight: bold" if r[col] in values else "" for _ in r],
        axis=1).format(precision=3)"""))

cells.append(md("""## 2. The data (40 s)

### 2a. DESeq2, fibroblasts: inflamed Crohn's vs healthy

Donor-level pseudobulk DESeq2 on 343 donors. A gene counts only if it is up in **both** cohorts (discovery and replication)."""))

cells.append(code("""de = pd.read_csv(DATA / "de_Fibroblasts__CD_inflamed_vs_Healthy.csv").rename(columns={"Unnamed: 0": "gene"})
ok = (de["padj"] < 0.05) & (de["log2FoldChange"] > 0) & de["replicates"] & de["exclude_reason"].isna() & ~de["stress_gene"]
up = de[ok].sort_values("std_effect", ascending=False).reset_index(drop=True)
up.insert(0, "rank", up.index + 1)
print(f"{len(de):,} genes tested in fibroblasts; {len(up)} are up in inflamed tissue in both cohorts")

cols = ["rank", "gene", "log2FoldChange", "padj", "log2FC_Discovery", "log2FC_Replication", "replicates"]
i = int(up.index[up["gene"] == GENE][0])
highlight(up.loc[max(i - 3, 0): i + 3, cols], "gene", [GENE]).format({"padj": "{:.0e}"}, precision=2).hide(axis="index")"""))

cells.append(md("""**Say:** OSMR is up in inflamed fibroblasts (log2FC 0.86, padj 2 x 10^-11), and it is up in both cohorts separately (0.75 and 0.98)."""))

cells.append(md("""### 2b. Ligand-receptor: who is talking to whom

A signal needs a sender and a receiver. We joined 4,567 known ligand-receptor pairs to the DESeq2 results and scored each pair against a permutation null. Below: macrophage ligand -> fibroblast receptor."""))

cells.append(code("""lr = pd.read_csv(DATA / "lr_pairs.csv")
n_known = int(lr["n_pairs_in_direction"].iloc[0])
print(f"{n_known:,} known pairs; {len(lr)} qualify; {int(lr['strong'].sum())} are strong "
      "(ligand up in both cohorts, receptor also up, beats the null, listed by most databases)")

m2f = lr[lr["direction"] == "mac->fib"].copy()
m2f["pair"] = m2f["ligand"] + " -> " + m2f["receptor"]
cols = ["rank_in_direction", "pair", "pair_score", "p_null", "ligand_replicated", "n_resources", "strong"]
highlight(m2f[cols].head(6), "pair", ["OSM -> IL6ST_OSMR"]).format({"pair_score": "{:.2f}"}, precision=3).hide(axis="index")"""))

cells.append(md("""**Say:** OSM -> OSMR is the 3rd strongest of 4,567 pairs (p = 0.002), and the only one of the top three that is listed by all 15 databases. Macrophages make OSM, fibroblasts carry the receptor. Nobody told the analysis about this pathway."""))

cells.append(md("""## 3. The model (40 s)

Geneformer, fine-tuned on inflamed vs uninflamed tissue **within Crohn's patients**. We delete one gene at a time in inflamed cells and measure how far the cells move toward the uninflamed state. `ko_z` compares that move with 15 random genes of matched expression."""))

cells.append(code("""ko = pd.read_csv(DATA / "ko_scores_finetuned.csv")
scored = ko[ko["ko_z"].notna()].copy()
scored["kind"] = scored["is_null"].map({True: "random gene", False: "screened gene"})
scored["cell"] = scored["cell_type"].map({"fibro": "Fibroblasts", "macro": "Macrophages"})

# the genes a written rule selected for the screen (DE or pathway footprint), best cell type per gene;
# artefact genes (FTH1, SRGN) and genes with too few expressing cells get no score
rule = pd.read_csv(DATA / "screen_genes.csv").query("source in ['de', 'progeny']")[["gene", "cell_type"]]
real = ko.merge(rule, on=["gene", "cell_type"])
real["ko_z"] = real["ko_z"].where(~real["artifact_flag"] & ~real["low_power"])
real["best_cell_type"] = real["cell_type"].map({"fibro": "Fibroblasts", "macro": "Macrophages"})
best = (real.sort_values("ko_z", ascending=False, na_position="last").drop_duplicates("gene").reset_index(drop=True))
best.insert(0, "rank", best.index + 1)
print(f"{len(best)} rule-selected genes screened")
highlight(best[["rank", "gene", "ko_z", "best_cell_type"]].head(8), "gene", [GENE]).format({"ko_z": "{:.1f}"}).hide(axis="index")"""))

cells.append(code("""summary = (scored.groupby(["cell", "kind"])["ko_z"]
           .agg(genes="size", z_above_2=lambda s: int((s > 2).sum()), highest_z="max")
           .reset_index())
summary.style.format({"highest_z": "{:.2f}"}).hide(axis="index")"""))

cells.append(code("""import numpy as np
BLUE, ORANGE, INK, MUTED = "#257de0", "#f47230", "#191919", "#666666"
rng = np.random.default_rng(0)
fig, ax = plt.subplots(figsize=(8, 4.6))
for j, cell in enumerate(["Fibroblasts", "Macrophages"]):
    for kind, color, dx in [("screened gene", BLUE, -0.16), ("random gene", ORANGE, 0.16)]:
        s = scored[(scored["cell"] == cell) & (scored["kind"] == kind)]
        x = j + dx + rng.uniform(-0.11, 0.11, len(s))
        ax.scatter(x, s["ko_z"], s=34, color=color, edgecolor="white", linewidth=0.8,
                   label=kind if j == 0 else None, zorder=3)
        if kind == "screened gene" and cell == "Fibroblasts":
            k = s["gene"].to_numpy() == GENE
            ax.annotate(f"{GENE} (z = {s['ko_z'][k].iloc[0]:.1f})", (x[k][0], s["ko_z"][k].iloc[0]),
                        xytext=(-70, 0), textcoords="offset points", ha="right", va="center", color=INK, fontsize=10,
                        arrowprops=dict(arrowstyle="-", color=MUTED, linewidth=0.8))
    n = scored[(scored["cell"] == cell) & ~scored["is_null"]]
    ax.text(j, -5.4, f"{int((n['ko_z'] > 2).sum())} of {len(n)} screened genes above 2\\n0 of 15 random genes above 2",
            ha="center", va="top", color=MUTED, fontsize=9)
ax.axhline(2, color=MUTED, linewidth=1, linestyle=(0, (4, 3)), zorder=1)
ax.text(1.47, 2.15, "z = 2", color=MUTED, fontsize=9, ha="right", va="bottom")
ax.set_xticks([0, 1], ["Fibroblasts", "Macrophages"], color=INK)
ax.set_xlim(-0.55, 1.5); ax.set_ylim(-7.5, 14)
ax.set_ylabel("knockout z (move toward uninflamed)", color=MUTED)
ax.set_title("Deleting a gene moves inflamed fibroblasts toward uninflamed; macrophages barely move",
             loc="left", fontsize=11, color=INK)
for sp in ["top", "right", "bottom"]: ax.spines[sp].set_visible(False)
ax.spines["left"].set_color("#d9d9d9"); ax.tick_params(axis="y", colors=MUTED, length=0); ax.tick_params(axis="x", length=0)
ax.grid(axis="y", color="#efefef", zorder=0)
ax.legend(frameon=False, loc="upper right", labelcolor=INK)
plt.tight_layout(); plt.show()"""))

cells.append(md("""**Say:** OSMR is 4th of 215 genes (z = 6.7). All 15 random genes stay below 2. Fibroblasts worked: 41 of 118 genes pass. **Macrophages did not: only 4 of 119.** We report that as it is, and it is why the fibroblast result is believable: the model is not saying yes to everything."""))

cells.append(md(r"""## 4. The ranking (40 s)

$$\text{Score} = H \times (0.8 + 0.4 \times A^*) + 0.3 \times A^* \times (1 - H)$$

- **H** = human genetic and clinical evidence, counted once. It leads, because genetics is the only evidence of cause.
- **A\*** = agreement of six atlas and model lines (DESeq2, ligand-receptor, two classifiers, composite list, knockout list). It moves a well-supported gene by at most 20%, and it is the only way up for a weak one."""))

cells.append(code("""ev = pd.read_csv(DATA / "Submission_2_final_evidence.csv")
ev["rank_before"] = ev["rank_anchored"].astype("Int64")
ev["lines"] = ev["lines"].fillna("none")
cols = ["rank", "gene", "H", "A_star", "S", "n_lines", "lines"]
highlight(ev[cols].head(20), "gene", [GENE]).hide(axis="index")"""))

cells.append(md("""Atlas agreement moves genes. Same human evidence, different atlas support:"""))

cells.append(code("""moved = ev[ev["gene"].isin(["ICAM1", "DHFR"])][["gene", "rank_before", "rank", "H", "A_star", "n_lines", "lines"]]
moved = moved.rename(columns={"rank": "rank_final"})
moved.style.format(precision=2).hide(axis="index")"""))

cells.append(md("""**Say:** ICAM1 is supported by four lines and rises from 81 to 27. DHFR, the methotrexate target, has strong human evidence but no atlas line, and falls from 21 to 59. It stays in the list: the atlas can reorder a proven target, not remove it."""))

cells.append(md("""## 5. Close (10 s)

OSMR, rank 20: four separate lines of evidence point to the same gene."""))

cells.append(code("""o_de = up[up["gene"] == GENE].iloc[0]
o_lr = m2f[m2f["pair"] == "OSM -> IL6ST_OSMR"].iloc[0]
o_ko = best[best["gene"] == GENE].iloc[0]
o_ev = ev[ev["gene"] == GENE].iloc[0]
pd.DataFrame([
    ("Human genetics", f"Open Targets genetic score {o_ev['c_genetics']:.2f}"),
    ("DESeq2", f"up in inflamed fibroblasts, log2FC {o_de['log2FoldChange']:.2f}, padj {o_de['padj']:.0e}, both cohorts"),
    ("Ligand-receptor", f"OSM -> OSMR is {int(o_lr['rank_in_direction'])}rd of {n_known:,} pairs, p = {o_lr['p_null']:.3f}"),
    ("Knockout", f"z = {o_ko['ko_z']:.1f}, {int(o_ko['rank'])}th of {len(best)} genes"),
    ("Drug", f"{str(o_ev['drug']).title()} ({str(o_ev['stage']).title()})"),
    ("Final rank", f"#{int(o_ev['rank'])} of 100"),
], columns=["Evidence", GENE]).style.hide(axis="index").set_properties(**{"text-align": "left"})"""))

nb = nbf.v4.new_notebook(cells=cells, metadata={
    "kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"}})
out = Path(__file__).resolve().parent / "demo.ipynb"
nbf.write(nb, out)
print("wrote", out)
