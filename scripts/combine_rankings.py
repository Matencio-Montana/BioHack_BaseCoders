"""Part 2: combine the five input rankings into one IBD target list, and validate it.

Run scripts/prior_ibd.py first (it writes the prior used here).

Inputs
  prior    results/combined/prior_ibd/prior_targets_ibd.csv   Open Targets + Amass prior (v2, mis-links removed)
  de       results/pseudobulk/baseline_ranked_all.csv         pseudobulk DESeq2, sig-up & replicating (1,490)
  fm_ko    results/combined/inputs/model_top100.csv           Geneformer knockout screen on DE candidates, top 100
  readme2  results/combined/inputs/geneformer_top100.csv      composite submission (readme-2.md), top 100
  v1       results/combined/inputs/submission_v1_Montana.csv  submission v1 (= prior (+) DE), top 100

Method: weighted reciprocal rank fusion (RRF)
  score(g) = sum_i w_i / (K + rank_i(g)); a list where g is absent contributes 0
  (absent from a top-N list = "no vote", not "worst rank").

Weights, from Part 1 (independence), NOT from recall of known targets:
  prior   1.00  the only genetic/clinical evidence; independent of the atlas
  de      0.40  independent of the prior (Spearman 0.18), but association only
  readme2 0.25  composite: ~45% of its score is Open Targets (= prior source), ~33% DE on the same
                atlas; weight ~ the share that is new (fine-tuned Geneformer boost, monocyte DE,
                specificity, druggability: ~22%)
  fm_ko   0.15  the only pure foundation-model line, but it meets the noise criteria (Spearman
                0.03 with prior, -0.09 with DE on its own DE-derived pool; no known IBD targets;
                housekeeping genes at the top): tie-breaker weight
  v1      0.00  a direct function of prior + DE (Spearman 0.75 with prior): would double-count

Corroboration rule (disagreement)
  One strong KNOWLEDGE line is enough (prior rank <= PRIOR_SUPPORT_MAX).
  Without it, a gene needs two independent atlas analyses:
    family A = DE or fm_ko (fm_ko's gene pool is DE candidates, so they are not independent)
    family B = readme2 (separate DE implementation + fine-tuned model)
  Genes failing this are flagged `single_data_line` and kept out of the top 100.

Exclusions (every list, before fusion)
  prior exclude_reason (co-medication classes, supplements, NSAID/COX);
  never-targets (mito, ribo, Ig, Hb, unannotated loci, non-coding RNA genes);
  dissociation-stress genes (no DE credit; excluded unless IBD genetics >= 0.5).

Optional steps (both OFF by default; without them the script gives Submission_1.csv exactly)
  --ml-tail         ML tie-breakers for ranks 61-100. Input: ml_data_score.csv, a cross-validated
                    classifier trained on single-cell features only (scripts/ml_score/; every gene is
                    scored by models that never saw its label). Two extra lines join the fusion at
                    weight 0.25 each, ONLY to choose and order ranks 61-100:
                      ml  = top 10% ML genes that also have prior support (prior rank <= PRIOR_SUPPORT_MAX)
                      exp = top 10% ML genes with experimental evidence (literature >= 0.9 or animal >= 0.7)
                    Ranks 1-KEEP_HEAD are never changed. Phase 3+/approved targets (clinical >= 0.8)
                    already in ranks 61-100 are never dropped.
  --approved-first  move approved-drug targets (clinical >= 0.9) to the top; order otherwise unchanged.
  With either flag the outputs go to their own folder (results/combined/ml_tail/,
  ml_tail_approved_first/ or approved_first/), so results/combined/combined_all.csv, which
  scripts/ligand_receptor.py reads to order its additions, is never overwritten.

Outputs (results/combined/)
  combined_top100.csv   rank,gene (submission format)
  combined_all.csv      every gene: each list's rank, flags, prior score, RRF score, combined rank
  validation.md         exclusions, corroboration, leave-one-out, weight sensitivity, recall
"""
import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
RES = REPO / "results"
OUT = RES / "combined"
INP = OUT / "inputs"

K = 60
WEIGHTS = {"prior": 1.0, "de": 0.4, "readme2": 0.25, "fm_ko": 0.15, "v1": 0.0}
PRIOR_SUPPORT_MAX = 1000
N_TOP = 100
N_DRAWS = 1000
SEED = 0
GATE = None   # set of allowed genes when --de-gate is used (None = no gate)

# ---- optional steps (--ml-tail, --approved-first): tie-breakers for the lower ranks, approved targets first
KEEP_HEAD = 60                               # ranks 1-60 come from the original fusion, untouched
ML_TAIL_WEIGHTS = {"ml": 0.25, "exp": 0.25}  # extra lines, used only to choose/order ranks 61-100
TAIL_WEIGHTS = {}                            # = ML_TAIL_WEIGHTS when --ml-tail is given
ML_MIN_PCT = 0.90                            # a gene needs a top-10% ML score to be on those lines
EXP_MIN_LIT, EXP_MIN_ANIMAL = 0.9, 0.7       # "experimental evidence" thresholds for the exp line
PROTECT_CLIN = 0.8                           # Phase 3+/approved targets in ranks 61-100 always stay
APPROVED_FIRST = False                       # True with --approved-first: approved-drug targets at the top
APPROVED_CLIN = 0.9
CLIN = {}                                    # symbol -> c_clinical, filled by load()

CD_APPROVED = ["TNF", "IL12B", "IL23A", "ITGA4", "ITGB7", "JAK1", "NR3C1", "DHFR"]
UC_APPROVED = ["S1PR1", "S1PR5"]
CD_RISK = ["NOD2", "ATG16L1", "IRGM", "IL23R", "TNFSF15"]
NEVER = re.compile(
    r"^MT-|^(RPL|RPS|MRPL|MRPS)\d|^RPLP\d$|^(IG[HKL][VDJC]|IGH[AGMDE]P?\d*$|JCHAIN$)"
    r"|^HB[ABDEGMQZ]\d?$|^(A[CLP]\d{6}\.\d+|LINC\d+|.*-AS\d)$"
    r"|^MIR\d+.*HG$|^SNHG\d+$|^(NEAT1|MALAT1|PVT1|XIST)$")   # non-coding RNA genes


# ----------------------------------------------------------------- inputs
def ml_score_file():
    """results/ is not in git, so the tracked copy in 'top 100s/' is the fallback."""
    f = INP / "ml_data_score.csv"
    return f if f.exists() else REPO / "top 100s" / "ml_data_score.csv"


def raw_inputs():
    pr = pd.read_csv(RES / "combined/prior_ibd/prior_targets_ibd.csv", index_col="symbol")
    de = pd.read_csv(RES / "pseudobulk/baseline_ranked_all.csv").sort_values("rank")
    lists = {"prior": pr.sort_values("score", ascending=False).index.tolist(), "de": de.gene.tolist()}
    for n, f in [("fm_ko", "model_top100.csv"), ("readme2", "geneformer_top100.csv"),
                 ("v1", "submission_v1_Montana.csv")]:
        lists[n] = pd.read_csv(INP / f).sort_values("rank").gene.tolist()
    # two tie-breaker lines built from the ML data score (weight 0 in the main fusion)
    if TAIL_WEIGHTS:
        ml = pd.read_csv(ml_score_file()).drop_duplicates("gene").set_index("gene")["ml_score_pct"]
        top_ml = ml[ml >= ML_MIN_PCT].sort_values(ascending=False)
        sup = set(lists["prior"][:PRIOR_SUPPORT_MAX])
        lit, ani = pr["c_literature"].fillna(0).to_dict(), pr["c_animal"].fillna(0).to_dict()
        lists["ml"] = [g for g in top_ml.index if g in sup]
        lists["exp"] = [g for g in top_ml.index
                        if lit.get(g, 0) >= EXP_MIN_LIT or ani.get(g, 0) >= EXP_MIN_ANIMAL]
    return lists, pr, de


def exclusions(lists, pr, de):
    excl = pr["exclude_reason"].dropna().to_dict()
    gen = pr["c_genetics"].to_dict()
    stress = set(de.loc[de["stress_gene"], "gene"])
    for g in set().union(*lists.values()):
        if g in excl:
            continue
        if NEVER.match(g):
            excl[g] = "never-target pattern (mito/ribo/Ig/Hb/unannotated/ncRNA)"
        elif g in stress and gen.get(g, 0) < 0.5:
            excl[g] = "dissociation-stress gene"
    return excl, stress


def as_ranks(genes, drop=()):
    genes = [g for g in dict.fromkeys(genes) if g not in drop]
    return pd.Series(np.arange(1, len(genes) + 1), index=genes, dtype=float)


def load():
    lists, pr, de = raw_inputs()
    excl, stress = exclusions(lists, pr, de)
    R = {n: as_ranks(g, excl) for n, g in lists.items()}
    R["de"] = as_ranks([g for g in lists["de"] if g not in stress], excl)   # stress: no DE credit
    R_raw = {n: as_ranks(g) for n, g in lists.items()}
    CLIN.update(pr["c_clinical"].fillna(0).to_dict())   # used by final_order()
    return R, R_raw, excl, pr


# ----------------------------------------------------------------- method + rules
def rrf(R, w, k=K):
    s = pd.Series(dtype=float)
    for n, r in R.items():
        if w.get(n, 0) > 0:
            s = s.add(w[n] / (k + r), fill_value=0)
    return s


def support_table(R):
    genes = sorted(set().union(*[R[n].index for n in R]))
    t = pd.DataFrame({f"rank_{n}": R[n].reindex(genes) for n in R}, index=genes)
    fam_a = t["rank_de"].notna() | t["rank_fm_ko"].notna()
    fam_b = t["rank_readme2"].notna()
    t["n_atlas_families"] = fam_a.astype(int) + fam_b.astype(int)
    t["prior_support"] = t["rank_prior"] <= PRIOR_SUPPORT_MAX
    t["single_data_line"] = ~t["prior_support"] & (t["n_atlas_families"] < 2)
    return t


def de_gate_genes():
    """Genes significantly UP (padj < 0.05, log2FC > 0) in inflamed CD vs healthy in at least one
    fibroblast / macrophage group of the pseudobulk DESeq2 (any replication status).
    Dissociation-stress genes (DE pipeline's `stress_gene` flag) do not pass: their DE signal is
    a tissue-handling artefact, the same reason they get no DE credit in the fusion."""
    s = pd.read_csv(RES / "pseudobulk/de_gene_summary.csv", index_col="gene")
    stress = s["stress_gene"].astype(str).str.lower().isin(["true", "1"])
    return set(s.index[(s["n_groups_sig_up"] > 0) & ~stress])


def ordered(score, t):
    """Sort by RRF score; single_data_line genes (and, with --de-gate, genes outside the gate)
    go below everything else."""
    flag = t["single_data_line"].reindex(score.index).astype("boolean").fillna(True).astype(bool)
    if GATE is not None:
        flag = flag | ~score.index.isin(list(GATE))
    df = pd.DataFrame({"score": score, "flag": flag})
    return df.sort_values(["flag", "score"], ascending=[True, False]).index.tolist()


def final_order(R, w, t, k=K, n=N_TOP):
    """Fusion order, then (only if switched on):
    1. ranks KEEP_HEAD+1..n are re-chosen with the tie-breaker lines added (TAIL_WEIGHTS);
       Phase 3+/approved targets already there are kept;
    2. approved-drug targets are moved to the top (order otherwise unchanged)."""
    order = ordered(rrf(R, w, k), t)
    if TAIL_WEIGHTS:
        head = order[:KEEP_HEAD]
        in_head = set(head)
        cands = [g for g in ordered(rrf(R, {**w, **TAIL_WEIGHTS}, k), t) if g not in in_head]
        keep = {g for g in order[KEEP_HEAD:n] if CLIN.get(g, 0) >= PROTECT_CLIN}
        fill = [g for g in cands if g not in keep][:n - KEEP_HEAD - len(keep)]
        chosen = keep | set(fill)
        order = head + [g for g in cands if g in chosen] + [g for g in cands if g not in chosen]
    if APPROVED_FIRST:
        order = sorted(order[:n], key=lambda g: -int(CLIN.get(g, 0) >= APPROVED_CLIN)) + order[n:]
    return order


def top(R, w, t, k=K, n=N_TOP):
    return final_order(R, w, t, k, n)[:n]


# ----------------------------------------------------------------- validation helpers
def kegg_genes():
    """Gene symbols from the KEGG flat file's GENE section ('  <entrez>  SYMBOL; description')."""
    genes, in_gene = [], False
    for line in (RES / "reference/kegg_hsa05321.txt").read_text().splitlines():
        if line.startswith("GENE"):
            in_gene, line = True, line[4:]
        elif line[:1].strip():
            in_gene = False
        if in_gene:
            m = re.match(r"\s*\d+\s+([A-Za-z0-9-]+);", line)
            if m:
                genes.append(m.group(1))
    return genes


def recall(lst, ref, cut):
    return sum(g in set(lst[:cut]) for g in ref)


def main():
    global GATE, OUT, APPROVED_FIRST, TAIL_WEIGHTS
    ap = argparse.ArgumentParser()
    ap.add_argument("--ml-tail", action="store_true",
                    help="ML tie-breakers for ranks 61-100; outputs go to results/combined/ml_tail/")
    ap.add_argument("--approved-first", action="store_true",
                    help="move approved-drug targets (clinical >= 0.9) to the top")
    ap.add_argument("--de-gate", action="store_true",
                    help="only genes significantly up in inflamed focus cells may enter the top 100; "
                         "outputs go to results/combined/de_gated/")
    args = ap.parse_args()
    if args.de_gate:
        GATE = de_gate_genes()
        OUT = OUT / "de_gated"
        OUT.mkdir(parents=True, exist_ok=True)
    if args.ml_tail:
        TAIL_WEIGHTS = dict(ML_TAIL_WEIGHTS)
    APPROVED_FIRST = args.approved_first
    if TAIL_WEIGHTS or APPROVED_FIRST:
        # own folder: results/combined/combined_all.csv (read by ligand_receptor.py) is never overwritten
        OUT = OUT / "_".join((["ml_tail"] if TAIL_WEIGHTS else []) + (["approved_first"] if APPROVED_FIRST else []))
        OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    R, R_raw, excl, pr = load()
    t = support_table(R)
    score = rrf(R, WEIGHTS)
    order = final_order(R, WEIGHTS, t)
    top_main = order[:N_TOP]
    L = ["# Part 2 validation: weighted reciprocal rank fusion (IBD)"
         + (" with DE gate (sig. up in inflamed focus cells)" if GATE is not None else ""), "",
         "Weights: " + ", ".join(f"{n} {w}" for n, w in WEIGHTS.items()) + f"; K = {K}", ""]
    if TAIL_WEIGHTS or APPROVED_FIRST:
        L += [f"Tie-breakers for ranks {KEEP_HEAD + 1}-{N_TOP}: {TAIL_WEIGHTS or 'none'}; "
              f"approved-drug targets first: {APPROVED_FIRST}", ""]

    # --- excluded genes that the fusion would otherwise put in the top 100
    t_raw = support_table(R_raw)
    top_raw = top(R_raw, WEIGHTS, t_raw)
    L += ["## Excluded genes the fusion would otherwise put in the top 100", "",
          "| would-be rank | gene | reason |", "|---|---|---|"]
    L += [f"| {i + 1} | {g} | {excl[g]} |" for i, g in enumerate(top_raw) if g in excl]

    # --- corroboration
    unfiltered = score.sort_values(ascending=False).index[:150]
    held = [f"{g} (#{i + 1})" for i, g in enumerate(unfiltered) if t.at[g, "single_data_line"]]
    sel = t.loc[top_main]
    L += ["", "## Corroboration rule", "",
          f"- held back (unfiltered rank in the top 150; no prior support; one atlas family): {', '.join(held) or 'none'}",
          f"- top 100 with prior support (prior rank <= {PRIOR_SUPPORT_MAX}): {int(sel.prior_support.sum())}",
          f"- top 100 with >= 1 atlas list (DE, fm_ko or readme2): {int((sel.n_atlas_families >= 1).sum())}",
          f"- top 100 in DE list: {int(sel.rank_de.notna().sum())}; in fm_ko: {int(sel.rank_fm_ko.notna().sum())}; "
          f"in readme2: {int(sel.rank_readme2.notna().sum())}",
          f"- data-led top-100 genes (no prior support): {', '.join(sel.index[~sel.prior_support]) or 'none'}"]

    # --- leave one ranking out + K
    L += ["", "## Leave-one-ranking-out", "", "| change | top-100 genes changed |", "|---|---|"]
    for n in [n for n in WEIGHTS if WEIGHTS[n] > 0]:
        L.append(f"| drop {n} | {N_TOP - len(set(top(R, dict(WEIGHTS, **{n: 0.0}), t)) & set(top_main))} |")
    L.append(f"| add v1 at w=0.25 | {N_TOP - len(set(top(R, dict(WEIGHTS, v1=0.25), t)) & set(top_main))} |")
    for k in (20, 100):
        L.append(f"| K={k} instead of {K} | {N_TOP - len(set(top(R, WEIGHTS, t, k=k)) & set(top_main))} |")

    # --- weight sensitivity
    active = [n for n in WEIGHTS if WEIGHTS[n] > 0]

    def draws(fn):
        ov, freq = [], pd.Series(0.0, index=t.index)
        for _ in range(N_DRAWS):
            tp = top(R, fn(), t)
            ov.append(len(set(tp) & set(top_main)))
            freq[tp] += 1
        return np.array(ov), freq / N_DRAWS
    ov_u, _ = draws(lambda: {n: rng.uniform(0, 1) for n in active})
    ov_l, fr_l = draws(lambda: {n: WEIGHTS[n] * rng.uniform(0.5, 1.5) for n in active})
    stab = fr_l.reindex(top_main)
    L += ["", f"## Weight sensitivity ({N_DRAWS} draws each)", "",
          f"- fully random weights, each U(0,1): median top-100 overlap {np.median(ov_u):.0f} "
          f"(5th pct {np.percentile(ov_u, 5):.0f}, min {ov_u.min()})",
          f"- local, each weight x U(0.5, 1.5): median {np.median(ov_l):.0f} "
          f"(5th pct {np.percentile(ov_l, 5):.0f}, min {ov_l.min()})",
          f"- stable core (top 100 in >= 95% of local draws): {int((stab >= 0.95).sum())} of 100",
          "- least stable top-100 genes (local draws): "
          + ", ".join(f"{g} {stab[g]:.0%}" for g in stab.sort_values().index[:10])]

    # --- recall (partly circular)
    refs = {"CD-approved (8)": CD_APPROVED, "UC-approved S1PR (2)": UC_APPROVED, "CD risk (5)": CD_RISK,
            "KEGG hsa05321": kegg_genes()}
    ref_file = REPO / "data/reference_ibd_targets.txt"
    if ref_file.exists():
        refs["reference_ibd_targets"] = [l.strip() for l in ref_file.read_text().split() if l.strip()]
    lists = {"combined (RRF)": top_main, "prior": R["prior"].index[:N_TOP].tolist(),
             "DE baseline": pd.read_csv(RES / "pseudobulk/baseline_top100.csv").gene.tolist(),
             **{n: R_raw[n].index[:N_TOP].tolist() for n in ("fm_ko", "readme2", "v1")}}
    L += ["", "## Recall (PARTLY CIRCULAR: the prior uses the same drug and genetic evidence)", "",
          "| list | " + " | ".join(f"{r} @20 | @100" for r in refs) + " |", "|---|" + "---|---|" * len(refs)]
    for name, lst in lists.items():
        L.append(f"| {name} | " + " | ".join(f"{recall(lst, ref, 20)}/{len(ref)} | {recall(lst, ref, 100)}/{len(ref)}"
                                             for ref in refs.values()) + " |")
    if not ref_file.exists():
        L.append("\ndata/reference_ibd_targets.txt not found: that recall check was skipped.")
    pos = {g: order.index(g) + 1 if g in order else "excluded/absent" for g in CD_APPROVED + UC_APPROVED + CD_RISK}
    L += ["", "Positions in the combined ranking: " + ", ".join(f"{g} {p}" for g, p in pos.items())]

    # --- outputs
    allg = sorted(set(t.index) | (set(excl) & set().union(*[R_raw[n].index for n in R_raw])))
    out = t.reindex(allg)
    for n in R_raw:   # input ranks before exclusions, for transparency
        out[f"input_rank_{n}"] = R_raw[n].reindex(allg)
    out["exclude_reason"] = pd.Series(excl).reindex(allg)
    out["prior_score"] = pr["score"].reindex(allg)
    out["score_rrf"] = score.reindex(allg)
    if GATE is not None:
        out["passes_de_gate"] = out.index.isin(list(GATE))
    out["combined_rank"] = pd.Series({g: i + 1 for i, g in enumerate(order)}).reindex(allg)
    out.index.name = "gene"
    out.sort_values(["combined_rank", "prior_score"], ascending=[True, False]).to_csv(OUT / "combined_all.csv")
    pd.DataFrame({"rank": range(1, N_TOP + 1), "gene": top_main}).to_csv(OUT / "combined_top100.csv", index=False)
    (OUT / "validation.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))
    print("\nTOP 100:\n" + ", ".join(f"{i + 1} {g}" for i, g in enumerate(top_main)))


if __name__ == "__main__":
    main()
