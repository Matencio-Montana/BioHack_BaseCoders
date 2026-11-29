"""Macrophage <-> fibroblast ligand-receptor (LR) support, joined onto the existing pseudobulk DE.

This is a table join, not a LIANA run: a public list of known ligand-receptor pairs (LIANA
"consensus" resource) is joined to the donor-level DESeq2 results we already have.

Run scripts/expression_filter.py first (it writes the detection table and the filter decisions).

A pair QUALIFIES in a direction (sender -> receiver; macrophages -> fibroblasts or the reverse) if
  - the ligand is significantly up (padj < 0.05, log2FC > 0) in the inflamed sender cells, and
  - the receptor is detected in >= MIN_DET_PCT % of inflamed receiver cells.
  Multi-subunit ligands / receptors are scored by their weakest subunit.
  pair_score = ligand standardised effect + receptor standardised effect (only if the receptor is
               also significantly up in the receiver; otherwise + 0)
The macrophage side uses the best of the pooled and subtype contrasts: for signalling, what matters
is how much ligand all macrophages supply, whether that comes from induction or from a shift in mix.

Null: DE results are shuffled between genes with similar detection (deciles, per side), N_PERM
times. A pair is SUPPORTED if it qualifies and its score beats the null (empirical p < 0.05).
A supported pair is STRONG (the OSM -> OSMR pattern) if, in addition,
  - the receptor is itself significantly up in the receiver (both sides induced),
  - the ligand's induction replicates in both cohorts, and
  - the pair is listed by a majority of the independent source databases (>= MIN_RESOURCES of 15).

A gene may be ADDED to the list on LR evidence only if all of these hold:
  it is in a STRONG pair; it is itself significantly up AND replicated in both cohorts on its side;
  the induction is specific to inflammation (not seen in uninflamed CD); it is detected in
  >= MIN_DET_PCT % of its inflamed cells; it is not an excluded / stress gene; and its level in its
  cell type is >= CONTAM_X times the ambient-RNA floor of that cell type.

Order of operations for the list (nothing in the existing ranking is reordered):
  1. Remove the genes the expression filter rejected (its own decision, made before this script).
  2. Fill the freed slots with the top eligible LR genes. "Top" is set by --order:
       ranking   (default) eligible LR genes in the order of the existing combined ranking, so LR
                 promotes genes that were already closest to the list
       lr_score  eligible LR genes by pair score alone; this admits genes the existing
                 corroboration rule held back (no human evidence, one atlas line)
  3. By default LR adds exactly as many genes as the filter freed, so no gene of the existing
     ranking is displaced. Only if --max-add is set above that do extra LR genes replace the bottom
     of the list. The top 20 are never touched.
  4. If there are fewer, the remaining slots go to the next eligible genes of the existing ranking.
  New genes are placed at the bottom of the list. LR is never used as a filter.

Outputs (results/lr/; nothing existing is overwritten):
  lr_pairs.csv          every qualifying pair, both directions, with scores and empirical p
  lr_gene_support.csv   per gene: best supported pair and every eligibility check
  lr_controls.md        positive controls, null, cohort agreement
  Submission_LR_<tag>.csv   rank,gene: the filtered + filled list
  changes_<tag>.md          what left, what entered, and why
"""
import argparse
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parent))
import expression_filter as ef  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
RES = REPO / "results"
PB = RES / "pseudobulk"
OUT = RES / "lr"

PADJ = 0.05
MIN_DET_PCT = 10.0
N_PERM = 500
P_NULL = 0.05
CONTAM_X = 3.0          # new genes only: level in their cell type vs the ambient-RNA floor
MIN_RESOURCES = 8       # of the 15 source databases behind the consensus table (a majority)
MAC_CONTAM_MARKERS = ["CD3E", "CD3D", "CD2", "TRAC", "JCHAIN", "IGKC", "CD79A", "MS4A1", "EPCAM"]
SPECIFIC_FRAC = 0.5      # inflamed effect must exceed the uninflamed effect by >= this share of itself
PROTECT_TOP = 20
SEED = 0
SIDES = {"fib": ["Fibroblasts"],
         "mac": ["Macrophages_all", "Macrophages_CD163_hi", "Macrophages_CD163_lo", "Macrophages_ITGA4"]}
DET_COLS = {"fib": ["pct_infl__Fibroblasts"],
            "mac": ["pct_infl__Macrophages_CD163_hi", "pct_infl__Macrophages_CD163_lo",
                    "pct_infl__Macrophages_ITGA4", "pct_infl__Macrophages_CCL3_4"]}
DIRECTIONS = [("mac", "fib"), ("fib", "mac")]
CONTROLS = [("mac", "fib", "OSM", "OSMR"), ("mac", "fib", "TNF", "TNFRSF1A"), ("mac", "fib", "IL1B", "IL1R1"),
            ("mac", "fib", "IL6", "IL6ST"), ("fib", "mac", "CCL2", "CCR2")]
NEVER = re.compile(   # same never-target pattern as scripts/combine_rankings.py
    r"^MT-|^(RPL|RPS|MRPL|MRPS)\d|^RPLP\d$|^(IG[HKL][VDJC]|IGH[AGMDE]P?\d*$|JCHAIN$)"
    r"|^HB[ABDEGMQZ]\d?$|^(A[CLP]\d{6}\.\d+|LINC\d+|.*-AS\d)$"
    r"|^MIR\d+.*HG$|^SNHG\d+$|^(NEAT1|MALAT1|PVT1|XIST)$")


# ----------------------------------------------------------------- per-gene DE summary per side
def side_stats(side):
    """One row per gene: its best significant-up contrast on this side (replicated ones first)."""
    frames = []
    for grp in SIDES[side]:
        d = pd.read_csv(PB / f"de_{grp}__CD_inflamed_vs_Healthy.csv", index_col=0)
        u = pd.read_csv(PB / f"de_{grp}__CD_uninflamed_vs_Healthy.csv", index_col=0)
        ok = d["exclude_reason"].fillna("").eq("") & ~d["stress_gene"].astype(str).str.lower().eq("true")
        f = pd.DataFrame({
            "group": grp, "lfc": d["log2FoldChange"], "padj": d["padj"], "std_effect": d["std_effect"],
            "replicated": d["replicates"].astype(str).str.lower().eq("true"),
            "lfc_disc": d["log2FC_Discovery"], "lfc_rep": d["log2FC_Replication"],
            "lfc_uninfl": u["log2FoldChange"].reindex(d.index), "flag_ok": ok})
        f["sig_up"] = (f["padj"] < PADJ) & (f["lfc"] > 0) & f["flag_ok"]
        frames.append(f.rename_axis("gene").reset_index())
    a = pd.concat(frames)
    a = a.sort_values(["sig_up", "replicated", "std_effect"], ascending=False).drop_duplicates("gene").set_index("gene")
    a["eff"] = np.where(a["sig_up"], a["std_effect"], 0.0)
    a["replicated"] = a["replicated"] & a["sig_up"]
    # specific to inflammation: effect in inflamed clearly larger than in uninflamed CD (both vs healthy)
    a["infl_specific"] = (a["lfc"] - a["lfc_uninfl"].fillna(0)) >= SPECIFIC_FRAC * a["lfc"]
    return a


# ----------------------------------------------------------------- pairs
def load_pairs(atlas_genes):
    full = pd.read_csv(OUT / "resource/omni_resource.csv", index_col=0)
    # how many independent source databases list each ligand-receptor link (counted per subunit,
    # because the databases write complexes differently)
    src = full[~full["resource"].isin(["consensus", "mouseconsensus"])]
    links = {(a, b, res) for s, t, res in zip(src["source_genesymbol"], src["target_genesymbol"], src["resource"])
             for a in str(s).split("_") for b in str(t).split("_")}
    n_links = pd.DataFrame(sorted(links), columns=["l", "r", "res"]).groupby(["l", "r"])["res"].nunique()
    r = full[full["resource"] == "consensus"][["source_genesymbol", "target_genesymbol"]].drop_duplicates()
    r.columns = ["ligand", "receptor"]
    r["lig_sub"] = r["ligand"].str.split("_")
    r["rec_sub"] = r["receptor"].str.split("_")
    known = set(atlas_genes)
    r = r[r["lig_sub"].map(lambda s: all(g in known for g in s)) & r["rec_sub"].map(lambda s: all(g in known for g in s))]
    r["n_resources"] = [max(int(n_links.get((a, b), 0)) for a in ls for b in rs)
                        for ls, rs in zip(r["lig_sub"], r["rec_sub"])]
    return r.reset_index(drop=True)


class Scorer:
    """Vectorised pair scoring, so the permutation null is fast."""

    def __init__(self, pairs, genes):
        self.n = len(pairs)
        gi = pd.Series(np.arange(len(genes)), index=genes)
        self.lp = np.repeat(np.arange(self.n), pairs["lig_sub"].map(len))
        self.lg = gi[[g for s in pairs["lig_sub"] for g in s]].to_numpy()
        self.rp = np.repeat(np.arange(self.n), pairs["rec_sub"].map(len))
        self.rg = gi[[g for s in pairs["rec_sub"] for g in s]].to_numpy()

    def _agg(self, idx, vals, fn, init):
        out = np.full(self.n, init, dtype=float)
        fn.at(out, idx, vals)
        return out

    def score(self, eff_s, eff_r, det_r):
        lig = self._agg(self.lp, eff_s[self.lg], np.minimum, np.inf)       # weakest ligand subunit
        det = self._agg(self.rp, det_r[self.rg], np.minimum, np.inf)       # weakest receptor subunit
        bonus = self._agg(self.rp, eff_r[self.rg], np.maximum, 0.0)        # receptor induction (if any)
        qual = (lig > 0) & (det >= MIN_DET_PCT)
        return np.where(qual, lig + bonus, 0.0), qual, lig, det, bonus


def shuffle_within_bins(eff, bins, rng):
    out = eff.copy()
    for b in np.unique(bins):
        m = np.flatnonzero(bins == b)
        out[m] = eff[rng.permutation(m)]
    return out


# ----------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--list", default=str(RES / "combined/Submission_1.csv"))
    ap.add_argument("--max-add", type=int, default=None,
                    help="cap on LR-led additions (default: the number of slots the filter freed)")
    ap.add_argument("--family-rule", action="store_true", help="passed to the expression filter")
    ap.add_argument("--tag", default=None, help="suffix of the output files (default: by_<order>)")
    ap.add_argument("--order", choices=["ranking", "lr_score"], default="ranking",
                    help="which eligible LR genes go first (see module docstring)")
    args = ap.parse_args()
    rng = np.random.default_rng(SEED)

    det = pd.read_csv(RES / "expression_filter/detection.csv", index_col="gene")
    allc = pd.read_csv(RES / "combined/combined_all.csv", index_col="gene")
    prior = pd.read_csv(RES / "combined/prior_ibd/prior_targets_ibd.csv", index_col="symbol")
    s1 = pd.read_csv(args.list).sort_values("rank")["gene"].tolist()
    info = ef.clinical_info()
    dec = ef.decide(s1, det, prior, info, args.family_rule)
    tag = args.tag or f"by_{args.order}"
    genes = det.index
    pairs = load_pairs(genes)
    sc = Scorer(pairs, genes)

    st = {s: side_stats(s) for s in SIDES}
    eff = {s: st[s]["eff"].reindex(genes).fillna(0.0).to_numpy() for s in SIDES}
    dpc = {s: det[DET_COLS[s]].max(axis=1).to_numpy() for s in SIDES}
    bins = {}
    for s in SIDES:   # shuffle only among genes tested on that side, within detection deciles
        tested = genes.isin(st[s].index)
        q = pd.qcut(pd.Series(dpc[s][tested]).rank(method="first"), 10, labels=False).to_numpy()
        b = np.full(len(genes), -1)
        b[tested] = q
        bins[s] = b

    rows, ctrl_lines = [], []
    for snd, rcv in DIRECTIONS:
        obs, qual, lig, dmin, bonus = sc.score(eff[snd], eff[rcv], dpc[rcv])
        ge = np.zeros(sc.n)
        for _ in range(N_PERM):
            null, *_ = sc.score(shuffle_within_bins(eff[snd], bins[snd], rng),
                                shuffle_within_bins(eff[rcv], bins[rcv], rng), dpc[rcv])
            ge += null >= obs
        p = (1 + ge) / (1 + N_PERM)
        d = pairs[["ligand", "receptor", "n_resources"]].copy()
        d["direction"] = f"{snd}->{rcv}"
        d["sender"], d["receiver"] = snd, rcv
        d["pair_score"], d["qualifies"], d["p_null"] = obs, qual, np.where(qual, p, np.nan)
        d["ligand_effect"], d["receptor_min_det_pct"], d["receptor_effect_if_up"] = lig, dmin, bonus
        lg_first = pairs["lig_sub"].str[0]
        d["ligand_group"] = st[snd]["group"].reindex(lg_first).to_numpy()
        d["ligand_replicated"] = [all(bool(st[snd]["replicated"].get(g, False)) for g in s) for s in pairs["lig_sub"]]
        # cohort agreement: the same score built from each cohort's own fold changes
        for coh in ("disc", "rep"):
            l = np.array([np.mean([st[snd][f"lfc_{coh}"].get(g, np.nan) for g in s]) for s in pairs["lig_sub"]])
            r = np.array([np.nanmax([st[rcv][f"lfc_{coh}"].get(g, np.nan) if st[rcv]["sig_up"].get(g, False) else 0.0
                                     for g in s]) for s in pairs["rec_sub"]])
            d[f"score_{coh}"] = l + r
        d["supported"] = d["qualifies"] & (d["p_null"] < P_NULL)
        d["strong"] = (d["supported"] & (d["receptor_effect_if_up"] > 0) & d["ligand_replicated"]
                       & (d["n_resources"] >= MIN_RESOURCES))
        d["rank_in_direction"] = d["pair_score"].rank(ascending=False, method="min")
        rows.append(d)

        q = d[d["qualifies"]]
        rho = spearmanr(q["score_disc"], q["score_rep"], nan_policy="omit").statistic
        ctrl_lines.append(f"- **{snd} -> {rcv}**: {len(d):,} known pairs measured; {int(qual.sum())} qualify; "
                          f"{int(d['supported'].sum())} beat the null (p < {P_NULL}); {int(d['strong'].sum())} are strong "
                          f"(both sides induced, ligand replicated, >= {MIN_RESOURCES} of 15 databases). Cohort agreement of pair "
                          f"scores (Discovery vs Replication, Spearman): {rho:.2f}.")
    allp = pd.concat(rows, ignore_index=True)

    # positive controls
    ctrl_tab = ["| direction | ligand | receptor | qualifies | score | rank (of pairs in that direction) | top % | p vs null | ligand replicated | receptor induced | databases (of 15) | strong |",
                "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for snd, rcv, lg, rc in CONTROLS:
        m = allp[(allp["sender"] == snd) & (allp["ligand"] == lg)
                 & allp["receptor"].str.split("_").map(lambda s: rc in s)]
        if m.empty:
            ctrl_tab.append(f"| {snd}->{rcv} | {lg} | {rc} | not in the pair table | | | | | | | | |")
            continue
        b = m.sort_values("pair_score", ascending=False).iloc[0]
        n_dir = int((allp["sender"] == snd).sum())
        ctrl_tab.append(f"| {snd}->{rcv} | {lg} | {b['receptor']} | {'yes' if b['qualifies'] else 'no'} | "
                        f"{b['pair_score']:.2f} | {int(b['rank_in_direction'])} of {n_dir} | "
                        f"{100 * b['rank_in_direction'] / n_dir:.1f}% | "
                        f"{'' if pd.isna(b['p_null']) else format(b['p_null'], '.3f')} | "
                        f"{'yes' if b['ligand_replicated'] else 'no'} | "
                        f"{'yes' if b['receptor_effect_if_up'] > 0 else 'no'} | {int(b['n_resources'])} | "
                        f"{'yes' if b['strong'] else 'no'} |")

    qualp = allp[allp["qualifies"]].sort_values("pair_score", ascending=False)
    OUT.mkdir(parents=True, exist_ok=True)
    qualp.drop(columns=["sender", "receiver"]).round(4).to_csv(OUT / "lr_pairs.csv", index=False)

    # ----------------------------------------------------------------- gene-level support
    sup = allp[allp["strong"]]
    ratio = {"fib": det["fib_tissue_ratio_infl"],
             "mac": det["cp10k_infl__Macrophages_all"] / det["cp10k_infl__tissue"].replace(0, np.nan)}
    floor = {"fib": ratio["fib"].reindex(ef.CONTAM_MARKERS).median(),
             "mac": ratio["mac"].reindex(MAC_CONTAM_MARKERS).median()}
    recs = []
    for _, r in sup.iterrows():
        for role, side, subs in (("ligand", r["sender"], r["ligand"].split("_")),
                                 ("receptor", r["receiver"], r["receptor"].split("_"))):
            for g in subs:
                recs.append({"gene": g, "role": role, "side": side, "direction": r["direction"],
                             "pair": f"{r['ligand']} -> {r['receptor']}", "pair_score": r["pair_score"],
                             "p_null": r["p_null"], "n_resources": r["n_resources"]})
    gs = pd.DataFrame(recs).sort_values("pair_score", ascending=False).drop_duplicates("gene").set_index("gene")
    removed = dec.loc[dec["decision"] == "REMOVE", "gene"].tolist()
    base = [g for g in s1 if g not in removed]
    excl = allc["exclude_reason"].dropna()
    out = []
    for g, r in gs.iterrows():
        s = st[r["side"]]
        has = g in s.index
        sig = bool(has and s.at[g, "sig_up"])
        rep = bool(has and s.at[g, "replicated"])
        spec = bool(has and s.at[g, "infl_specific"])
        dp = float(det.loc[g, DET_COLS[r["side"]]].max())
        xfl = float(ratio[r["side"]][g] / floor[r["side"]])
        fails = []
        if not sig:
            fails.append("not significantly up itself")
        elif not rep:
            fails.append("not replicated in both cohorts")
        if sig and not spec:
            fails.append("also up in uninflamed CD")
        if dp < MIN_DET_PCT:
            fails.append(f"detected in {dp:.1f}% of its cells")
        if g in excl.index or NEVER.match(g):
            fails.append("excluded gene")
        if not (xfl >= CONTAM_X):
            fails.append(f"level in its cell type only {xfl:.1f}x the ambient-RNA floor")
        out.append({**r.to_dict(), "gene": g, "gene_group": s.at[g, "group"] if has else "",
                    "gene_log2fc": s.at[g, "lfc"] if has else np.nan, "gene_padj": s.at[g, "padj"] if has else np.nan,
                    "gene_std_effect": s.at[g, "std_effect"] if has else np.nan,
                    "gene_sig_up": sig, "gene_replicated": rep, "gene_log2fc_uninflamed": s.at[g, "lfc_uninfl"] if has else np.nan,
                    "inflammation_specific": spec, "det_pct_inflamed": dp, "x_contam_floor": xfl,
                    "in_list": g in s1, "combined_rank": allc["combined_rank"].get(g, np.nan),
                    "c_clinical": prior["c_clinical"].get(g, 0.0), "c_genetics": prior["c_genetics"].get(g, 0.0),
                    "eligible_new": (not fails) and g not in base, "why_not_eligible": "; ".join(fails)})
    gs = pd.DataFrame(out).set_index("gene").sort_values("pair_score", ascending=False)
    gs.round(4).to_csv(OUT / "lr_gene_support.csv")

    # ----------------------------------------------------------------- list assembly
    e = gs[gs["eligible_new"]]
    if args.order == "ranking":
        e = e.assign(_cr=e["combined_rank"].fillna(np.inf)).sort_values(["_cr", "pair_score"], ascending=[True, False])
    else:   # ties (both genes of one pair) broken by the existing ranking
        e = e.assign(_cr=e["combined_rank"].fillna(np.inf)).sort_values(["pair_score", "_cr"], ascending=[False, True])
    elig = e.index.tolist()
    freed = len(removed)
    max_add = freed if args.max_add is None else args.max_add
    lr_add = elig[:max_add]
    dropped_bottom = []
    if len(lr_add) > freed:
        n_drop = len(lr_add) - freed
        assert len(base) - n_drop >= PROTECT_TOP
        dropped_bottom, base = base[-n_drop:], base[:-n_drop]
    fill = []
    if len(lr_add) < freed:   # next eligible genes of the existing ranking, which must pass the filter too
        cand = allc[(allc["combined_rank"] > len(s1)) & allc["exclude_reason"].isna()
                    & ~allc["single_data_line"].astype(bool)].sort_values("combined_rank").index
        for g in cand:
            if len(fill) == freed - len(lr_add):
                break
            if g in base or g in lr_add or g in removed:
                continue
            if ef.decide([g], det, prior, info, args.family_rule)["decision"].iloc[0] != "REMOVE":
                fill.append(g)
    add = sorted(fill + lr_add, key=lambda g: (allc["combined_rank"].get(g, np.inf), -gs["pair_score"].get(g, 0)))
    final = base + add
    assert len(final) == len(s1) and len(set(final)) == len(final)
    assert final[:PROTECT_TOP] == s1[:PROTECT_TOP], "top 20 changed"
    assert all(g in det.index for g in final)
    recheck = ef.decide(final, det, prior, info, args.family_rule)
    assert not (recheck["decision"] == "REMOVE").any(), "a final gene fails the expression filter"
    out_csv = OUT / f"Submission_LR_{tag}.csv"
    pd.DataFrame({"rank": range(1, len(final) + 1), "gene": final}).to_csv(out_csv, index=False)

    # ----------------------------------------------------------------- reports
    def lr_line(g):
        r = gs.loc[g]
        return (f"| {final.index(g) + 1} | {g} | {r['role']} ({r['side']}) | {r['pair']} | {r['pair_score']:.2f} | "
                f"{r['p_null']:.3f} | {r['gene_log2fc']:+.2f} in {r['gene_group']} | {r['det_pct_inflamed']:.0f}% | "
                f"{r['c_clinical']:.2f} / {r['c_genetics']:.2f} | "
                f"{'' if pd.isna(r['combined_rank']) else int(r['combined_rank'])} |")
    held = allc["single_data_line"].astype(bool)
    ch = [f"# Changes from {Path(args.list).name} to {out_csv.name}", "",
          f"Eligible LR genes taken in order of: {'the existing combined ranking' if args.order == 'ranking' else 'LR pair score'}. "
          f"Top {PROTECT_TOP} unchanged. Existing genes keep their order; new genes sit at the bottom.", "",
          "## 1. Removed by the expression filter (decided before LR)", "",
          "| old rank | gene | reason |", "|---|---|---|"]
    ch += [f"| {int(r['rank'])} | {r['gene']} | {r['reason']} |" for _, r in dec[dec["decision"] == "REMOVE"].iterrows()]
    ch += ["", "Kept as exempt: " + "; ".join(f"{r['gene']} ({r['reason']})" for _, r in dec[dec["decision"] == "keep (exempt)"].iterrows()),
           "", f"## 2. Added on LR evidence ({len(lr_add)}; cap {max_add})", "",
           "| new rank | gene | role (cell) | best strong pair | pair score | p vs null | own DE | detected | clinical / genetics | old combined rank |",
           "|---|---|---|---|---|---|---|---|---|---|"]
    ch += [lr_line(g) for g in lr_add]
    n_held = sum(bool(held.get(g, False)) for g in lr_add)
    ch += ["", f"Of these, {n_held} were held back by the existing corroboration rule (no human evidence, one atlas line): "
           + (", ".join(g for g in lr_add if held.get(g, False)) or "none") + "."]
    ch += ["", f"## 3. Replaced at the bottom to make room for extra LR genes ({len(dropped_bottom)})", "",
           ", ".join(f"{g} (was #{s1.index(g) + 1})" for g in dropped_bottom) or "none",
           "", f"## 4. Filled from the existing ranking ({len(fill)})", "",
           ", ".join(f"{g} (was #{int(allc.at[g, 'combined_rank'])})" for g in fill) or "none",
           "", "## Eligible LR genes not used (over the cap)", "",
           ", ".join(f"{g} ({gs.at[g, 'pair']}, score {gs.at[g, 'pair_score']:.2f})" for g in elig[max_add:]) or "none",
           "", "## Checks", "",
           f"- {len(final)} unique genes, ranks 1-{len(final)}; all in the atlas; none fails the expression filter",
           f"- top {PROTECT_TOP} identical to the input list",
           f"- genes shared with the input list: {len(set(final) & set(s1))}"]
    (OUT / f"changes_{tag}.md").write_text("\n".join(ch) + "\n")

    in_list_sup = gs[gs["in_list"]]
    ctl = ["# LR analysis: controls", "",
           f"Pair table: LIANA consensus resource, {len(pairs):,} pairs with every subunit measured in the atlas.",
           f"Null: DE results shuffled between genes of similar detection, {N_PERM} permutations per direction.", "",
           "## Summary", ""] + ctrl_lines + ["", "## Positive controls", ""] + ctrl_tab + [
           "", "## Genes already in the list that sit in a strong pair", "",
           f"{len(in_list_sup)} of {len(s1)}: " + ", ".join(in_list_sup.index), "",
           "## Top 20 strong pairs", "",
           "| direction | ligand | receptor | score | p vs null | databases (of 15) |", "|---|---|---|---|---|---|"]
    ctl += [f"| {r['direction']} | {r['ligand']} | {r['receptor']} | {r['pair_score']:.2f} | {r['p_null']:.3f} | "
            f"{int(r['n_resources'])} |" for _, r in qualp[qualp["strong"]].head(20).iterrows()]
    (OUT / "lr_controls.md").write_text("\n".join(ctl) + "\n")

    print("\n" + "\n".join(ch))


if __name__ == "__main__":
    main()
