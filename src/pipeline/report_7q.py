"""Q6 coverage and Q7 evaluation report, per-gene Q1-Q7 cards and the example-target cards.

Usage (from repo root, after run_7q.py): python src/pipeline/report_7q.py
Output: out/pipeline/q6_coverage.csv, out/pipeline/report.md, out/pipeline/q7_*.csv,
        reports/pipeline_7q/cards.csv, cards.md, example_target.md
"""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[2]
PIPE = ROOT / "out/pipeline"
V2 = ROOT / "out/RankingV2"
VAL = ROOT / "out/Ranking/validation"
SUB = ROOT / "submissions"
CARDS_DIR = ROOT / "reports/pipeline_7q"
HELICAL = ROOT / "reports/helical"
SELECT_SCRIPT = ROOT / "src/ranking_v2/30_select.py"
LISTS = {"submission1": ROOT / "Submission_1_actually_submited.csv",
         "anchored": SUB / "submission_v2_anchored.csv",
         "free": SUB / "submission_v2_free.csv",
         "reordered": SUB / "submission_v2_sub1_reordered.csv"}
COMPARE_FILES = {n: PIPE / f"compare_{n}.txt" for n in ("anchored", "free", "reordered")}
EARLIER_KO_TOP = ROOT / "top 100s/model_top100.csv"
EARLIER_KO_CANDIDATES = ROOT / "candidates.csv"
PSEUDOBULK = ROOT / "out/Ranking/pseudobulk"
MARKER_TABLES = [ROOT / f"out/DataAnalysis/tables/q3_{c}_markers.csv" for c in ("fibroblast", "myeloid")]
PRIMARY_CONTRAST, WITHIN_CD_CONTRAST = "CD_inflamed_vs_Healthy", "CD_inflamed_vs_CD_uninflamed"

TOP = 100
CARD_TOP = 100
QUESTIONS = ["q1", "q2", "q3", "q4"]
N_DRAWS, SEED, JITTER = 1000, 0, (0.5, 1.5)
H_WEIGHTS = {"c_clinical": 0.9, "c_genetics": 0.8, "c_animal": 0.2, "c_literature": 0.2}
SCORE_CONSTS = (0.8, 0.4, 0.3, 0.2)
STABLE_FREQ = 0.95
MIN_THEME = 3
GO_MIN, GO_MAX, GO_REPORT = 5, 500, 15
N_MOVERS = 15
APPROVED_CLINICAL = 0.8
LATE_CLINICAL_RAW = 0.8
GENETICS_ONLY_MIN, GENETICS_ONLY_MAX_CLINICAL = 0.5, 0.45
NEW_GENE_H = 0.5
EXAMPLE_MAX_CLINICAL, EXAMPLE_MIN_KO_Z = 0.5, 2
DE_PADJ, MARKER_PADJ = 0.05, 0.05
OSMR, OSM = "OSMR", "OSM"
BOOL_COLS = ["in_submission1", "in_anchored", "in_free", "fails_corroboration", "not_expressed", "eligible",
             "q1_pass", "q2_pass", "q3_pass", "q4_pass", "ko_screened"]
FEATURE_COLS = ["de_primary_max", "de_within_cd_max", "n_up_primary", "n_up_within_cd", "both_contrasts_up",
                "state_up_lfc", "lr_receptor_score", "lr_ligand_score", "tf_activity_up", "focus_specificity",
                "max_pct_focus_label", "max_pct_outside", "pct_ref_Myeloid", "pct_ref_Mesenchymal",
                "is_receptor", "is_ligand", "ko_screened"]


def load_select_module():
    spec = importlib.util.spec_from_file_location("select_v2", SELECT_SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def as_bool(s):
    if s.dtype == bool:
        return s
    return s.astype(str).str.strip().str.lower().isin(["true", "1", "1.0", "yes"])


def read_gene_table(path):
    t = pd.read_csv(path, low_memory=False)
    t["gene"] = t["gene"].astype(str).str.strip()
    t = t[~t["gene"].duplicated()].set_index("gene")
    for c in BOOL_COLS:
        if c in t.columns:
            t[c] = as_bool(t[c])
    return t


def read_list(path):
    d = pd.read_csv(path)
    d.columns = [c.strip().lower() for c in d.columns]
    return list(d.sort_values("rank")["gene"].astype(str).str.strip())[:TOP]


def ndcg(ranked, relevant, k=TOP):
    gains = sum(1 / np.log2(i + 2) for i, g in enumerate(ranked[:k]) if g in relevant)
    ideal = sum(1 / np.log2(i + 2) for i in range(min(len(relevant), k)))
    return gains / ideal if ideal else 0.0


def bh_fdr(p):
    p = np.asarray(p, float)
    order = np.argsort(p)
    q = p[order] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(len(p))
    out[order] = np.minimum(q, 1)
    return out


def fmt(v, digits=3):
    if isinstance(v, (bool, np.bool_)):
        return "yes" if v else "no"
    if isinstance(v, (float, np.floating)):
        return "" if np.isnan(v) else f"{v:.{digits}f}"
    return str(v).replace("|", "/")


def md_table(df, digits=3):
    cols = list(df.columns)
    lines = ["| " + " | ".join(map(str, cols)) + " |", "|" + "---|" * len(cols)]
    lines += ["| " + " | ".join(fmt(v, digits) for v in row) + " |" for row in df.itertuples(index=False)]
    return "\n".join(lines)


def eval_sets(q5):
    def from_file(name):
        return set(pd.read_csv(VAL / name)["gene"].astype(str).str.strip())
    return {"approved": from_file("approved_ibd_targets.csv"),
            "approved_core": from_file("approved_ibd_targets_core.csv"),
            "phase3_plus": set(q5.index[q5["c_clinical_raw"] >= LATE_CLINICAL_RAW]),
            "genetics_only": set(q5.index[(q5["c_genetics"] >= GENETICS_ONLY_MIN)
                                          & (q5["c_clinical_raw"] < GENETICS_ONLY_MAX_CLINICAL)]),
            "kegg": from_file("kegg_ibd.csv")}


def go_enrichment(lib, genes, background):
    universe = set(background) | set(genes)
    hits = set(genes) & universe
    rows = []
    for term, members in lib.items():
        in_universe = universe.intersection(members)
        if not GO_MIN <= len(in_universe) <= GO_MAX:
            continue
        overlap = hits & in_universe
        p = hypergeom.sf(len(overlap) - 1, len(universe), len(in_universe), len(hits)) if overlap else 1.0
        rows.append({"name": term, "n_genes": len(overlap), "n_term_background": len(in_universe), "p": p,
                     "genes": ";".join(sorted(overlap))})
    enr = pd.DataFrame(rows)
    enr["fdr"] = bh_fdr(enr["p"])
    return enr[enr["n_genes"] > 0].sort_values("p"), len(universe), len(enr)


def coverage(lists, lib, theme_members, background):
    rows, themes_by_list, universe_info = [], {}, {}
    for name in ("anchored", "free"):
        genes = lists.get(name)
        if not genes:
            continue
        members = theme_members(lib, genes)
        themes_by_list[name] = members
        for theme, in_theme in members.items():
            rows.append({"list": name, "kind": "theme_regex", "name": theme, "n_genes": len(in_theme),
                         "flag_lt3": len(in_theme) < MIN_THEME, "genes": ";".join(g for g in genes if g in in_theme)})
        enr, n_universe, n_tested = go_enrichment(lib, genes, background)
        universe_info[name] = (n_universe, n_tested)
        rows += [{"list": name, "kind": "go_bp", **r} for r in enr.to_dict("records")]
    return pd.DataFrame(rows), themes_by_list, universe_info


def h_block(E, w):
    return 1 - np.prod(1 - np.clip(E * w, 0, 1), axis=1)


def score_fn(H, A, neg, c):
    return H * (c[0] + c[1] * A) + c[2] * A * (1 - H) - c[3] * neg


def sensitivity(q5, anchored, free):
    E = q5[list(H_WEIGHTS)].fillna(0).to_numpy(float)
    w0, c0 = np.array(list(H_WEIGHTS.values())), np.array(SCORE_CONSTS)
    A = q5["A"].fillna(0).to_numpy(float)
    neg = q5["clinical_negative"].fillna(0).to_numpy(float)
    eligible_idx = np.flatnonzero(q5["eligible"].to_numpy())
    in_anchored, in_free = q5.index.isin(anchored), q5.index.isin(free)

    def top_idx(w, c):
        s = score_fn(h_block(E, w), A, neg, c)[eligible_idx]
        return eligible_idx[np.argpartition(-s, TOP)[:TOP]]

    base_H = h_block(E, w0)
    checks = {"max_abs_H_diff": float(np.nanmax(np.abs(base_H - q5["H"].to_numpy(float)))),
              "max_abs_score_diff": float(np.nanmax(np.abs(score_fn(base_H, A, neg, c0) - q5["score"].to_numpy(float))))}
    base = top_idx(w0, c0)
    checks["base_overlap_anchored"] = int(in_anchored[base].sum())
    checks["base_overlap_free"] = int(in_free[base].sum())

    mult = np.random.default_rng(SEED).uniform(*JITTER, size=(N_DRAWS, len(w0) + len(c0)))
    counts = np.zeros(len(q5))
    ov_anchored, ov_free = [], []
    for m in mult:
        top = top_idx(w0 * m[:len(w0)], c0 * m[len(w0):])
        counts[top] += 1
        ov_anchored.append(int(in_anchored[top].sum()))
        ov_free.append(int(in_free[top].sum()))
    freq = pd.Series(counts / N_DRAWS, index=q5.index, name="freq_top100")
    return checks, np.array(ov_anchored), np.array(ov_free), freq


def contrib_cols(t):
    return [f"contrib_{q}" for q in QUESTIONS if f"contrib_{q}" in t.columns]


def movement(q5):
    el = q5[q5["eligible"]]
    mv = pd.DataFrame({"rank_OT_only_H": el["H"].rank(ascending=False), "rank_v2_score": el["score"].rank(ascending=False),
                       "H": el["H"], "A": el["A"]})
    mv["moved"] = mv["rank_OT_only_H"] - mv["rank_v2_score"]
    contrib = el[contrib_cols(el)]
    in_play = mv[(mv["rank_v2_score"] <= TOP) | (mv["rank_OT_only_H"] <= TOP)]

    def with_driver(sub, pick):
        sub = sub.copy()
        col = contrib.loc[sub.index].idxmax(axis=1) if pick == "max" else contrib.loc[sub.index].idxmin(axis=1)
        sub["dominant"] = [f"{c.replace('contrib_', '').upper()} {contrib.at[g, c]:+.2f}" for g, c in col.items()]
        for c in ("rank_OT_only_H", "rank_v2_score", "moved"):
            sub[c] = sub[c].map(lambda v: f"{v:g}")
        return sub.reset_index().rename(columns={"index": "gene"})

    promoted = with_driver(in_play.nlargest(N_MOVERS, "moved"), "max")
    demoted = with_driver(in_play.nsmallest(N_MOVERS, "moved"), "min")
    return mv, promoted, demoted


def model_section(q5, sets):
    L = ["## Q7.1 Does the system add anything beyond Open Targets?", ""]
    cv_path = PIPE / "model_cv.csv"
    if cv_path.exists():
        cv = pd.read_csv(cv_path)
        first = cv.columns[0]
        per_fold = cv[pd.to_numeric(cv[first], errors="coerce").notna()] if first.lower() in ("seed", "fold") else cv
        auc_cols = [c for c in cv.columns if "auc" in c.lower()]
        group = [c for c in ("model", "learner") if c in cv.columns]
        if group:
            summary = per_fold.groupby(group[0])[auc_cols].agg(["mean", "min", "max"])
            L += [f"From `model_cv.csv` (out-of-fold AUROC on clinical labels, {len(per_fold)} rows):", "",
                  "```", summary.round(3).to_string(), "```", ""]
        for c in auc_cols:
            v = pd.to_numeric(per_fold[c], errors="coerce").dropna()
            if len(v):
                L.append(f"- `{c}` (model_cv.csv): mean {v.mean():.3f}, range {v.min():.3f}-{v.max():.3f} over {len(v)} seeds/folds")
    else:
        L.append("- `model_cv.csv` not found.")
    lab = q5["label"].fillna(0).astype(int)
    L.append(f"- Pooled AUROC of the seed-averaged out-of-fold `p_logistic` on the {int(lab.sum())} clinical labels "
             f"(computed here from q5_scores): {roc_auc_score(lab, q5['p_logistic'].fillna(0)):.3f}; random = 0.5.")
    non_label = q5[lab == 0]
    y_kegg = non_label.index.isin(sets["kegg"])
    n1, n0 = int(y_kegg.sum()), int((~y_kegg).sum())
    null_sd = np.sqrt((n1 + n0 + 1) / (12 * n1 * n0)) if n1 and n0 else float("nan")
    L.append(f"- AUROC of A on KEGG hsa05321 genes that are not clinical labels ({n1} positives vs {n0} other non-label genes): "
             f"{roc_auc_score(y_kegg, non_label['A'].fillna(0)):.3f}; random 0.5 (null SD {null_sd:.3f}). "
             f"Same test for H (Open Targets block alone): {roc_auc_score(y_kegg, non_label['H'].fillna(0)):.3f}.")
    coef_path = PIPE / "model_coefficients.csv"
    if coef_path.exists():
        coef = pd.read_csv(coef_path)
        num = [c for c in coef.columns if pd.api.types.is_numeric_dtype(coef[c])]
        if num:
            coef = coef.sort_values(num[0])
            L += ["", f"Standardised logistic coefficients (`model_coefficients.csv`, sorted by `{num[0]}`): most negative and most positive", "",
                  md_table(pd.concat([coef.head(6), coef.tail(8)])), ""]
            if coef.astype(str).apply(lambda s: s.str.contains("genetic", case=False)).any().any():
                L.append("- Note: a genetics feature is among the model inputs, so A is not independent of Open Targets genetics.")
    abl_path = PIPE / "q5_ablation.csv"
    L += ["", "### Ablations (q5_ablation.csv)", ""]
    if not abl_path.exists():
        return L + ["- `q5_ablation.csv` not produced in this run.", ""]
    abl = pd.read_csv(abl_path)
    L += [md_table(abl), ""]
    full = abl.loc[abl["feature_set"] == "all", "auc_mean"]
    if len(full):
        full = float(full.iloc[0])
        higher = abl[(abl["feature_set"] != "all") & (abl["auc_mean"] > full)]
        lower = abl[(abl["feature_set"] != "all") & (abl["auc_mean"] < full)]
        L += [f"- Read honestly (training-label CV): feature sets with a HIGHER mean AUROC than all features ({full:.3f}): "
              + (", ".join(f"{r.feature_set} ({r.auc_mean:.3f})" for r in higher.itertuples()) or "none")
              + "; lower: "
              + (", ".join(f"{r.feature_set} ({r.auc_mean:.3f})" for r in lower.itertuples()) or "none")
              + ". A higher AUROC after dropping a question means that question does not help recover clinical labels; "
                "it can still order genes, which is what A is used for.", ""]
    return L


def head_to_head(lists, sets):
    rows = []
    for name, genes in lists.items():
        row = {"list": name, "overlap_with_sub1": len(set(genes) & set(lists.get("submission1", [])))}
        for s, members in sets.items():
            row[f"{s}_hits"] = len(set(genes) & members)
            row[f"{s}_ndcg"] = round(ndcg(genes, members), 3)
        rows.append(row)
    return pd.DataFrame(rows)


def head_to_head_md(h2h, sets):
    view = pd.DataFrame({"list": h2h["list"], "overlap sub1": h2h["overlap_with_sub1"]})
    for s, members in sets.items():
        view[f"{s} (n={len(members)}) hits / NDCG"] = [f"{h} / {n:.3f}" for h, n in zip(h2h[f"{s}_hits"], h2h[f"{s}_ndcg"])]
    return md_table(view)


def exclusions_md():
    path = PIPE / "exclusions.csv"
    if not path.exists():
        return ["- `exclusions.csv` not found."]
    ex = pd.read_csv(path)
    reason = next((c for c in ("rule", "reason", "exclusion", "flag", "why") if c in ex.columns), ex.columns[-1])
    counts = ex[reason].astype(str).str.slice(0, 80).value_counts().head(15).rename_axis(reason).reset_index(name="n_genes")
    return [f"- {len(ex)} rows in `exclusions.csv`; counts by `{reason}` (top 15):", "", md_table(counts)]


def gene_themes(themes_by_list, name, g):
    return [t for t, members in themes_by_list.get(name, {}).items() if g in members]


def dominant_question(r):
    vals = {c.replace("contrib_", "").upper(): r[c] for c in r.index if c.startswith("contrib_q") and pd.notna(r[c])}
    if not vals:
        return "n/a", float("nan")
    q = max(vals, key=lambda k: abs(vals[k]))
    return q, vals[q]


def verdict(qs, q, g):
    t = qs[q]
    if g not in t.index:
        return "not in table"
    passed = t.at[g, f"{q}_pass"] if f"{q}_pass" in t.columns else None
    tag = "" if passed is None else ("[pass] " if passed else "[fail] ")
    return tag + str(t.at[g, f"reason_{q}"]) if f"reason_{q}" in t.columns else tag.strip()


def eval_membership(g, sets):
    hits = [s for s, members in sets.items() if g in members]
    return ", ".join(hits) if hits else "none"


def build_cards(anchored, data, qs, themes_by_list, sets, sub1_rank, state_markers):
    rows = []
    for rank, g in enumerate(anchored[:CARD_TOP], 1):
        r = data.loc[g]
        q, v = dominant_question(r)
        verdicts = {q_.upper(): verdict(qs, q_, g) for q_ in QUESTIONS}
        if g in state_markers.index:
            verdicts["Q1"] += (f"; marks disease state {state_markers.at[g, 'subcluster']} "
                               f"(log2FC {state_markers.at[g, 'logfoldchanges']:.2f})")
        rows.append({"rank": rank, "gene": g, **verdicts,
                     "Q5": f"score {r['score']:.3f}; H {r['H']:.2f}; A {r['A']:.2f}; largest |contribution| {q} ({v:+.2f})",
                     "Q6": "; ".join(gene_themes(themes_by_list, "anchored", g)) or "no regex theme",
                     "Q7": (f"submission 1 rank {sub1_rank[g]}" if g in sub1_rank else "not in submission 1")
                           + f"; eval sets: {eval_membership(g, sets)}"})
    return pd.DataFrame(rows)


def cards_md(cards):
    L = ["# Q1-Q7 evidence cards (anchored list)", "",
         "Q1-Q4 = the readable reason from each question's table ([pass]/[fail] = its flag); Q5 = final score, "
         "human-evidence block H, atlas/model block A and the question with the largest |contribution| (logit units); "
         "Q6 = GO BP regex themes; Q7 = submission-1 rank and evaluation-set membership.", ""]
    for r in cards.itertuples(index=False):
        L += [f"### {r.rank}. {r.gene}"] + [f"- **{q}** {getattr(r, q)}" for q in ("Q1", "Q2", "Q3", "Q4", "Q5", "Q6", "Q7")] + [""]
    return "\n".join(L)


def num(r, col, digits=2):
    v = r.get(col, np.nan)
    return "n/a" if pd.isna(v) else f"{float(v):.{digits}f}"


def ko_rank(data, g):
    screened = data[data["ko_screened"]]
    if g not in screened.index:
        return None, len(screened)
    return int(screened["ko_z"].rank(ascending=False).at[g]), len(screened)


def load_de_tables():
    tables = {}
    for contrast in (PRIMARY_CONTRAST, WITHIN_CD_CONTRAST):
        for path in sorted(PSEUDOBULK.glob(f"de_*__{contrast}.csv")):
            cell = path.stem.removeprefix("de_").split("__")[0]
            tables[(cell, contrast)] = pd.read_csv(path, index_col=0)
    return tables


def de_summary(g, contrast, de_tables, only_significant=True):
    parts = []
    for (cell, c), de in de_tables.items():
        if c != contrast or g not in de.index or pd.isna(de.at[g, "padj"]):
            continue
        if only_significant and de.at[g, "padj"] >= DE_PADJ:
            continue
        rep = de.at[g, "replicates"] if "replicates" in de.columns else None
        parts.append(f"{cell} log2FC {de.at[g, 'log2FoldChange']:.2f} (padj {de.at[g, 'padj']:.1e}"
                     + (f", replicated {'yes' if str(rep) == 'True' else 'no'})" if rep is not None else ")"))
    return "; ".join(parts) if parts else f"none with padj < {DE_PADJ}"


def disease_state_markers():
    states = pd.read_csv(PIPE / "q1_states.csv")
    disease = set(states.loc[as_bool(states["disease"]), "subcluster"])
    markers = pd.concat([pd.read_csv(p) for p in MARKER_TABLES if p.exists()])
    markers = markers[(markers["pvals_adj"] < MARKER_PADJ) & markers["subcluster"].isin(disease)]
    return markers.sort_values("logfoldchanges", ascending=False).drop_duplicates("gene").set_index("gene")


def tag(qs, q, g):
    t = qs[q]
    if g not in t.index or f"{q}_pass" not in t.columns:
        return "n/a"
    return "pass" if t.at[g, f"{q}_pass"] else "fail"


def prose_card(g, rank, data, qs, ctx):
    r = data.loc[g]
    q1 = qs["q1"].loc[g] if g in qs["q1"].index else pd.Series(dtype=object)
    drug = f", {r['drug']} ({fmt(r.get('stage'))})" if isinstance(r.get("drug"), str) and r.get("drug") else ""
    k, n_screened = ko_rank(data, g)
    q, v = dominant_question(r)
    contribs = ", ".join(f"{c.replace('contrib_', '').upper()} {r[c]:+.2f}" for c in contrib_cols(data))
    sub1 = f"rank {ctx['sub1_rank'][g]} in submission 1" if g in ctx["sub1_rank"] else "not in submission 1"
    where = f"Rank {rank} in the anchored list" if rank else "Not in the anchored top 100"
    state = ctx["state_markers"].loc[g] if g in ctx["state_markers"].index else None
    state_text = (f"marks the disease-enriched state {state['subcluster']} (log2FC {state['logfoldchanges']:.2f}; "
                  f"{state['pct_nz_group']:.0%} of its cells vs {state['pct_nz_reference']:.0%} of other cells)"
                  if state is not None else f"disease-state marker log2FC {num(r, 'state_up_lfc')}")
    L = [f"**{g}.** {where} ({sub1}); v2 score {num(r, 'score', 3)}. Human evidence H = {num(r, 'H')} "
         f"(clinical {num(r, 'c_clinical')}{drug}; genetics {num(r, 'c_genetics')}; animal {num(r, 'c_animal')}; "
         f"literature {num(r, 'c_literature')}). Atlas/model block A = {num(r, 'A')} (cross-fitted, clinical excluded).",
         f"- Q1 where [{tag(qs, 'q1', g)}]: highest detection in {q1.get('top_compartment', 'n/a')} "
         f"({num(q1, 'top_compartment_pct', 1)}% of cells); {state_text}.",
         f"- Q2 what [{tag(qs, 'q2', g)}]: donor pseudobulk DE inflamed vs healthy: {de_summary(g, PRIMARY_CONTRAST, ctx['de'])}; "
         f"inflamed vs uninflamed within Crohn's: {de_summary(g, WITHIN_CD_CONTRAST, ctx['de'])}; up in both contrasts: "
         f"{'yes' if r.get('both_contrasts_up', 0) > 0 else 'no'}. Ligand-receptor score as receptor "
         f"{num(r, 'lr_receptor_score')}, as ligand {num(r, 'lr_ligand_score')}.",
         f"- Q3 drives [{tag(qs, 'q3', g)}]: in-silico knockout z = {num(r, 'ko_z')} in the within-CD fine-tuned Geneformer screen"
         + (f" (rank {k} of {n_screened} screened genes; percentile {num(r, 'ko_pct', 3)})" if k else " (not screened)")
         + f"; Open Targets genetics {num(r, 'c_genetics')}.",
         f"- Q4 targetable and safe [{tag(qs, 'q4', g)}]: {qs['q4'].at[g, 'reason_q4'] if g in qs['q4'].index else 'n/a'}.",
         f"- Q5: contributions to the cross-fitted logistic score (logit units) {contribs}; largest |contribution| {q}."]
    if r.get("contrib_q3", 0) < 0 and r.get("ko_z", 0) > EXAMPLE_MIN_KO_Z:
        L.append(f"  The model learned these weights for the knockout features ({ctx['q3_coefs']}), so the "
                 f"knockout lowers A here: it is reported as evidence, it does not push the gene up.")
    L.append(f"- Q6 themes (GO regex): {'; '.join(gene_themes(ctx['themes'], 'anchored', g)) or 'none'}. "
             f"Q7 evaluation sets: {eval_membership(g, ctx['sets'])}. Mechanism beyond these numbers is [unverified].")
    return L


def pick_examples(anchored, data):
    return [g for g in anchored
            if data.at[g, "c_clinical"] < EXAMPLE_MAX_CLINICAL and data.at[g, "q1_pass"]
            and data.at[g, "both_contrasts_up"] > 0 and data.at[g, "ko_z"] > EXAMPLE_MIN_KO_Z and data.at[g, "q4_pass"]]


def osmr_extras(ctx):
    L = []
    for model in ("finetuned", "zeroshot"):
        path = HELICAL / f"ko_scores_{model}.csv"
        if path.exists():
            ko = pd.read_csv(path)
            for r in ko[(ko["gene"] == OSMR) & ko["ko_z"].notna()].itertuples():
                L.append(f"- Our knockout, `reports/helical/{path.name}`: OSMR deleted in {r.cell_type}, z {r.ko_z:.2f} "
                         f"({r.n_cells} cells, {r.n_donors} donors).")
    in_cand = EARLIER_KO_CANDIDATES.exists() and OSMR in set(pd.read_csv(EARLIER_KO_CANDIDATES)["gene"].astype(str))
    in_top = EARLIER_KO_TOP.exists() and OSMR in set(pd.read_csv(EARLIER_KO_TOP)["gene"].astype(str))
    L += [f"- J's earlier Geneformer knockout screen: OSMR {'was' if in_cand else 'was not'} among its candidates "
          f"(`candidates.csv`) and {'is' if in_top else 'is not'} in its top 100 (`top 100s/model_top100.csv`).",
          f"- The ligand OSM, inflamed vs healthy: {de_summary(OSM, PRIMARY_CONTRAST, ctx['de'])}.",
          f"- OSMR in every DE table, inflamed vs healthy: {de_summary(OSMR, PRIMARY_CONTRAST, ctx['de'], only_significant=False)}.",
          "- Why the earlier screen missed it [unverified]: the ligand OSM comes from macrophages, another cell, so OSMR "
          "matters through a macrophage-to-fibroblast axis; our screen deletes OSMR inside fibroblasts with a Geneformer "
          "fine-tuned on the within-Crohn's inflamed vs uninflamed axis, and recovers it."]
    return L


def main():
    sel = load_select_module()
    q5 = read_gene_table(PIPE / "q5_scores.csv")
    qs = {q: read_gene_table(PIPE / f"{q}_gene.csv") for q in QUESTIONS}
    feats = read_gene_table(V2 / "features.csv")
    data = q5.join(feats[[c for c in FEATURE_COLS if c in feats.columns and c not in q5.columns]], how="left")
    for q in QUESTIONS:
        if f"{q}_pass" not in data.columns:
            data[f"{q}_pass"] = qs[q][f"{q}_pass"].reindex(data.index).eq(True)
    data["ko_screened"] = data["ko_screened"].eq(True) if "ko_screened" in data.columns else data["ko_z"].fillna(0).ne(0)
    lists = {n: read_list(p) for n, p in LISTS.items() if p.exists()}
    anchored = lists["anchored"]
    sub1_rank = {g: i for i, g in enumerate(lists.get("submission1", []), 1)}
    sets = eval_sets(q5)

    lib = sel.go_library()
    background = q5.index[~q5["not_expressed"]]
    q6, themes_by_list, universe_info = coverage(lists, lib, sel.theme_members, background)
    q6.to_csv(PIPE / "q6_coverage.csv", index=False)

    h2h = head_to_head(lists, sets)
    h2h.to_csv(PIPE / "q7_head_to_head.csv", index=False)
    checks, ov_a, ov_f, freq = sensitivity(q5, anchored, lists.get("free", []))
    freq[freq > 0].sort_values(ascending=False).to_csv(PIPE / "q7_sensitivity_freq.csv")
    stable = freq[freq >= STABLE_FREQ]
    mv, promoted, demoted = movement(q5)
    mv.sort_values("rank_v2_score").to_csv(PIPE / "q7_movement.csv")

    L = ["# Seven-question pipeline: Q6 coverage and Q7 evaluation", "",
         "Every number below is read from `out/pipeline/*.csv`, `submissions/*.csv` or the frozen evaluation sets "
         "(`out/Ranking/validation/`), which only this report reads.", ""]
    L += model_section(q5, sets)

    L += ["## Q7.2 Head-to-head (hits@100 / NDCG@100)", "",
          f"Phase 3+ = `c_clinical_raw >= {LATE_CLINICAL_RAW}`; genetics-only = `c_genetics >= {GENETICS_ONLY_MIN}` and "
          f"`c_clinical_raw < {GENETICS_ONLY_MAX_CLINICAL}`. NDCG uses the same definition as `compare.py` (ideal = min(set size, 100) hits at the top).", "",
          head_to_head_md(h2h, sets), ""]
    sub1 = set(lists.get("submission1", []))
    for name in ("anchored", "free", "reordered"):
        if name not in lists or not sub1:
            continue
        if set(lists[name]) == sub1:
            L += [f"The {name} list has the same 100 genes as submission 1 (only the order differs).", ""]
            continue
        L.append(f"Evaluation-set genes gained / lost by the {name} list vs submission 1:")
        for s, members in sets.items():
            gained, lost = sorted((set(lists[name]) - sub1) & members), sorted((sub1 - set(lists[name])) & members)
            if gained or lost:
                L.append(f"- {s}: gained {', '.join(gained) or 'none'}; lost {', '.join(lost) or 'none'}")
        L.append("")
    for name, path in COMPARE_FILES.items():
        if path.exists():
            L += [f"### compare.py output: {name}", "", "```", path.read_text(encoding="utf-8", errors="replace").strip(), "```", ""]

    L += ["## Q7.3 Sensitivity", "",
          f"The four H weights {tuple(H_WEIGHTS.values())} and the four score constants {SCORE_CONSTS} are each multiplied by an "
          f"independent U{JITTER} draw ({N_DRAWS} draws, seed {SEED}); w*e is capped at 1. The score is recomputed and the top 100 "
          f"is taken by score among `eligible` genes. This is simplified: no anchoring, no swap rule, no MMR.", "",
          f"- Check of the recomputation at the unperturbed constants: max |H - table H| = {checks['max_abs_H_diff']:.2g}, "
          f"max |score - table score| = {checks['max_abs_score_diff']:.2g}.",
          f"- Unperturbed simplified top 100 shares {checks['base_overlap_anchored']} genes with the anchored list and "
          f"{checks['base_overlap_free']} with the free list (the reference point for the draws).",
          f"- Overlap with the anchored list across draws: median {np.median(ov_a):.0f}, 5th percentile {np.percentile(ov_a, 5):.0f}.",
          f"- Overlap with the free list across draws: median {np.median(ov_f):.0f}, 5th percentile {np.percentile(ov_f, 5):.0f}.",
          f"- Genes in the top 100 in >= {STABLE_FREQ:.0%} of draws: {len(stable)} "
          f"({int(stable.index.isin(anchored).sum())} of them in the anchored list). Full frequencies: `q7_sensitivity_freq.csv`.", ""]

    L += ["## Q7.4 Movement vs an Open Targets-only ranking", "",
          "Ranks among `eligible` genes: by H alone (Open Targets / Amass human evidence) vs by the v2 score. Ties share their "
          "mean rank. Restricted to genes in the top 100 of either ranking. `dominant` = the question with the largest "
          "positive (promoted) or most negative (demoted) logistic contribution, in logit units.", "",
          "### Most promoted", "", md_table(promoted[["gene", "rank_OT_only_H", "rank_v2_score", "moved", "H", "A", "dominant"]], 2), "",
          "### Most demoted", "", md_table(demoted[["gene", "rank_OT_only_H", "rank_v2_score", "moved", "H", "A", "dominant"]], 2), ""]

    L += ["## Q7.5 Swaps, exclusions and guards", ""]
    swaps_path = PIPE / "swaps.csv"
    if swaps_path.exists():
        swaps = pd.read_csv(swaps_path)
        L += [f"### Swaps into the anchored list ({len(swaps)})", "", md_table(swaps) if len(swaps) else "No swaps.", ""]
    else:
        L += ["- `swaps.csv` not found.", ""]
    L += ["### Exclusions", ""] + exclusions_md() + [""]
    approved = q5.index[q5["c_clinical"] >= APPROVED_CLINICAL]
    for name in ("anchored", "free"):
        if name in lists:
            missing = sorted(set(approved) - set(lists[name]))
            why = [f"{g}: {'eligible' if q5.at[g, 'eligible'] else 'not eligible'}"
                   f"{', not expressed' if q5.at[g, 'not_expressed'] else ''}" for g in missing]
            L.append(f"- Genes with clinical >= {APPROVED_CLINICAL} ({len(approved)}) outside the {name} top 100: "
                     f"{len(missing)}{' (' + '; '.join(why) + ')' if missing else ''}.")
    ineligible = [g for g in anchored if g in q5.index and not q5.at[g, "eligible"]]
    L.append(f"- Anchored genes that are not `eligible` (kept from submission 1 by the anchoring rule): {len(ineligible)}"
             + "".join(f"; {g} ({'not expressed' if q5.at[g, 'not_expressed'] else 'fails corroboration' if q5.at[g, 'fails_corroboration'] else 'excluded'})"
                       for g in ineligible) + ".")
    new = [g for g in anchored if g in q5.index and q5.at[g, "H"] < NEW_GENE_H]
    L += [f"- Anchored genes with H < {NEW_GENE_H} (\"new\", carried by atlas/model evidence): {len(new)}"
          f"{' (' + ', '.join(new) + ')' if new else ''}.", ""]

    L += ["## Q6 Coverage", "",
          "### Theme counts (regex over GO BP 2023 term names)", "",
          "A gene counts for a theme if it belongs to any GO BP term whose name matches the theme's regular expression "
          "(`THEMES` in `src/ranking_v2/30_select.py`). This is a regex over term names, not a curated assignment.", ""]
    themes_tbl = q6[q6["kind"] == "theme_regex"].pivot(index="name", columns="list", values="n_genes").reset_index()
    L += [md_table(themes_tbl.rename(columns={"name": "theme"})), ""]
    for name in themes_by_list:
        low = q6[(q6["kind"] == "theme_regex") & (q6["list"] == name) & q6["flag_lt3"]]["name"].tolist()
        L.append(f"- {name}: themes with < {MIN_THEME} genes: {', '.join(low) if low else 'none'}.")
    L.append("")
    for name, (n_universe, n_tested) in universe_info.items():
        enr = q6[(q6["kind"] == "go_bp") & (q6["list"] == name)].head(GO_REPORT)
        enr = enr.assign(genes=enr["genes"].str.split(";").str[:8].str.join(";"))
        L += [f"### GO BP enrichment, {name} top 100 (top {GO_REPORT})", "",
              f"Offline hypergeometric test against {n_universe} expressed genes (q5_scores genes not flagged `not_expressed`), "
              f"{n_tested} GO BP 2023 terms with {GO_MIN}-{GO_MAX} background genes, BH-FDR. Up to 8 genes shown.", "",
              md_table(enr[["name", "n_genes", "n_term_background", "p", "fdr", "genes"]].assign(
                  n_genes=enr["n_genes"].astype(int), n_term_background=enr["n_term_background"].astype(int),
                  p=enr["p"].map(lambda v: f"{v:.1e}"), fdr=enr["fdr"].map(lambda v: f"{v:.1e}"))), ""]

    state_markers = disease_state_markers()
    cards = build_cards(anchored, data, qs, themes_by_list, sets, sub1_rank, state_markers)
    CARDS_DIR.mkdir(parents=True, exist_ok=True)
    cards.to_csv(CARDS_DIR / "cards.csv", index=False)
    (CARDS_DIR / "cards.md").write_text(cards_md(cards), encoding="utf-8")

    examples = pick_examples(anchored, data)
    example = examples[0] if examples else None
    rank_of = {g: i for i, g in enumerate(anchored, 1)}
    coef = pd.read_csv(PIPE / "model_coefficients.csv")
    q3_coefs = ", ".join(f"{r.feature} {r.coef_std:+.3f}" for r in coef[coef["group"] == "q3"].itertuples())
    ctx = {"sub1_rank": sub1_rank, "state_markers": state_markers, "de": load_de_tables(),
           "q3_coefs": q3_coefs, "themes": themes_by_list, "sets": sets}
    E = ["# Example target", "",
         f"Automatic pick: the highest-ranked anchored gene with clinical < {EXAMPLE_MAX_CLINICAL} that passes Q1 (`q1_pass`), "
         f"is up in both contrasts (Q2), has knockout z > {EXAMPLE_MIN_KO_Z} (Q3; z = 0 means not screened or low power) "
         f"and passes Q4 (`q4_pass`). Genes meeting the rule, in anchored order: {', '.join(examples) or 'none'}.", ""]
    shown = [example] if example else []
    if example == OSMR and len(examples) > 1:
        shown.append(examples[1])
    for i, g in enumerate(shown):
        E += [f"## {'Automatic pick' if i == 0 else 'Runner-up (the automatic pick is OSMR itself)'}: {g}", ""]
        E += prose_card(g, rank_of.get(g), data, qs, ctx)
        if g == OSMR:
            E += osmr_extras(ctx)
        E.append("")
    if OSMR in data.index and OSMR not in shown:
        E += ["## OSMR", ""] + prose_card(OSMR, rank_of.get(OSMR), data, qs, ctx) + osmr_extras(ctx)
    (CARDS_DIR / "example_target.md").write_text("\n".join(E), encoding="utf-8")

    L += ["## Example target", "", f"Automatic pick: **{example}** (see `reports/pipeline_7q/example_target.md`).", ""]
    (PIPE / "report.md").write_text("\n".join(L), encoding="utf-8")
    print("\n".join(L))
    print("\n".join(E))


if __name__ == "__main__":
    main()
