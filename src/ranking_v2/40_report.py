"""Q7 report: ablations, sensitivity, movement vs a human-evidence-only ranking, DE-baseline genes
dropped, and example-target cards.

Usage (from repo root): python src/ranking_v2/40_report.py
Output: out/RankingV2/report.md (+ ablation.csv, sensitivity_gene_freq.csv, movement.csv)
"""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "out/RankingV2"
TOP = 100
N_SEEDS_ABL = 5
N_DRAWS = 500
FAMILIES = {
    "DE (both contrasts)": ["de_", "n_up_", "n_down_", "both_contrasts"],
    "disease sub-states": ["state_"],
    "regulators + ligand-receptor": ["tf_activity", "n_active_footprints", "lr_"],
    "expression / specificity": ["pct_", "max_pct", "marker_specificity", "focus_specificity", "gene_filter_keep",
                                 "disease_population_marker"],
    "ligand/receptor annotation": ["is_ligand", "is_receptor"],
    "knockout (Helical)": ["ko_"],
}


def load_module(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / f"src/ranking_v2/{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def crossfit_logistic(X, y, seeds):
    oof = np.zeros((seeds, len(y)))
    for s in range(seeds):
        for tr, te in StratifiedKFold(5, shuffle=True, random_state=s).split(X, y):
            m = make_pipeline(StandardScaler(), LogisticRegression(C=0.1, class_weight="balanced", max_iter=2000))
            oof[s, te] = m.fit(X[tr], y[tr]).predict_proba(X[te])[:, 1]
    return pd.Series(oof.mean(0)).rank(pct=True).to_numpy()


def select(t, score, sel):
    t = t.assign(_s=score)
    ok = t[~t["_drop"]].sort_values("_s", ascending=False)
    guaranteed = list(ok.index[ok["c_clinical"] >= sel.GUARANTEE_CLINICAL])
    rest = [g for g in ok.index if g not in guaranteed][:TOP - len(guaranteed)]
    return list(ok.loc[guaranteed + rest].sort_values("_s", ascending=False).index)


def score_fn(H, A, neg, base=0.8, span=0.4, new=0.3, negw=0.2):
    return H * (base + span * A) + new * A * (1 - H) - negw * neg


def recall_row(genes, sets):
    return {f"{k}_hits": len(set(genes) & s) for k, s in sets.items()}


def card(g, t, ko_available):
    r = t.loc[g]
    lines = [f"### {g} (v2 rank {int(r['v2_rank']) if not np.isnan(r['v2_rank']) else 'not in top 100'})",
             f"- Human evidence: H = {r['H']:.2f} (clinical {r['c_clinical']:.2f}"
             f"{', drug ' + str(r['drug']) if isinstance(r['drug'], str) else ''}; genetics {r['c_genetics']:.2f}; "
             f"animal {r['c_animal']:.2f}; literature {r['c_literature']:.2f})",
             f"- Atlas target-likeness A = {r['A']:.3f} (cross-fitted; top drivers: {r['top_features']})",
             f"- Q1 where: max detection {r['max_pct_focus_label']:.1f}% of a focus label, {r['max_pct_outside']:.1f}% "
             f"outside; disease-state marker log2FC {r['state_up_lfc']:.2f}",
             f"- Q2 what: DE std effect inflamed vs healthy {r['de_primary_max']:.2f} ({int(r['n_up_primary'])} groups up, replicated); "
             f"within CD {r['de_within_cd_max']:.2f} ({int(r['n_up_within_cd'])} groups up); both contrasts: "
             f"{'yes' if r['both_contrasts_up'] else 'no'}; ligand-receptor score receptor {r['lr_receptor_score']:.2f} / "
             f"ligand {r['lr_ligand_score']:.2f}; TF activity {r['tf_activity_up']:.2f}",
             f"- Q3 drives: genetics {r['c_genetics']:.2f}; knockout z "
             f"{(f'{r.ko_z:.2f}' if r['ko_screened'] else 'not screened') if ko_available else 'not available'}",
             f"- Q4 targetable: receptor {bool(r['is_receptor'])}, ligand {bool(r['is_ligand'])}"]
    return "\n".join(lines)


def main():
    sc = load_module("20_score")
    sel = load_module("30_select")
    cmp_ = load_module("compare")
    feats, he = sc.load()
    t = pd.read_csv(OUT / "scores.csv", low_memory=False).set_index("gene")
    t = t.loc[feats.index]
    n_sup, fails = sel.corroboration(t)
    not_expr = (t[["max_pct_focus_label", "max_pct_outside"]].max(axis=1) < sel.MIN_PCT_ANY) & (t["c_genetics"] < sel.WEAK_GENETICS)
    t["_drop"] = t["hard_exclude"].fillna("").ne("") | fails | not_expr
    sets = cmp_.reference_sets()
    final = pd.read_csv(OUT / "v2_detail.csv")
    t["v2_rank"] = final.set_index("gene")["rank"].reindex(t.index)

    y = t["label"].to_numpy()
    H, neg = t["H"].to_numpy(), t["clinical_negative"].to_numpy()
    rows = [{"variant": "v2 (full)", **recall_row(final["gene"], sets)},
            {"variant": "human evidence only (A = 0.5)", **recall_row(select(t, score_fn(H, 0.5, neg), sel), sets)}]
    for fam, prefixes in FAMILIES.items():
        cols = [c for c in feats.columns if any(c.startswith(p) for p in prefixes)]
        if not cols or not feats[cols].abs().sum().sum():
            continue
        A = crossfit_logistic(feats.drop(columns=cols).to_numpy(float), y, N_SEEDS_ABL)
        rows.append({"variant": f"without {fam}", **recall_row(select(t, score_fn(H, A, neg), sel), sets)})
    abl = pd.DataFrame(rows)
    abl.to_csv(OUT / "ablation.csv", index=False)

    rng = np.random.default_rng(0)
    A = t["A"].to_numpy()
    base = set(final["gene"])
    freq = pd.Series(0, index=t.index)
    overlaps = []
    for _ in range(N_DRAWS):
        k = rng.uniform(0.5, 1.5, 4)
        top = select(t, score_fn(H, A, neg, 0.8 * k[0], 0.4 * k[1], 0.3 * k[2], 0.2 * k[3]), sel)
        freq[top] += 1
        overlaps.append(len(base & set(top)))
    freq = (freq / N_DRAWS).sort_values(ascending=False)
    freq[freq > 0].to_csv(OUT / "sensitivity_gene_freq.csv")

    h_rank = pd.Series(score_fn(H, 0.5, neg), index=t.index)[~t["_drop"]].rank(ascending=False)
    v_rank = t["score"][~t["_drop"]].rank(ascending=False)
    mv = pd.DataFrame({"rank_H_only": h_rank, "rank_v2_score": v_rank, "H": t["H"], "A": t["A"],
                       "top_features": t["top_features"]}).dropna(subset=["rank_v2_score"])
    mv["moved"] = mv["rank_H_only"] - mv["rank_v2_score"]
    in_play = mv[(mv["rank_H_only"] <= 200) | (mv["rank_v2_score"] <= 200)]
    in_play.sort_values("moved").to_csv(OUT / "movement.csv")
    entered = sorted(set(final["gene"]) - set(select(t, score_fn(H, 0.5, neg), sel)))
    left = sorted(set(select(t, score_fn(H, 0.5, neg), sel)) - set(final["gene"]))

    de_base = pd.read_csv(ROOT / "out/Ranking/pseudobulk/baseline_top100.csv")["gene"]
    why = []
    for g in de_base:
        if g in base:
            why.append((g, "kept in v2"))
        elif g not in t.index:
            why.append((g, "not in gene universe"))
        elif t.at[g, "hard_exclude"] == t.at[g, "hard_exclude"] and t.at[g, "hard_exclude"]:
            why.append((g, f"artefact: {t.at[g, 'hard_exclude']}"))
        elif t.at[g, "de_primary_max"] == 0 and t.at[g, "n_up_primary"] == 0:
            why.append((g, "data credit masked (stress / ambient / excluded in DE)"))
        elif fails[g]:
            why.append((g, "no human evidence and < 2 independent atlas lines"))
        else:
            why.append((g, "ranked below the top 100"))
    why = pd.DataFrame(why, columns=["gene", "reason"])

    ko_available = bool(t["ko_screened"].sum())
    weak = final[(final["c_clinical"] < 0.45) & (final["state_up_lfc"] > 0) & (final["both_contrasts_up"] > 0)
                 & ((final["is_receptor"] > 0) | (final["is_ligand"] > 0))]
    if ko_available:
        weak = weak[weak["ko_z"] > 2]
    example = weak["gene"].iloc[0] if len(weak) else None

    cv = pd.read_csv(OUT / "model_cv.csv")
    coef = pd.read_csv(OUT / "model_coefficients.csv", index_col=0)["coef_std"]
    rule_log = pd.read_csv(OUT / "clinical_rule_log.csv")
    states = pd.read_csv(OUT / "q1_states.csv")
    themes = pd.read_csv(OUT / "theme_counts.csv")
    L = ["# Ranking v2: Q7 report", "",
         "## Model (Q5)",
         f"- Labels: {int(y.sum())} genes with clinical evidence >= 0.45 after the generic clinical rules; "
         f"{len(y)} genes scored.",
         f"- Out-of-fold AUROC on clinical labels: logistic {cv['auc_logistic'].iloc[-1]:.3f}, "
         f"LightGBM {cv['auc_lightgbm'].iloc[-1]:.3f} (A uses the logistic model).",
         f"- AUROC of A on KEGG IBD-pathway genes never used as labels: {cv['auc_A_on_unlabeled_kegg'].iloc[-1]:.3f}.",
         f"- Largest positive standardised coefficients: {coef.tail(8).round(2).to_dict()}",
         f"- Largest negative: {coef.head(6).round(2).to_dict()}", "",
         "## Generic rules applied (Q1, Q4)",
         f"- Disease-enriched states (up vs Healthy r > 0.2, q < 0.05 AND up within CD r > 0.2, p < 0.05): "
         f"{', '.join(states.loc[states['disease'], 'subcluster'])}",
         f"- Depleted states: {', '.join(states.loc[states['depleted'], 'subcluster'])}",
         f"- Clinical-credit rules: {rule_log['rule'].value_counts().to_dict()}", "",
         "## Ablations (top-100 hits per reference set)", abl.to_string(index=False), "",
         "## Sensitivity (formula constants x U(0.5, 1.5), 500 draws)",
         f"- Top-100 overlap with v2: median {int(np.median(overlaps))}, 5th percentile {int(np.percentile(overlaps, 5))}",
         f"- Genes in the top 100 in >= 95% of draws: {int((freq >= 0.95).sum())}", "",
         "## Movement vs a human-evidence-only ranking",
         f"- Entered the top 100 thanks to atlas evidence: {', '.join(entered)}",
         f"- Left the top 100: {', '.join(left)}",
         "- Most promoted (rank gain, top drivers):"] + \
        [f"  - {g}: +{int(r.moved)} ({r.top_features})" for g, r in mv.sort_values("moved", ascending=False).head(10).iterrows()] + \
        ["- Most demoted:"] + \
        [f"  - {g}: {int(r.moved)} ({r.top_features})" for g, r in mv[mv["rank_H_only"] <= 150].sort_values("moved").head(10).iterrows()] + \
        ["", "## DE-baseline top 100: what happened to it",
         why["reason"].value_counts().to_string(), "",
         "Examples dropped: " + ", ".join(f"{g} ({r})" for g, r in why[why["reason"] != "kept in v2"].head(15).values), "",
         "## Functional themes in the top 100", themes.to_string(index=False), "",
         "## Example target cards",
         f"Automatic pick rule: highest-ranked gene with clinical < 0.45, disease-state marker, up in both contrasts, "
         f"receptor or ligand{', knockout z > 2' if ko_available else ''}. Pick: **{example}**", ""]
    for g in [x for x in [example, "OSMR", "OSM"] if x and x in t.index]:
        L += [card(g, t, ko_available), ""]
    (OUT / "report.md").write_text("\n".join(L), encoding="utf-8")
    print("\n".join(L[:40]))


if __name__ == "__main__":
    main()
