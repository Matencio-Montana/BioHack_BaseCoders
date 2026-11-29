"""Seven-question pipeline, Q1-Q5: per-question gene tables, cross-fitted logistic score, free and anchored top 100.

Usage (from repo root): python src/pipeline/run_7q.py
"""
import json
import re
import shutil
import time
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[2]
IN = ROOT / "out/RankingV2"
OUT = ROOT / "out/pipeline"
SUB = ROOT / "submissions"
SUB1 = ROOT / "Submission_1_actually_submited.csv"
GO_CACHE = IN / "cache/go_bp_2023.json"

LABEL_MIN_CLINICAL = 0.45
N_FOLDS, N_SEEDS, N_SEEDS_ABLATION = 5, 20, 5
LOGISTIC_C = 0.1
H_BASE, H_SPAN, A_NEW, NEG = 0.8, 0.4, 0.3, 0.2
KO_Z_HIT = 2.0
GENETICS_PASS = 0.5
MIN_PCT_ANY = 0.25

TOP, FIXED_TOP, POOL = 100, 60, 300
PROTECT_H = 0.5
WEAK_CLINICAL, WEAK_GENETICS = 0.45, 0.5
LAMBDA = 0.8
MIN_THEME = 3
THEME_POOL = 500
GUARANTEE_CLINICAL = 0.8
EXCLUSION_REPORT_TOP = 300

N_OUTGOING_POOL, MAX_SWAPS, MIN_SWAP_GAIN = 30, 10, 0.05

ARTEFACTS = {
    "mitochondrial": r"^MT-",
    "ribosomal": r"^(RPL|RPS|MRPL|MRPS)\d|^RPLP\d$",
    "immunoglobulin": r"^(IG[HKL][VDJC]|IGH[AGMDE]P?\d*$|JCHAIN$)",
    "haemoglobin": r"^HB[ABDEGMQZ]\d?$",
    "unannotated_or_ncRNA": r"^(A[CLP]\d{6}\.\d+|LINC\d+|.*-AS\d|MIR\d+.*HG|SNHG\d+|MALAT1|NEAT1|PVT1|XIST)$",
    "epithelial_ambient": r"^(DEFA5|DEFA6|REG[134][AB]?|PLA2G2A|OLFM4|FABP[126]|APOA[14]|RBP2)$",
}
THEMES = {
    "TNF / NF-kB": r"tumor necrosis factor|NF-kappaB|I-kappaB",
    "JAK-STAT / cytokine": r"JAK-STAT|STAT cascade|cytokine-mediated signaling",
    "IL-23 / Th17 / T-cell": r"T-helper 17|T cell differentiation|interleukin-23|interleukin-12",
    "Innate / microbial sensing": r"pattern recognition receptor|NOD|toll-like receptor|response to bacterium",
    "Autophagy": r"autophag",
    "Leukocyte trafficking": r"leukocyte migration|chemotaxis|integrin-mediated|leukocyte cell-cell adhesion",
    "IL-10 / regulation": r"interleukin-10|regulatory T cell|negative regulation of inflammatory response",
    "Epithelial barrier": r"epithelial cell differentiation|cell-cell junction|tight junction|bicellular tight",
    "Fibrosis / ECM": r"extracellular matrix organization|collagen fibril|fibroblast proliferation",
}

REF_COLS = ["pct_ref_B_cell", "pct_ref_Enterocyte", "pct_ref_Mesenchymal", "pct_ref_Myeloid",
            "pct_ref_Plasma_B_cell", "pct_ref_Secretory", "pct_ref_Stem_cell", "pct_ref_T_cell"]
GROUPS = {
    "q1": ["max_pct_focus_label", "pct_all_focus", "marker_specificity", *REF_COLS, "max_pct_outside",
           "focus_specificity", "disease_population_marker", "state_up_lfc", "state_down_lfc"],
    "q2": ["de_primary_max", "de_primary_min", "n_up_primary", "n_down_primary", "de_within_cd_max",
           "de_within_cd_min", "n_up_within_cd", "n_down_within_cd", "both_contrasts_up", "both_contrasts_down",
           "tf_activity_up", "tf_activity_down", "n_active_footprints", "lr_receptor_score", "lr_ligand_score"],
    "q3": ["ko_pct", "ko_screened"],
    "q4": ["is_ligand", "is_receptor", "gene_filter_keep"],
}
FEATURES = [c for cols in GROUPS.values() for c in cols]
DE_ONLY = [c for c in GROUPS["q2"] if c.startswith(("de_", "n_up", "n_down", "both_"))]


def artefact(gene):
    for name, pat in ARTEFACTS.items():
        if re.search(pat, gene):
            return name
    return ""


def pct_nonzero(s):
    s = pd.Series(s, dtype=float)
    out = pd.Series(0.0, index=s.index)
    nz = s != 0
    out[nz] = s[nz].rank(pct=True)
    return out


def rank_pct(a):
    return pd.Series(a).rank(pct=True).to_numpy()


def load():
    feats = pd.read_csv(IN / "features.csv", index_col="gene")
    he = pd.read_csv(IN / "human_evidence.csv").drop_duplicates("gene").set_index("gene")
    idx = feats.index.union(he.index)
    feats = feats.reindex(idx).fillna(0)
    he = he.reindex(idx)
    for c in ["H", "c_clinical", "c_clinical_raw", "c_genetics", "c_animal", "c_literature", "clinical_negative"]:
        he[c] = he[c].fillna(0)
    for c in ["drug", "stage"]:
        he[c] = he[c].fillna("")
    return feats, he


def build_q1(f):
    q = f[["state_up_lfc", "state_down_lfc", "focus_specificity", "marker_specificity", "max_pct_focus_label",
           "max_pct_outside", *REF_COLS]].copy()
    q["state_pct"] = pct_nonzero(f["state_up_lfc"])
    q["focus_spec_pct"] = pct_nonzero(f["focus_specificity"])
    q["marker_spec_pct"] = pct_nonzero(f["marker_specificity"])
    q["q1_score"] = 0.5 * q["state_pct"] + 0.25 * q["focus_spec_pct"] + 0.25 * q["marker_spec_pct"]
    comp = pd.concat([f["max_pct_focus_label"].rename("focus"),
                      f[REF_COLS].rename(columns=lambda c: c.replace("pct_ref_", ""))], axis=1)
    q["top_compartment"] = np.where(comp.max(axis=1) > 0, comp.idxmax(axis=1), "")
    q["top_compartment_pct"] = comp.max(axis=1)
    q["expressed"] = f[["max_pct_focus_label", "max_pct_outside"]].max(axis=1) >= MIN_PCT_ANY
    q["q1_pass"] = (f["state_up_lfc"] > 0) & q["expressed"]
    q["reason_q1"] = [
        f"state_up_lfc={r.state_up_lfc:.2f}; focus_spec={r.focus_specificity:.2f}; marker_spec={r.marker_specificity:.2f}; "
        f"pct focus={r.max_pct_focus_label:.1f}% outside={r.max_pct_outside:.1f}%; top={r.top_compartment or 'none'} "
        f"{r.top_compartment_pct:.1f}%" for r in q.itertuples()]
    return q


def direction(r):
    up = r.both_contrasts_up > 0 or r.n_up_primary > r.n_down_primary
    down = r.both_contrasts_down > 0 or r.n_down_primary > r.n_up_primary
    if up and down:
        return "mixed"
    return "up" if up else "down" if down else "none"


def build_q2(f):
    q = f[GROUPS["q2"]].copy()
    de_primary_mag = np.maximum(f["de_primary_max"].clip(lower=0), (-f["de_primary_min"]).clip(lower=0))
    de_cd_mag = np.maximum(f["de_within_cd_max"].clip(lower=0), (-f["de_within_cd_min"]).clip(lower=0))
    q["de_primary_pct"] = pct_nonzero(de_primary_mag)
    q["de_within_cd_pct"] = pct_nonzero(de_cd_mag)
    q["regulator_pct"] = pct_nonzero(f[["tf_activity_up", "tf_activity_down"]].max(axis=1))
    q["lr_pct"] = pct_nonzero(f[["lr_receptor_score", "lr_ligand_score"]].max(axis=1))
    q["q2_score"] = (0.25 * q["de_primary_pct"] + 0.25 * q["de_within_cd_pct"] + 0.25 * q["regulator_pct"]
                     + 0.25 * q["lr_pct"])
    q["direction"] = [direction(r) for r in f.itertuples()]
    q["q2_pass"] = ((f["both_contrasts_up"] > 0) | (f["n_up_primary"] >= 2) | (f["tf_activity_up"] > 0)
                    | (f["lr_receptor_score"] > 0) | (f["lr_ligand_score"] > 0))
    q["reason_q2"] = [
        f"{d}; DE primary {r.de_primary_min:+.2f}/{r.de_primary_max:+.2f} (up {r.n_up_primary:.0f}, down {r.n_down_primary:.0f}); "
        f"within-CD {r.de_within_cd_min:+.2f}/{r.de_within_cd_max:+.2f} (up {r.n_up_within_cd:.0f}, down {r.n_down_within_cd:.0f}); "
        f"both up={r.both_contrasts_up:.0f} down={r.both_contrasts_down:.0f}; TF up={r.tf_activity_up:.2f} "
        f"down={r.tf_activity_down:.2f}; footprints={r.n_active_footprints:.0f}; LR rec={r.lr_receptor_score:.2f} "
        f"lig={r.lr_ligand_score:.2f}" for d, r in zip(q["direction"], f.itertuples())]
    return q


def ko_percentile(f):
    screened = f["ko_screened"] == 1
    out = pd.Series(0.0, index=f.index)
    out[screened] = f.loc[screened, "ko_z"].rank(pct=True)
    return out


def build_q3(f, he):
    q = f[["ko_z", "ko_screened"]].copy()
    q["ko_pct"] = ko_percentile(f)
    q["c_genetics"] = he["c_genetics"]
    ko_hit = q["ko_z"] > KO_Z_HIT
    q["q3_score"] = 1 - (1 - q["ko_pct"] * ko_hit) * (1 - q["c_genetics"])
    q["q3_pass"] = ko_hit | (q["c_genetics"] >= GENETICS_PASS)
    q["reason_q3"] = [
        (f"knockout z={r.ko_z:.2f} (pct {r.ko_pct:.2f} of screened)" if r.ko_screened == 1 else "not screened")
        + f"; genetics={r.c_genetics:.2f}" for r in q.itertuples()]
    return q


def build_q4(f, he, hard_exclude, not_expressed):
    q = he[["c_clinical", "c_clinical_raw", "clinical_negative", "drug", "stage"]].copy()
    q["hard_exclude"] = hard_exclude
    q["not_expressed"] = not_expressed
    q["has_any_drug"] = q["c_clinical_raw"] > 0
    q["q4_pass"] = (q["hard_exclude"] == "") & ~q["not_expressed"] & (q["clinical_negative"] == 0)
    q["q4_score"] = q["q4_pass"] * (0.7 * q["c_clinical"] + 0.3 * q["has_any_drug"])
    reasons = []
    for r in q.itertuples():
        bits = [f"clinical={r.c_clinical:.2f} (raw {r.c_clinical_raw:.2f})"]
        bits.append(f"{r.drug} {r.stage}" if r.drug else "no drug")
        bits.append("tractability proxy=any drug" if r.has_any_drug else "no tractability data (proxy=any drug: none)")
        if r.clinical_negative:
            bits.append("negative clinical evidence")
        if r.hard_exclude:
            bits.append(f"artefact:{r.hard_exclude}")
        if r.not_expressed:
            bits.append(f"not expressed (<{MIN_PCT_ANY}% everywhere, genetics<{WEAK_GENETICS})")
        reasons.append("; ".join(bits))
    q["reason_q4"] = reasons
    return q


def logistic():
    return make_pipeline(StandardScaler(), LogisticRegression(C=LOGISTIC_C, class_weight="balanced", max_iter=2000))


def cross_fit(X, y, n_seeds):
    oof = np.zeros((n_seeds, len(y)))
    for s in range(n_seeds):
        for tr, te in StratifiedKFold(N_FOLDS, shuffle=True, random_state=s).split(X, y):
            oof[s, te] = logistic().fit(X[tr], y[tr]).predict_proba(X[te])[:, 1]
    return oof


def corroboration(t):
    fam_de = (t["both_contrasts_up"] > 0) | (t["n_up_primary"] >= 2)
    fam_state = t["state_up_lfc"] > 0
    fam_reg = (t["tf_activity_up"] > 0) | (t["lr_receptor_score"] > 0) | (t["lr_ligand_score"] > 0)
    fam_ko = t["ko_z"] > KO_Z_HIT
    n = fam_de.astype(int) + fam_state.astype(int) + fam_reg.astype(int) + fam_ko.astype(int)
    weak = (t["c_clinical"] < WEAK_CLINICAL) & (t["c_genetics"] < WEAK_GENETICS) & (t["H"] < PROTECT_H)
    return n, weak & (n < 2)


def go_library():
    return json.loads(GO_CACHE.read_text())


def gene_terms(lib, genes):
    gset = set(genes)
    out = {g: set() for g in genes}
    for term, members in lib.items():
        for g in gset.intersection(members):
            out[g].add(term)
    return out


def theme_members(lib, genes):
    out = {}
    for theme, pat in THEMES.items():
        rx = re.compile(pat, re.I)
        members = set()
        for term, gs in lib.items():
            if rx.search(term):
                members |= set(gs)
        out[theme] = members & set(genes)
    return out


def mmr_fill(selected, candidates, scores, terms, k):
    chosen = list(selected)
    pool = list(candidates)
    smax = max(scores[g] for g in pool) if pool else 1
    while pool and len(chosen) < len(selected) + k:
        def mmr(g):
            sim = max((len(terms[g] & terms[c]) / len(terms[g] | terms[c]) if terms[g] | terms[c] else 0)
                      for c in chosen) if chosen else 0
            return LAMBDA * scores[g] / smax - (1 - LAMBDA) * sim
        best = max(pool, key=mmr)
        chosen.append(best)
        pool.remove(best)
    return chosen


def select_free(cand, lib):
    guaranteed = [g for g in cand.index if cand.at[g, "c_clinical"] >= GUARANTEE_CLINICAL]
    pool = cand.head(max(POOL, THEME_POOL))
    pool = cand.loc[list(dict.fromkeys(list(pool.index) + guaranteed))]
    terms = gene_terms(lib, pool.index)
    scores = pool["score"].to_dict()
    top = guaranteed + [g for g in pool.index if g not in guaranteed][:TOP - len(guaranteed)]
    top = sorted(top, key=lambda g: -scores[g])
    protected = top[:FIXED_TOP] + [g for g in top[FIXED_TOP:] if pool.at[g, "H"] >= PROTECT_H or g in guaranteed]
    free = [g for g in pool.index[:POOL] if g not in protected and pool.at[g, "H"] < PROTECT_H and g not in guaranteed]
    chosen = mmr_fill(protected, free, scores, terms, TOP - len(protected))

    members = theme_members(lib, pool.index)
    added = []
    for genes in members.values():
        need = MIN_THEME - sum(g in genes for g in chosen)
        if need <= 0:
            continue
        extra = [g for g in pool.index if g in genes and g not in chosen][:need]
        removable = sorted([g for g in chosen[FIXED_TOP:] if pool.at[g, "H"] < PROTECT_H and g not in added],
                           key=lambda g: scores[g])
        for g in extra:
            if not removable:
                break
            chosen.remove(removable.pop(0))
            chosen.append(g)
            added.append(g)
    return sorted(chosen, key=lambda g: -scores[g]), added, len(guaranteed), TOP - len(protected)


def select_anchored(t, sub1, free):
    current = list(sub1)
    sub1_set = set(sub1)
    outgoing = [g for g in sorted(sub1, key=lambda g: t.at[g, "score"])[:N_OUTGOING_POOL]
                if t.at[g, "c_clinical"] < GUARANTEE_CLINICAL]
    # Approved/Phase 3 genes (the free list's guarantee) go first so none is left out by the swap cap.
    incoming = sorted([g for g in free if g not in sub1_set and t.at[g, "q4_pass"]],
                      key=lambda g: (t.at[g, "c_clinical"] < GUARANTEE_CLINICAL, -t.at[g, "score"]))
    swaps = []
    for g_in, g_out in zip(incoming, outgoing):
        gain = t.at[g_in, "score"] - t.at[g_out, "score"]
        if gain <= MIN_SWAP_GAIN or len(swaps) >= MAX_SWAPS:
            break
        current[current.index(g_out)] = g_in
        swaps.append({"gene_in": g_in, "gene_out": g_out, "score_in": t.at[g_in, "score"],
                      "score_out": t.at[g_out, "score"], "gain": gain,
                      "reason": f"in: H={t.at[g_in, 'H']:.2f} A={t.at[g_in, 'A']:.2f}, {t.at[g_in, 'reason_q4']} | "
                                f"out: H={t.at[g_out, 'H']:.2f} A={t.at[g_out, 'A']:.2f}, among submission 1's "
                                f"{N_OUTGOING_POOL} lowest v2 scores"})
    return sorted(current, key=lambda g: -t.at[g, "score"]), pd.DataFrame(swaps)


def write_list(genes, path):
    assert len(genes) == TOP and len(set(genes)) == TOP
    pd.DataFrame({"rank": np.arange(1, TOP + 1), "gene": genes}).to_csv(path, index=False)


def exclusion_reason(r):
    if r.hard_exclude:
        return "hard_exclude", f"artefact pattern: {r.hard_exclude}"
    if r.not_expressed:
        return "not_expressed", (f"max pct {max(r.max_pct_focus_label, r.max_pct_outside):.2f}% < {MIN_PCT_ANY}% "
                                 f"in every compartment and genetics {r.c_genetics:.2f} < {WEAK_GENETICS}")
    return "fails_corroboration", (f"clinical {r.c_clinical:.2f}, genetics {r.c_genetics:.2f}, H {r.H:.2f} with "
                                   f"{r.n_support_families} support families (< 2)")


def ablation(F, y):
    sets = {"all": FEATURES, "de_only": DE_ONLY}
    sets.update({f"drop_{k}": [c for c in FEATURES if c not in cols] for k, cols in GROUPS.items()})
    rows = []
    for name, cols in sets.items():
        oof = cross_fit(F[cols].to_numpy(dtype=float), y, N_SEEDS_ABLATION)
        aucs = [roc_auc_score(y, o) for o in oof]
        rows.append({"feature_set": name, "n_features": len(cols), "auc_mean": np.mean(aucs), "auc_std": np.std(aucs)})
    return pd.DataFrame(rows)


def main(run_ablation=True):
    t0 = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    shutil.copy(IN / "q1_states.csv", OUT / "q1_states.csv")
    feats, he = load()
    genes = feats.index
    hard_exclude = pd.Series([artefact(g) for g in genes], index=genes)
    not_expressed = ((feats[["max_pct_focus_label", "max_pct_outside"]].max(axis=1) < MIN_PCT_ANY)
                     & (he["c_genetics"] < WEAK_GENETICS))

    q1, q2, q3 = build_q1(feats), build_q2(feats), build_q3(feats, he)
    q4 = build_q4(feats, he, hard_exclude, not_expressed)
    for k, q in enumerate([q1, q2, q3, q4], 1):
        q.rename_axis("gene").to_csv(OUT / f"q{k}_gene.csv")

    F = feats.drop(columns="ko_z").assign(ko_pct=q3["ko_pct"])[FEATURES]
    X = F.to_numpy(dtype=float)
    y = (he["c_clinical"] >= LABEL_MIN_CLINICAL).astype(int).to_numpy()
    oof = cross_fit(X, y, N_SEEDS)
    cv = pd.DataFrame({"seed": [str(s) for s in range(N_SEEDS)], "auc_logistic": [roc_auc_score(y, o) for o in oof]})
    cv.loc[len(cv)] = {"seed": "mean", "auc_logistic": cv["auc_logistic"].mean()}
    cv.to_csv(OUT / "model_cv.csv", index=False)
    p_logistic = oof.mean(0)
    A = rank_pct(p_logistic)
    A_spread = np.apply_along_axis(rank_pct, 1, oof).std(0)

    full = logistic().fit(X, y)
    coef = full[-1].coef_[0]
    group_of = {c: k for k, cols in GROUPS.items() for c in cols}
    coefs = pd.DataFrame({"feature": FEATURES, "coef_std": coef, "group": [group_of[c] for c in FEATURES]})
    coefs.sort_values("coef_std", ascending=False).to_csv(OUT / "model_coefficients.csv", index=False)
    contrib = pd.DataFrame(full[0].transform(X) * coef, index=genes, columns=FEATURES)

    H = he["H"].to_numpy()
    score = H * (H_BASE + H_SPAN * A) + A_NEW * A * (1 - H) - NEG * he["clinical_negative"].to_numpy()
    t = pd.DataFrame({"gene": genes, "score": score, "H": H, "A": A, "A_spread": A_spread,
                      "p_logistic": p_logistic, "label": y}, index=genes)
    for k, cols in GROUPS.items():
        t[f"contrib_{k}"] = contrib[cols].sum(axis=1)
    t = t.join(he[["c_clinical", "c_clinical_raw", "c_genetics", "c_animal", "c_literature", "clinical_negative",
                   "drug", "stage"]])
    t["hard_exclude"] = hard_exclude
    t = t.join(feats.drop(columns=["ko_z", "ko_screened"])).join(q3[["ko_z", "ko_pct", "ko_screened"]])
    t["n_support_families"], t["fails_corroboration"] = corroboration(t)
    t["not_expressed"] = not_expressed
    t["eligible"] = (t["hard_exclude"] == "") & ~t["fails_corroboration"] & ~t["not_expressed"]
    for k, q in enumerate([q1, q2, q3, q4], 1):
        t[f"q{k}_pass"] = q[f"q{k}_pass"]
        t[f"q{k}_score"] = q[f"q{k}_score"]
    t["reason_q4"] = q4["reason_q4"]
    t = t.sort_values("score", ascending=False)

    cand = t[t["eligible"]]
    lib = go_library()
    free, theme_added, n_guaranteed, n_mmr = select_free(cand, lib)
    sub1 = pd.read_csv(SUB1).sort_values("rank")["gene"].tolist()
    anchored, swaps = select_anchored(t, sub1, free)
    reordered = sorted(sub1, key=lambda g: -t.at[g, "score"])
    write_list(free, SUB / "submission_v2_free.csv")
    write_list(anchored, SUB / "submission_v2_anchored.csv")
    write_list(reordered, SUB / "submission_v2_sub1_reordered.csv")
    swaps.to_csv(OUT / "swaps.csv", index=False)

    removed = t.head(EXCLUSION_REPORT_TOP)
    removed = removed[~removed["eligible"]]
    excl = pd.DataFrame([(r.gene, r.score, r.H, *exclusion_reason(r)) for r in removed.itertuples()],
                        columns=["gene", "score", "H", "rule", "reason"])
    excl.insert(0, "unconstrained_rank", [t.index.get_loc(g) + 1 for g in excl["gene"]])
    excl.to_csv(OUT / "exclusions.csv", index=False)

    for name, lst in [("anchored", anchored), ("free", free), ("reordered", reordered)]:
        t[f"rank_{name}"] = t["gene"].map({g: i + 1 for i, g in enumerate(lst)})
    t["in_submission1"] = t["gene"].isin(sub1)
    t["in_anchored"] = t["gene"].isin(anchored)
    t["in_free"] = t["gene"].isin(free)
    t["theme_added_free"] = t["gene"].isin(theme_added)
    lead = ["gene", "score", "H", "A", "A_spread", "p_logistic", "label", "contrib_q1", "contrib_q2", "contrib_q3",
            "contrib_q4", "in_submission1", "in_anchored", "in_free", "rank_anchored", "rank_free", "rank_reordered",
            "c_clinical", "c_clinical_raw", "c_genetics", "c_animal", "c_literature", "clinical_negative", "drug",
            "stage", "hard_exclude", "fails_corroboration", "not_expressed", "eligible", "n_support_families", "ko_z",
            "ko_pct", "q1_pass", "q2_pass", "q3_pass", "q4_pass", "q1_score", "q2_score", "q3_score", "q4_score"]
    t[lead + [c for c in t.columns if c not in lead and c != "reason_q4"]].to_csv(OUT / "q5_scores.csv", index=False)

    approved = t[t["c_clinical"] >= GUARANTEE_CLINICAL]
    print(f"genes {len(t)}, positives {y.sum()}, mean OOF AUROC {cv['auc_logistic'].iloc[-1]:.3f}")
    print("top 6 coefficients:", coefs.sort_values("coef_std", ascending=False).head(6)[["feature", "coef_std", "group"]]
          .round(3).to_dict("records"))
    print("bottom 3 coefficients:", coefs.sort_values("coef_std").head(3)[["feature", "coef_std"]].round(3).to_dict("records"))
    print(f"eligible {int(t['eligible'].sum())}; hard_exclude {int((t['hard_exclude'] != '').sum())}; "
          f"fails_corroboration {int(t['fails_corroboration'].sum())}; not_expressed {int(t['not_expressed'].sum())}")
    print(f"free: guaranteed {n_guaranteed}, MMR slots {n_mmr}, theme added {theme_added}")
    print("swaps:\n" + (swaps[["gene_in", "gene_out", "score_in", "score_out", "gain"]].round(3).to_string(index=False)
                        if len(swaps) else "none"))
    sub1_set = set(sub1)
    for name, lst in [("anchored", anchored), ("free", free), ("reordered", reordered)]:
        missing = [g for g in approved.index if g not in lst]
        missing_elig = [g for g in missing if t.at[g, "eligible"]]
        print(f"{name}: overlap with submission 1 = {len(sub1_set & set(lst))}; c_clinical>={GUARANTEE_CLINICAL} "
              f"not in list = {len(missing)} {missing} (eligible among them {len(missing_elig)})")
    print("anchored top 30:", ", ".join(anchored[:30]))
    cols = ["rank_anchored", "rank_free", "rank_reordered", "score", "H", "A", "A_spread", "ko_z", "ko_pct",
            "c_genetics", "contrib_q1", "contrib_q2", "contrib_q3", "contrib_q4", "q1_pass", "q2_pass", "q3_pass", "q4_pass"]
    print("OSMR:", t.loc["OSMR", cols].to_dict() if "OSMR" in t.index else "absent")
    print(f"main outputs done in {time.time() - t0:.0f} s")

    if run_ablation:
        abl = ablation(F, y)
        abl.to_csv(OUT / "q5_ablation.csv", index=False)
        print(abl.round(3).to_string(index=False))
    (OUT / "DONE_A").write_text("")
    print(f"total {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
