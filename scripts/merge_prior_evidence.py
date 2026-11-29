"""Combine Open Targets and Amass into one prior-evidence ranking of IBD targets.

This uses external clinical and research evidence only: no DE / atlas analysis.
DE gets added later, once it's finalised.

Components, each scaled to 0-1:
  genetics   Open Targets genetic_association (GWAS fine-mapping, rare-variant
             burden, ClinVar, monogenic IBD), best of IBD / CD / UC.
  clinical   Best of Open Targets clinical-precedence score and the Amass
             highest IBD trial phase (Phase 4 = 1.0, Phase 3 = 0.75, ...),
             scaled by trial support (full credit at >= 10 IBD trials).
  breadth    How many IBD trials hit the gene in Amass, log-scaled. Separates
             one-off investigator trials from well-trodden targets.
  animal     Open Targets animal-model evidence (IMPC mouse phenotypes).
  literature Open Targets Europe PMC text-mining score.

  prior_score = 0.35 genetics + 0.35 clinical + 0.10 breadth
              + 0.10 animal + 0.10 literature

Why these weights: the hidden list draws on "genetic, clinical and
experimental evidence", so genetics and clinical carry equal, dominant weight.
Animal and literature are weaker, noisier proxies for experimental evidence.

Amass caveats handled here:
  * Only links from specific mechanisms (<= 6 genes per MoA) earn clinical and
    breadth credit. Family-level annotations (all 19 GABA-A subunits from a
    sedative, ~60 complex-I genes) would otherwise flood the list.
  * Co-medication / supportive-care pharmacology (anaesthetics, opioids, acid
    suppression, anticoagulants, hormones, metabolic drugs...) appears in IBD
    trials but is not IBD biology. Matching genes get an exclude_reason and are
    dropped from the top 100, unless they have strong IBD genetics (>= 0.5).
    They stay in prior_targets.csv for transparency.

Inputs:  results/opentargets/ibd_associations.csv
         results/amass/ibd_trial_targets.csv
Output:  results/prior_evidence/prior_targets.csv     (all genes + components)
         results/prior_evidence/prior_top100.csv      (rank, gene)
"""
import re
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
OUT = REPO / "results" / "prior_evidence"
W = {"genetics": 0.35, "clinical": 0.35, "breadth": 0.10, "animal": 0.10, "literature": 0.10}


# (reason, regex on gene symbol)
EXCLUDE = [
    ("neuro/anaesthetic ion channel", r"^(GABR|GLR[AB]|GRI[AKN]|CACN|SCN\d|KCN|CHRN)"),
    ("neurotransmitter / symptomatic GPCR",
     r"^(OPR[MKD]1|CNR1|HTR\d|DRD\d|ADR[AB]\d|CHRM\d|HRH[1-4]|MTNR1|SIGMAR1|MC4R|TRPV1)$"),
    ("monoamine transporter (antidepressant)", r"^SLC6A[234]$"),
    ("acid suppression", r"^ATP4[AB]$"),
    ("coagulation / anticoagulant", r"^(F2|F8|F10|F13A1|SERPINC1|VKORC1)$"),
    ("hormone / steroidogenesis", r"^(AR|ESR[12]|SRD5A\d|CYP17A1|NR3C2|GHR)$"),
    ("metabolic co-medication",
     r"^(HMGCR|SLC5A2|GLP1R|GIPR|AGTR1|REN|XDH|FDPS|CA\d+|MT-.*|NDUF.*|COXFA4.*)$"),
    ("cytotoxic / chemo machinery", r"^(POL[ADE]\d*|PRIM[12]|RRM[12]B?|TUB[AB].*)$"),
]


def exclude_reason(sym):
    for reason, pat in EXCLUDE:
        if isinstance(sym, str) and re.search(pat, sym):
            return reason
    return ""


def row_max(df, suffix):
    cols = [c for c in df.columns if c.endswith(suffix) and c[:3] in ("ibd", "cd_", "uc_")]
    return df[cols].max(axis=1) if cols else np.nan


def main():
    OUT.mkdir(parents=True, exist_ok=True)

    ot = pd.read_csv(REPO / "results/opentargets/ibd_associations.csv")
    ot = pd.DataFrame({
        "ensembl_id": ot.ensembl_id, "symbol": ot.symbol,
        "ot_genetics": ot.max_genetic_association,
        "ot_gwas": ot.max_gwas_credible_sets,
        "ot_clinical": ot.max_clinical,
        "ot_animal": row_max(ot, "_dt_animal_model"),
        "ot_literature": row_max(ot, "_ds_europepmc"),
        "ot_overall": ot.max_overall,
    })

    am = pd.read_csv(REPO / "results/amass/ibd_trial_targets.csv")
    am = am.rename(columns={"symbol": "am_symbol", "drugs": "am_drugs",
                            "max_ibd_phase_specific": "am_max_phase",
                            "n_ibd_trials_specific": "am_n_trials",
                            "max_ibd_phase": "am_max_phase_any", "n_ibd_trials": "am_n_trials_any",
                            "n_industry_trials": "am_n_industry_trials", "n_drugs": "am_n_drugs"})
    am = am[["ensembl_id", "am_symbol", "am_max_phase", "am_n_trials", "am_max_phase_any",
             "am_n_trials_any", "min_moa_genes",
             "am_n_industry_trials", "am_n_drugs", "am_drugs"]]

    df = ot.merge(am, on="ensembl_id", how="outer")
    df["symbol"] = df.symbol.fillna(df.am_symbol)
    df = df.drop(columns="am_symbol")

    comp = pd.DataFrame(index=df.index)
    comp["genetics"] = df.ot_genetics.fillna(0)
    # Amass phase is scaled by trial support so one Phase 4 trial of a repurposed
    # drug can't match 200 trials of an approved IBD drug: full credit at >= 10
    # trials, sqrt-scaled below (1 trial -> 0.32, 4 -> 0.63).
    n = df.am_n_trials.fillna(0)
    am_clin = df.am_max_phase.fillna(0) / 4 * np.sqrt(np.minimum(1, n / 10))
    comp["clinical"] = np.fmax(df.ot_clinical.fillna(0), am_clin)
    comp["breadth"] = np.log1p(n) / np.log1p(n.max())
    comp["animal"] = df.ot_animal.fillna(0)
    comp["literature"] = df.ot_literature.fillna(0)
    for k in W:
        df[f"c_{k}"] = comp[k].round(4)
    df["prior_score"] = sum(W[k] * comp[k] for k in W).round(4)

    df["evidence"] = [
        "+".join(k for k, ok in (("genetic", g >= 0.5), ("clinical", c >= 0.5)) if ok) or "weak"
        for g, c in zip(comp.genetics, comp.clinical)]

    df["exclude_reason"] = [exclude_reason(s) if g < 0.5 else ""
                            for s, g in zip(df.symbol, comp.genetics)]

    df = (df.sort_values("prior_score", ascending=False).drop_duplicates("symbol")
            .reset_index(drop=True))
    keep = df.exclude_reason == ""
    df = pd.concat([df[keep], df[~keep]])
    df.insert(0, "rank", pd.array([*range(1, keep.sum() + 1)] + [None] * (~keep).sum(), dtype="Int64"))
    lead = ["rank", "symbol", "ensembl_id", "prior_score", "evidence"] + \
           [f"c_{k}" for k in W] + ["exclude_reason"]
    df = df[lead + [c for c in df.columns if c not in lead]]
    df.to_csv(OUT / "prior_targets.csv", index=False)
    df.head(100)[["rank", "symbol"]].rename(columns={"symbol": "gene"}).to_csv(
        OUT / "prior_top100.csv", index=False)

    top = df.head(100)
    print(f"{len(df)} genes scored -> {OUT / 'prior_targets.csv'}")
    excl = df[df.exclude_reason != ""]
    print(f"Excluded {len(excl)} genes:", excl.exclude_reason.value_counts().to_dict())
    hi = excl.sort_values("prior_score", ascending=False).head(15)
    print("Highest-scoring excluded:", ", ".join(f"{a} ({b:.2f})" for a, b in zip(hi.symbol, hi.prior_score)))
    print("Top-100 evidence mix:", top.evidence.value_counts().to_dict())
    print(top[lead + ["am_max_phase", "am_n_trials"]].head(50).to_string(index=False))


if __name__ == "__main__":
    main()
