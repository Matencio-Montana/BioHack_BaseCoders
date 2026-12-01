"""Rebuild the ligand-receptor pair table (lr_pairs.csv) for the demo.

Same code and seed as scripts/ligand_receptor.py (pair scoring + permutation null), but it stops
after the pair table and reads the tracked snapshots, so it needs only results/pseudobulk/.
Run from the repo root:  python demo/build_lr_pairs.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
import ligand_receptor as lr  # noqa: E402

RESOURCE = REPO / "reference_inputs" / "lr_resource" / "omni_resource.csv"
OUT = REPO / "demo" / "data"


def load_pairs(genes):
    (OUT / "resource").mkdir(parents=True, exist_ok=True)
    link = OUT / "resource" / "omni_resource.csv"
    if not link.exists():
        link.write_bytes(RESOURCE.read_bytes())
    lr.OUT = OUT
    return lr.load_pairs(genes)


def main():
    rng = np.random.default_rng(lr.SEED)
    det = pd.read_csv(REPO / "reference_inputs/final/detection.csv", index_col="gene")
    genes = det.index
    pairs = load_pairs(genes)
    sc = lr.Scorer(pairs, genes)
    st = {s: lr.side_stats(s) for s in lr.SIDES}
    eff = {s: st[s]["eff"].reindex(genes).fillna(0.0).to_numpy() for s in lr.SIDES}
    dpc = {s: det[lr.DET_COLS[s]].max(axis=1).to_numpy() for s in lr.SIDES}
    bins = {}
    for s in lr.SIDES:
        tested = genes.isin(st[s].index)
        q = pd.qcut(pd.Series(dpc[s][tested]).rank(method="first"), 10, labels=False).to_numpy()
        b = np.full(len(genes), -1)
        b[tested] = q
        bins[s] = b
    rows = []
    for snd, rcv in lr.DIRECTIONS:
        obs, qual, lig, dmin, bonus = sc.score(eff[snd], eff[rcv], dpc[rcv])
        ge = np.zeros(sc.n)
        for _ in range(lr.N_PERM):
            null, *_ = sc.score(lr.shuffle_within_bins(eff[snd], bins[snd], rng),
                                lr.shuffle_within_bins(eff[rcv], bins[rcv], rng), dpc[rcv])
            ge += null >= obs
        p = (1 + ge) / (1 + lr.N_PERM)
        d = pairs[["ligand", "receptor", "n_resources"]].copy()
        d["direction"] = f"{snd}->{rcv}"
        d["pair_score"], d["qualifies"], d["p_null"] = obs, qual, np.where(qual, p, np.nan)
        d["ligand_effect"], d["receptor_min_det_pct"], d["receptor_effect_if_up"] = lig, dmin, bonus
        d["ligand_replicated"] = [all(bool(st[snd]["replicated"].get(g, False)) for g in s) for s in pairs["lig_sub"]]
        d["supported"] = d["qualifies"] & (d["p_null"] < lr.P_NULL)
        d["strong"] = (d["supported"] & (d["receptor_effect_if_up"] > 0) & d["ligand_replicated"]
                       & (d["n_resources"] >= lr.MIN_RESOURCES))
        d["rank_in_direction"] = d["pair_score"].rank(ascending=False, method="min").astype(int)
        d["n_pairs_in_direction"] = len(d)
        rows.append(d)
    allp = pd.concat(rows, ignore_index=True)
    qualp = allp[allp["qualifies"]].sort_values("pair_score", ascending=False)
    qualp.round(4).to_csv(OUT / "lr_pairs.csv", index=False)
    (OUT / "resource" / "omni_resource.csv").unlink()
    (OUT / "resource").rmdir()
    print(f"{len(pairs):,} known pairs; {len(qualp)} qualify; {int(allp['strong'].sum())} strong -> {OUT / 'lr_pairs.csv'}")


if __name__ == "__main__":
    main()
