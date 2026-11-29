import importlib.util
import shutil
from pathlib import Path

import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "out" / "Ranking"
SENS = OUT / "sensitivity_no025"
DE_SENS = OUT / "pseudobulk_sens_no025"


def load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "src" / "ranking" / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main():
    SENS.mkdir(parents=True, exist_ok=True)
    data = load("20_data_score")
    data.DE_DIR, data.OUT = DE_SENS, SENS / "data_score.csv"
    data.main()

    shutil.copy(OUT / "prior_score.csv", SENS / "prior_score.csv")
    fuse = load("40_fuse_and_validate")
    fuse.OUT = SENS
    fuse.W_DATA_GRID = [0.0, 0.7]
    fuse.main()

    ref = pd.read_csv(OUT / "data_score.csv").set_index("gene")["c_data"]
    alt = pd.read_csv(SENS / "data_score.csv").set_index("gene")["c_data"]
    common = ref.index.intersection(alt.index)
    rho = spearmanr(ref[common], alt[common]).statistic
    final = pd.read_csv(OUT / "ranking_final.csv")
    final_alt = pd.read_csv(SENS / "ranking_final.csv")
    supported = final.loc[final["c_data"] > 0, "gene"]
    summary = pd.DataFrame([{
        "spearman_c_data": rho,
        "genes_c_data_pos_ref": int((ref > 0).sum()),
        "genes_c_data_pos_no025": int((alt > 0).sum()),
        "top100_overlap": len(set(final["gene"]) & set(final_alt["gene"])),
        "top100_data_supported_still_supported": int((alt.reindex(supported).fillna(0) > 0).sum()),
        "top100_data_supported": len(supported),
        "top20_overlap": len(set(final["gene"].head(20)) & set(final_alt["gene"].head(20))),
    }])
    summary.to_csv(SENS / "summary.csv", index=False)
    print(summary.T.to_string())
    print("left the top 100:", sorted(set(final["gene"]) - set(final_alt["gene"])))
    print("entered:", sorted(set(final_alt["gene"]) - set(final["gene"])))


if __name__ == "__main__":
    main()
