"""Describe cross-study agreement without conditioning on feature-level significance."""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

OUT = Path(__file__).resolve().parent
SOURCE = OUT.parents[1] / "P1修订/01_原生关联"


def main():
    effects = pd.read_csv(SOURCE / "cross-study-effects.csv.gz", dtype={"feature_id": str})
    metadata = pd.read_csv(SOURCE / "cross-study.csv")
    genes = effects.loc[effects.family.eq("gene")]
    assert len(genes) == 486361 and not genes.duplicated(["pair_id", "feature_id"]).any()
    rows = []
    for pair_id, part in genes.groupby("pair_id"):
        a, b = part.rho_a, part.rho_b
        assert np.isfinite(a).all() and np.isfinite(b).all()
        # Keep all signed native estimates, using average ranks for ties.
        rho = float(spearmanr(a, b).statistic)
        assert np.isclose(rho, a.rank().corr(b.rank()))
        rows.append(dict(pair_id=pair_id, n_genes=len(part), effect_rank_rho=rho))
    cols = ["pair_id", "study_a", "study_b", "drug_a", "drug_b", "group_id_a", "group_id_b",
            "donors_a", "donors_b", "common_features", "same_material", "nonzero_both", "same_direction"]
    result = metadata.loc[metadata.family.eq("gene"), cols].merge(pd.DataFrame(rows), validate="one_to_one")
    assert len(result) == 26 and result.n_genes.equals(result.common_features)
    result["same_sign_fraction"] = result.same_direction / result.nonzero_both
    result.to_csv(OUT / "cross-study-ranks.csv", index=False, encoding="utf-8-sig")
    print(result.effect_rank_rho.describe().to_string())
    print("Positive, negative:", (result.effect_rank_rho > 0).sum(), (result.effect_rank_rho < 0).sum())
    print(result.sort_values("effect_rank_rho").iloc[[0, -1]].to_string(index=False))


if __name__ == "__main__":
    main()

