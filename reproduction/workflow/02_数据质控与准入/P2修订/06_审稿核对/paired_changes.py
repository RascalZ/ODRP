"""Paired uncertainty for the change in concordance on the same held-out donors."""
import numpy as np
import pandas as pd

from sensitivity import OUT, P1, original, threadpool_limits


def main():
    definitions = pd.read_csv(OUT / "ranked-signatures.csv")
    phenotypes = pd.read_csv(P1 / "逐株_亚型周期签名与药敏.csv", float_precision="round_trip")
    reference = pd.read_csv(OUT / "external-concordance.csv")
    timing = pd.read_csv(next(original.NEW.glob("07_*/82株_表达样本与取样时序.csv")))
    matrices = original.expression(timing)
    rows = []
    for (study, drug), group in phenotypes.groupby(["cohort", "drug"]):
        pct = matrices[study].rank(axis=0, pct=True)
        genes = definitions.loc[definitions.drug.eq(drug) & definitions.training_set.eq("solid")]
        arms = {k: pct.loc[pct.index.intersection(v.gene), group.stock].mean().to_numpy()
                for k, v in genes.groupby("arm")}
        new = arms["sensitive"] - arms["resistant"]
        old = group.gdsc_available_score.to_numpy()
        y = -group.auc.to_numpy()
        i, j = np.triu_indices(len(group), 1)
        i, j = i[y[i] != y[j]], j[y[i] != y[j]]
        delta = np.sign(y[i] - y[j]) * (np.sign(new[i] - new[j]) - np.sign(old[i] - old[j])) / 2
        units, codes = np.unique(group.bootstrap_id.astype(str), return_inverse=True)
        rng = np.random.default_rng(original.SEED)
        draws = rng.integers(len(units), size=(original.DRAWS, len(units)))
        bootstrap = []
        for sample in draws:
            w = np.bincount(sample, minlength=len(units))[codes]
            pair_w = w[i] * w[j]
            if pair_w.sum():
                bootstrap.append(np.average(delta, weights=pair_w))
        ref = reference.loc[reference.drug.eq(drug) & reference.study.eq(study)].set_index("training_set")
        assert np.isclose(delta.mean(), ref.loc["solid","concordance"] - ref.loc["all","concordance"])
        lo, hi = np.quantile(bootstrap, [.025, .975])
        rows.append(dict(study=study,drug=drug,donors=len(units),stocks=len(group),pairs=len(i),
                         delta_concordance=delta.mean(),lo=lo,hi=hi,valid_draws=len(bootstrap)))
    table = pd.DataFrame(rows)
    table.to_csv(OUT / "paired-concordance-changes.csv",index=False,encoding="utf-8-sig")
    print(table.to_string(index=False))


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()

