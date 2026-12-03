"""Conditional uncertainty over PDO donors, preserving shared donors across drugs."""
import hashlib
import json
from pathlib import Path

import benchmark as b
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits


def main():
    stock_path = b.RESULT / "Ridge特征数_逐株.csv"
    data = pd.read_csv(stock_path, float_precision="round_trip")
    keys = ["study", "group_id", "model", "donor", "E2F", "measured_sensitivity"]
    wide = data.pivot(index=keys, columns="features", values="prediction").reset_index()
    counts = [512, 2000, 15093]
    assert len(wide)*3 == len(data) and wide[counts].notna().all().all()
    rng = np.random.default_rng(b.SEED)
    observed, sampled = [], []
    for study, study_rows in wide.groupby("study",sort=True):
        ids = np.sort(study_rows.donor.unique())
        draws = rng.integers(len(ids),size=(b.BOOT,len(ids)))
        frequency = np.stack([np.bincount(row,minlength=len(ids)) for row in draws])
        for group, rows in study_rows.groupby("group_id",sort=True):
            x = rows[[*counts, "E2F"]].to_numpy()
            y = rows.measured_sensitivity.to_numpy()
            i,j = np.triu_indices(len(y),1)
            i,j = i[y[i] != y[j]],j[y[i] != y[j]]
            credit = .5*(1 + np.sign(x[i]-x[j])*np.sign(y[i]-y[j])[:,None])
            donor = np.searchsorted(ids,rows.donor)
            weights = frequency[:,donor[i]] * frequency[:,donor[j]]
            denom = weights.sum(axis=1)
            estimate = np.divide(weights@credit,denom[:,None],out=np.full((b.BOOT,4),np.nan),
                                 where=denom[:,None]>0)
            observed.append(credit.mean(axis=0))
            sampled.append(estimate)
    point = np.stack(observed)
    boot = np.stack(sampled,axis=1)
    assert point.shape == (66,4)
    valid = np.isfinite(boot).all(axis=(1,2))
    assert valid.sum() >= .95*b.BOOT
    boot = boot[valid]
    summary = pd.read_csv(b.RESULT/"Ridge特征数_汇总.csv").set_index("features")
    intervals = []
    for j,count in enumerate(counts):
        for comp,label in [(3,"fixed E2F"),(0,"512-feature Ridge")]:
            difference = np.median(point[:,j]-point[:,comp])
            values = np.median(boot[:,:,j]-boot[:,:,comp],axis=1)
            low,high = np.quantile(values,[.025,.975])
            if comp == 3:
                np.testing.assert_allclose(difference, summary.at[count,"median_paired_delta"], atol=1e-11)
            intervals.append(dict(features=count, comparator=label, median_group_delta=difference,
                                  lo95=low, hi95=high, valid_draws=int(valid.sum()), attempted_draws=b.BOOT))
    tab = pd.DataFrame(intervals)
    b.write(tab, "Ridge特征数_跨组配对区间.csv")
    print(tab.to_string(index=False))
    receipt = b.RESULT/"Ridge特征数_核验.json"
    info = json.loads(receipt.read_text(encoding="utf8"))
    for path in [Path(__file__),b.RESULT/"Ridge特征数_跨组配对区间.csv"]:
        with path.open("rb") as stream:
            info["files"][str(path.resolve().relative_to(b.OUT))] = hashlib.file_digest(stream,"sha256").hexdigest()
    info["interval_scope"] = "Within each fixed study resample donors jointly across drugs; median of 66 paired differences; fixed training and protocols."
    receipt.write_text(json.dumps(info, ensure_ascii=False, indent=2), encoding="utf8")


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
