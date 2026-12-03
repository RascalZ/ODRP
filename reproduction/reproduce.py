"""Reproduce the ODRP cohort and feature-count summaries from released data."""
import argparse
from pathlib import Path
import json
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent

def feature_summary(rows):
    output = []
    for count, group in rows.groupby("features", sort=True):
        assert group.group_id.is_unique
        multiple = group.groupby("cid").study.nunique().ge(2)
        supported = group[group.delta_lo.gt(0)].groupby("cid").study.nunique().ge(2)
        output.append(dict(features=int(count), drugs=group.cid.nunique(), groups=len(group),
            median_concordance=group.concordance.median(), median_E2F=group.baseline.median(),
            median_paired_delta=group.delta.median(), positive_groups=int(group.delta.gt(0).sum()),
            repeated_drugs=int(multiple.sum()), replicated_positive_CI=int(supported.sum())))
    return pd.DataFrame(output)

def verify_predictions(source, expected):
    from model_fitting import estimate
    from threadpoolctl import threadpool_limits
    lines = pd.read_csv(source, float_precision="round_trip")
    records = []
    with threadpool_limits(limits=1):
        for (group_id, n), data in lines.groupby(["group_id","features"]):
            records.append(dict(group_id=group_id,features=n,**estimate(data)))
    actual = pd.DataFrame(records).set_index(["group_id","features"]).sort_index()
    wanted = expected.set_index(["group_id","features"]).sort_index()
    assert actual.index.equals(wanted.index)
    np.testing.assert_allclose(actual.to_numpy(),wanted[actual.columns].to_numpy(),rtol=0,atol=1e-9)
    return len(actual)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--predictions",type=Path,help="Optional S3d.csv from the electronic supplement")
    args=parser.parse_args()
    rows=pd.read_csv(HERE/"data/S3c.csv",float_precision="round_trip")
    summary=feature_summary(rows)
    reference=pd.read_csv(HERE/"data/S3b.csv",float_precision="round_trip")
    np.testing.assert_allclose(summary[reference.columns],reference,rtol=0,atol=1e-10)
    main_rows=rows[rows.features.eq(512)].copy()
    main_rows["interval_width_pp"]=100*(main_rows.delta_hi-main_rows.delta_lo)
    by_study=main_rows.groupby("study").agg(protocols=("group_id","size"),min_donors=("donors","min"),
        max_donors=("donors","max"),median_width_pp=("interval_width_pp","median")).round(1)
    print(summary.to_string(index=False))
    print(by_study.to_string())
    if args.predictions:
        print("Protocol and feature-count estimates reproduced:",verify_predictions(args.predictions,rows))
if __name__=="__main__":
    main()
