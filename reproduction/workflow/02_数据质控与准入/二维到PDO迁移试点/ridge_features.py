"""Table S3. Keep the primary solid-tumour cohort and change only Ridge feature count."""
from pathlib import Path
import hashlib
import json

import benchmark as b
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits


def read(name):
    return pd.read_csv(b.RESULT / name, float_precision="round_trip")


def primary(frame):
    return frame.loc[frame.training.eq("solid") & frame.method.eq("Ridge")].copy()


def main():
    frozen = primary(read("逐株预测与实测.csv"))
    controls = primary(read("逐药逐队列外测.csv")).set_index("group_id")
    assignments = read("训练细胞系及谱系.csv")
    members = assignments.loc[assignments.included_solid]
    _, bridge, screen = b.ca.candidates()
    expr = b.training_matrix(screen.loc[screen.DRUG_ID.isin(bridge.gdsc_id)])
    groups = read("147组药物纳排.csv").query("decision == '纳入外测'")
    endpoints = pd.read_csv(b.ca.NATIVE / "model-endpoints.csv", keep_default_na=False)
    end = groups[["group_id","study","drug","arm","rna_condition"]].merge(
        endpoints, on=["study","drug","arm","rna_condition"], validate="one_to_many")
    mats, _ = b.test_matrices(end)
    common = expr.index
    for matrix in mats.values():
        common = common.intersection(matrix.index)
    common = common.sort_values()
    assert len(common) == 15093 and len(groups) == 66 and members.cid.nunique() == 51
    train = expr.loc[common].rank(pct=True).to_numpy(dtype="float32").T
    test = {k:m.loc[common].rank(pct=True).T for k,m in mats.items()}
    results, predictions, fits = [], [], []
    for i, (cid, cohort) in enumerate(members.groupby("cid"), 1):
        cohort = cohort.sort_values("model_id")
        idx = expr.columns.get_indexer(cohort.model_id)
        assert min(idx) >= 0 and cohort.model_id.is_unique
        x, y = train[idx], -cohort.ln_ic50.to_numpy()
        for count in (512, 2000, len(common)):
            top, scale, models, mean, sd = b.regularized(
                x, y, cohort.cv_group, count, {"Ridge": b.MODELS["Ridge"]})
            fit, penalty, rmse = models["Ridge"]
            fits.append(dict(cid=cid, features=count, lines=len(y), penalty=penalty, cv_rmse=rmse))
            for group, rows in frozen.loc[frozen.cid.eq(cid)].groupby("group_id"):
                matrix = test[rows.study.iloc[0]].loc[rows.model].to_numpy()[:,top]
                pred = fit.predict(scale.transform(matrix)) * sd + mean
                if count == 512:
                    np.testing.assert_allclose(pred, rows.prediction, rtol=0, atol=1e-9)
                obs = rows.assign(prediction=pred, features=count)
                estimates = b.estimate(obs)
                if count == 512:
                    for key, value in estimates.items():
                        np.testing.assert_allclose(value, controls.at[group,key], atol=1e-10, rtol=0)
                predictions.append(obs)
                results.append(dict(cid=cid, drug=rows.gdsc_drug.iloc[0], study=rows.study.iloc[0],
                                    group_id=group, features=count, **estimates))
        print(f"{i}/51 {rows.gdsc_drug.iloc[0]}", flush=True)
    details = pd.DataFrame(results)
    summary = []
    for count, frame in details.groupby("features"):
        assert frame.group_id.nunique() == len(frame) == 66
        assert not frame.duplicated(["cid", "study"]).any()
        repeated = frame.groupby("cid").filter(lambda g:g.study.nunique() >= 2)
        positive = repeated.assign(supported=repeated.delta_lo.gt(0)).groupby("cid").supported.sum()
        assert len(positive) == 11
        summary.append(dict(features=count, drugs=51, groups=66, median_concordance=frame.concordance.median(),
                            median_E2F=frame.baseline.median(), median_paired_delta=frame.delta.median(),
                            positive_groups=int(frame.delta.gt(0).sum()), repeated_drugs=11,
                            replicated_positive_CI=int(positive.ge(2).sum())))
    for df, name in [(details,"逐组"),(pd.concat(predictions),"逐株"),(pd.DataFrame(fits),"选参"),
                     (pd.DataFrame(summary),"汇总")]:
        b.write(df,"Ridge特征数_"+name+".csv")
    print(pd.DataFrame(summary).to_string(index=False))
    paths = [Path(__file__), Path(b.__file__), b.RESULT/"核验与输入指纹.json",
             *(b.RESULT/n for n in ["训练细胞系及谱系.csv","逐药逐队列外测.csv","逐株预测与实测.csv","147组药物纳排.csv"]),
             *sorted(b.RESULT.glob("Ridge特征数_*.csv"))]
    receipt = dict(date="2026-12-03", training="solid", seed=b.SEED, donor_draws=b.BOOT,
                   control="512-feature stock predictions and every group estimate checked",
                   analysis="post hoc, group medians descriptive", files={})
    for path in paths:
        with path.open("rb") as stream:
            receipt["files"][str(path.relative_to(b.OUT))] = hashlib.file_digest(stream,"sha256").hexdigest()
    (b.RESULT/"Ridge特征数_核验.json").write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding="utf8")


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()

