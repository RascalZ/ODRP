"""Independently check candidate coverage and rank/QR projections for all 94 libraries."""
from pathlib import Path
import hashlib
import json
import os

for variable in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[variable] = "1"
import h5py
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[2]
OLD = ROOT / "1130_New/DrugCellFunction_株内通路关联补算"
KEY = ["study","library","model","condition","drug","pathway"]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def reference(row, h, whitelisted):
    j = h["drug"].asstr()[:].tolist().index(row.drug)
    k = h["pathway"].asstr()[:].tolist().index(row.pathway)
    obs = pd.DataFrame(dict(
        barcode=h["barcode"].asstr()[:], model=h["model"].asstr()[:], condition=h["condition"].asstr()[:],
        x=h["score"][:,j], y=h["pathway_mean"][:,j,k], off_depth=h["off_depth"][:,j],
        off_detected=h["off_detected"][:,j], cycle=h["cycle"].asstr()[:]))
    qc = obs[obs.barcode.isin(whitelisted) & obs.model.eq(row.model) & obs.condition.eq(row.condition)]
    require(len(qc) == row.n_total, "Independent exact-key denominator")
    candidates = qc.replace({"cycle":{"":np.nan}}).dropna(subset=["x","y"])
    require(len(candidates) == row.n_raw, "Independent raw support")
    raw = candidates[["x","y"]].rank().corr().iloc[0,1]
    possible = [col for col in ("off_depth","off_detected","cycle") if candidates[col].nunique() >= 2]
    complete = candidates.dropna(subset=possible)
    require(len(complete) == row.n_common_support, "Independent common support")
    basis = np.ones((len(complete),1))
    terms = []
    for col in possible:
        v = complete[col]
        if v.nunique() < 2:
            continue
        trial_columns = (pd.get_dummies(v,drop_first=True,dtype=float).to_numpy() if col == "cycle"
                         else v.rank().to_numpy()[:,None])
        prev_rank = basis.shape[1]
        for c in trial_columns.T:
            proposed = np.column_stack([basis,c])
            if np.linalg.matrix_rank(proposed) == proposed.shape[1]:
                basis = proposed
        if prev_rank != basis.shape[1]:
            terms.append(col)
    require(",".join(terms) == row.covariates and basis.shape[1] == row.design_rank,
            "Independent fitted covariates")
    ranks = complete[["x","y"]].rank().to_numpy()
    q, _ = np.linalg.qr(basis, mode="reduced")
    residuals = ranks - q @ (q.T @ ranks)
    common = np.corrcoef(ranks.T)[0,1]
    adj = np.corrcoef(residuals.T)[0,1]
    max_diff = max(abs(row.rho-raw),abs(row.rho_raw_common-common),abs(row.rho_adjusted_common-adj))
    require(np.isfinite(max_diff) and max_diff < 1e-10, f"Independent rank/QR discrepancy: {row.library}")
    return dict(library=row.library,study=row.study,model=row.model,condition=row.condition,drug=row.drug,
                pathway=row.pathway,scope=row.scope,adjusted_status=row.adjusted_status,n=len(complete),
                rho=float(raw),rho_raw_common=float(common),rho_adjusted_common=float(adj),max_abs_delta=float(max_diff))


def run():
    manifest = json.loads((OUT/"qc-hallmark-run.json").read_bytes())
    for group in ("input_sha256","output_sha256"):
        for path,expected in manifest[group].items():
            source = (ROOT if group == "input_sha256" else OUT) / path
            require(digest(source) == expected, "Hash mismatch: "+path)
    require(digest(OUT/"recalculate.py") == manifest["code_sha256"], "Calculation code changed")
    d = pd.read_csv(OUT/"qc-hallmark.csv.gz",keep_default_na=False,low_memory=False,na_values={"rho":[""],"partial_rank_r":[""],
                    "rho_raw_common":[""],"rho_adjusted_common":[""]})
    audit = pd.read_csv(OUT/"qc-sensitivity.csv.gz",keep_default_na=False,low_memory=False)
    libs = pd.read_csv(OUT/"library-denominators.csv").set_index("library")
    require(len(d) == len(audit) == 38800 and not d.duplicated(KEY).any() and not audit.duplicated(KEY).any()
            and pd.MultiIndex.from_frame(d[KEY]).sort_values().equals(
                pd.MultiIndex.from_frame(audit[KEY]).sort_values()), "Surviving audit keys")
    require(d.groupby(KEY[:-1]).pathway.nunique().eq(50).all() and
            d.groupby(["study","library","model","condition"]).drug.nunique().eq(8).all(), "Missing axes")
    require(d.raw_status.eq("estimated").equals(d.rho.notna()) and
            d.adjusted_status.isin(["full","partial"]).equals(d.partial_rank_r.notna()), "Estimate status vs missing")
    require((d.mapped == d.remaining+d.removed).all(), "Member count reconciliation")
    require(d.library.nunique() == 94 and d.study.nunique() == 15 and len(libs) == 94 and libs.index.is_unique,
            "Coverage")
    require(d.loc[d.rho.notna(),"remaining"].ge(15).all() and
            d.loc[d.adjusted_status.eq("full"),"covariates"].eq("off_depth,off_detected,cycle").all(),
            "Eligibility and full adjustment")
    require(d.loc[d.partial_rank_r.notna(),"n_common_support"].eq(d.loc[d.partial_rank_r.notna(),"n_adjusted"]).all(),
            "Matched supports")
    witnesses = []
    for lib, data in d.groupby("library",sort=False):
        eligible = data[data.comparable_coefficients]
        # Select the first released estimate of each available adjustment status in every stratum.
        samples = eligible.groupby(["model","condition","adjusted_status"],sort=True).head(1)
        whitelist = set(pd.read_csv(ROOT/libs.loc[lib,"whitelist_file"],usecols=["barcode"]).barcode)
        with h5py.File(OLD / "pairs" / (lib+".h5")) as h:
            witnesses.extend(reference(row,h,whitelist) for row in samples.itertuples())
    covered = {r["library"] for r in witnesses}
    require(covered == set(d.loc[d.comparable_coefficients,"library"]), "Representative libraries missing")
    uncovered = sorted(set(d.library)-covered)
    drawable = d[d.scope.eq("within_model") & d.adjusted_status.eq("full") & d.comparable_coefficients]
    result = dict(status="PASS_INDEPENDENT_QC_AUDIT", main_sha256=manifest["output_sha256"]["qc-hallmark.csv.gz"],
                  verification_script_sha256=digest(Path(__file__)), method_gate=manifest["method_gate"],
                  candidate_rows=len(d),audit_rows=len(audit),rank_qr_library_count=len(covered),
                  rank_qr_cases=len(witnesses),no_estimable_adjusted_set=uncovered,
                  max_abs_delta=max(r["max_abs_delta"] for r in witnesses),
                  figure3b_within_model_full=dict(points=len(drawable),studies=drawable.study.nunique(),
                    libraries=drawable.library.nunique(),study_models=drawable[["study","model"]].drop_duplicates().shape[0],
                    library_model_condition_strata=drawable[["library","model","condition"]].drop_duplicates().shape[0],
                    sign_flips=int((drawable.rho_raw_common*drawable.rho_adjusted_common < 0).sum())),
                  witnesses=witnesses)
    tmp = OUT/"independent-audit.json.tmp"
    tmp.write_text(json.dumps(result,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    tmp.replace(OUT/"independent-audit.json")
    print({k:v for k,v in result.items() if k != "witnesses"})


if __name__ == "__main__":
    run()
