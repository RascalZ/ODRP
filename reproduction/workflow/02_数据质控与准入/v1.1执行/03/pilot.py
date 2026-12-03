"""Two-line diagnostic. Read frozen, local pair files only after the 01 QC audit."""
import os
for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                 "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

import argparse
import csv
import gzip
import hashlib
import json
import sys
from importlib.metadata import version
from collections import defaultdict
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.stats import rankdata

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[2]
NEW = ROOT / "1130_New"
OLD = NEW / "DrugCellFunction_株内通路关联补算"
UP = OUT.parent / "01"
sys.path.insert(0, str(OLD))
from association import correlations, design, corr_matrix
from inputs import GMT, NCBI, SIG, MARKERS, releases

TARGETS = [
    ("GSE202051", "GSM6090498", "GSE202051/010"),
    ("GSE202051", "GSM6090497", "GSE202051/010"),
    ("GSE303732", "GSM9134872", "GSE303732/KG208Ap"),
]
KEY = ["study", "library", "model", "condition", "drug", "pathway"]
NEAR = 0.05  # descriptive display band, not a test or scientific threshold


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def save_csv(name, rows):
    tmp = OUT / (name + ".tmp")
    pd.DataFrame(rows).to_csv(tmp, index=False, encoding="utf-8-sig", lineterminator="\n")
    tmp.replace(OUT / name)


def json_write(name, data):
    tmp = OUT / (name + ".tmp")
    tmp.write_text(json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False)+"\n", encoding="utf-8")
    tmp.replace(OUT / name)


def frozen_inputs():
    manifest = json.loads((OLD / "manifest.json").read_bytes())
    specs = {i["path"]: i for i in manifest["input_files"] + manifest["outputs_and_code"]}
    current, white, eligible = releases()
    require(current["release"] == manifest["release"], "Scoring release mismatch")
    require(manifest["scientific_method_gate"] == "HOLD_FOR_SCIENTIFIC_VALIDATION", "Re-audit the release gate")
    sources = [GMT, SIG, NCBI, MARKERS, OLD/"association.py", OLD/"inputs.py", OLD/"94个文库索引.csv",
               ROOT/"ODRP修正_20261104/current_repair_release.json", NEW/"current_singscore_release.json"]
    for _, lib, _ in TARGETS:
        sources.extend([OLD/"pairs"/(lib+".h5"),
                       *(OLD/"by_library"/lib/f for f in ("mapping.csv.gz","coverage.csv","results.csv.gz"))])
    fingerprints = {}
    for path in sources:
        rel = path.relative_to(ROOT).as_posix()
        actual = digest(path)
        require(actual == specs[rel]["sha256"], f"Frozen input changed: {rel}")
        fingerprints[rel] = actual
    for path in [OLD/"manifest.json", ROOT/"ODRP修正_20261104/cohort/eligibility_errata_20261104.json",
                 ROOT/"ODRP修正_20261104/中文审定稿_v1_20261203/ODRP课题进展_v1.1逐条审定意见.docx"]:
        fingerprints[path.relative_to(ROOT).as_posix()] = digest(path)
    return current, white, eligible, fingerprints


def csv_records(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t" if ".tsv" in path.suffixes else ",")


def load_qc_keys(qc, white):
    receipt_path = UP/"QC验收.json"
    require(receipt_path.is_file(),"等待 01/QC验收.json 和已发布逐库白名单")
    receipt = json.loads(receipt_path.read_bytes())
    require(receipt["status"]=="PASS_OFFLINE_IDENTITY_AND_COUNTS" and
            receipt["score_release"]=="singscore_input_eligibility_20261202_v2" and
            receipt["scientific_gate"]=="HOLD_FOR_SCIENTIFIC_VALIDATION","01 release or gate mismatch")
    released = {item["path"]:item for item in receipt["outputs"]+receipt["inputs"]}
    hashes = {receipt_path.relative_to(ROOT).as_posix():digest(receipt_path)}

    def verify(path):
        key = path.relative_to(ROOT).as_posix()
        value = digest(path)
        require(value==released[key]["sha256"],f"01 file changed: {key}")
        hashes[key] = value

    atlas = ROOT/"ODRP_New_Site/web/cell-signatures/manifest.json"
    verify(atlas)
    from inputs import DRUGS
    require(json.loads(atlas.read_bytes())["drugs"]==list(DRUGS),"Score mask drug axis differs")
    index = UP/"94库QC索引.csv"
    require(qc is None or qc.resolve()==index.resolve(),"Use the released 01 QC index")
    verify(index)
    seen, counts, selected = set(), [], {}
    for row in csv_records(index):
        study,lib = key = (row["study"],row["library"])
        require(key not in seen and white.loc[lib,"研究"]==study and
                row["index_status"]=="exact_key_join_verified","Library coverage/status mismatch")
        seen.add(key)
        path = (ROOT/row["whitelist_file"]).resolve()
        require(path.parent==(UP/"QC条码白名单").resolve(),"QC path outside the 01 release")
        verify(path)
        barcodes, n_scores = {}, 0
        for obs in csv_records(path):
            b=obs["barcode"]
            require((obs["study"],obs["library"])==key and b and b not in barcodes,
                    f"Duplicate/misassigned key in {lib}: {b}")
            mask = int(obs["frozen_score_eligibility_bitset"])
            require(0<=mask<=255,"Invalid eligibility mask")
            barcodes[b]=mask
            n_scores+=mask.bit_count()
        before,excluded,after = [int(row[k]) for k in ("source_observations","qc_excluded","atlas_observations")]
        require(len(barcodes)==after and before==after+excluded,"QC count mismatch")
        target = key in {(s,l) for s,l,_ in TARGETS}
        if target:
            selected[key]=barcodes
        if study=="GSE202051":
            verify(ROOT/row["cells_csv"])
        counts.append(dict(study=study,library=lib,technology=row["technology"],n_pre_qc=before,
                           n_qc_excluded=excluded,n_qc_retained=after,n_qc_finite_drug_scores=n_scores,
                           eligible_models_as_reported=row["eligible_models"],library_only=row["library_only"],
                           role="contains_target_stratum" if target else "denominator_only",
                           qc_whitelist=row["whitelist_file"],cells_csv=row["cells_csv"]))
    totals=tuple(sum(r[k] for r in counts) for k in ("n_pre_qc","n_qc_excluded","n_qc_retained","n_qc_finite_drug_scores"))
    require(len(seen)==94 and len({k[0] for k in seen})==15 and
            totals==(373819,40433,333386,1955240) and len(selected)==3,"Global QC denominator mismatch")
    return counts, selected, hashes


def paired_stratum(h, keep_keys, model, j):
    # Read one library in small blocks; keep only the target model and one drug.
    series = defaultdict(list)
    n_source = 0
    for start in range(0, len(h["barcode"]), 256):
        block = slice(start, start + 256)
        barcodes = h["barcode"].asstr()[block]
        target = h["model"].asstr()[block] == model
        n_source += int(target.sum())
        use = target & np.array([b in keep_keys for b in barcodes])
        if not use.any():
            continue
        series["barcode"].append(barcodes[use])
        series["pair_row"].append(np.flatnonzero(use)+start)
        series["source_row"].append(h["source_position_0based"][block][use])
        for name in ("condition","cycle","donor"):
            series[name].append(h[name].asstr()[block][use])
        for name in ("score","off_depth","off_detected","pathway_mean"):
            series[name].append(h[name][block,j][use])
    return {name: np.concatenate(series[name]) if series[name] else
            (np.empty((0,len(h["pathway"]))) if name=="pathway_mean" else
             np.empty(0,dtype=object if name in ("barcode","condition","cycle","donor") else float))
            for name in ("barcode","condition","cycle","donor","score","off_depth","off_detected","pathway_mean",
                         "pair_row","source_row")}, n_source


def covariate_info(name, x, finite, fitted, limitations):
    available = (x != "") if name == "cycle" else np.isfinite(x)
    n = int((available & finite).sum())
    levels = len(np.unique(x[available & finite]))
    reasons = [r.removeprefix(name+"_") for r in limitations.split(",") if r.startswith(name+"_")]
    state = "used" if name in fitted else "not_used"
    return {name+"_n_present":n, name+"_n_distinct":levels, name+"_status":";".join([state,*reasons])}


def estimates(meta, data, links, allowed):
    score, y = data["score"], data["pathway_mean"]
    depth, detected, cycle = data["off_depth"], data["off_detected"], data["cycle"]
    require(allowed or not np.isfinite(score).any(), "Finite score outside release")
    for j, link in enumerate(links):
        # Supports can differ by pathway. Use the frozen estimator on each actual mask.
        p = y[:,j:j+1]
        frozen = next(correlations(score,p,depth,detected,cycle,[link],allowed))
        finite = np.isfinite(score) & np.isfinite(p[:,0]) & (link["remaining"] >= 15)
        keep, C, terms, reasons = design(depth,detected,cycle,finite)
        comparable = bool(terms) and keep.sum() >= 3 and keep.sum()-C.shape[1] >= 2
        common = np.nan
        if comparable:
            common = corr_matrix(rankdata(score[keep]),rankdata(p[keep],axis=0))[0]
        adj = frozen["partial_rank_r"]
        both = np.isfinite(common) and np.isfinite(adj)
        status = frozen["adjusted_status"]
        if status=="full" and "_collinear" in reasons:
            status = "partial"
        row = {**meta, **frozen, "adjusted_status":status, "frozen_adjusted_status":frozen["adjusted_status"],
               "gmt_members":link["gmt_members"], "n_common_support":int(keep.sum()) if comparable else 0,
               "rho_raw_common":common, "rho_adjusted_common":adj, "comparable_coefficients":bool(both),
               "adjustment_delta":adj-common if both else np.nan,
               "sign_flip":bool(common*adj < 0) if both else None,
               "near_zero_raw":bool(abs(common)<=NEAR) if both else None,
               "near_zero_adjusted":bool(abs(adj)<=NEAR) if both else None,
               "moved_to_near_zero":bool(abs(common)>NEAR and abs(adj)<=NEAR) if both else None,
               "near_zero_band":NEAR, "residual_df":int(keep.sum()-C.shape[1]) if terms else None}
        for name, x in [("off_depth",depth),("off_detected",detected),("cycle",cycle)]:
            row.update(covariate_info(name,x,finite,terms,reasons))
        yield row


def evaluate_library(study, lib, model, keep, **context):
    from inputs import DRUGS
    cur = context["current"]
    lib_dir = OLD/"by_library"/lib
    maps = pd.read_csv(lib_dir/"mapping.csv.gz", keep_default_na=False).set_index(["drug","pathway"])
    coverage = pd.read_csv(lib_dir/"coverage.csv", keep_default_na=False)
    coverage = coverage[coverage.model.eq(model)].set_index("drug")
    old = pd.read_csv(lib_dir/"results.csv.gz", keep_default_na=False)
    old = old[old.model.eq(model)].copy()
    summaries, output, trace = [], [], []
    with h5py.File(OLD/"pairs"/(lib+".h5"),"r") as h:
        require((h.attrs["study"],h.attrs["library"],h.attrs["release"])==(study,lib,cur["release"]),lib)
        all_barcodes = set()
        for i in range(0,len(h["barcode"]),256):
            all_barcodes.update(h["barcode"].asstr()[i:i+256])
        require(len(all_barcodes)==len(h["barcode"]) and keep.keys()<=all_barcodes, f"Nonunique/unmatched {lib} QC keys")
        require(h["drug"].asstr()[:].tolist()==list(DRUGS),"HDF5 score mask drug order changed")
        for start in range(0,len(h["barcode"]),256):
            block=slice(start,start+256)
            for b, scores in zip(h["barcode"].asstr()[block],h["score"][block],strict=True):
                if b in keep:
                    mask=sum(1<<k for k,v in enumerate(scores) if np.isfinite(v))
                    require(mask==keep[b],f"01/pair score mask mismatch: {lib}, {b}")
        paths = h["pathway"].asstr()[:].tolist()
        require(len(set(paths))==len(paths)==50,"Pathway axis mismatch")
        for j,drug in enumerate(h["drug"].asstr()[:]):
            admitted = bool(h["drug_released"][j])
            elig = context["eligible"]
            require(admitted==bool(((elig["研究"]==study)&(elig["表达测量ID"]==lib)&(elig["药物"]==drug)).any()),"Drug eligibility mismatch")
            links = maps.loc[[(drug,p) for p in paths]].reset_index().to_dict("records")
            require(all(x["mapped"]==x["removed"]+x["remaining"] for x in links),"Mapping count mismatch")
            data,n = paired_stratum(h,keep,model,j)
            cv = coverage.loc[drug]
            require(n==int(cv.n_total) and np.all(data["condition"]==cv.condition),"Target denominator/condition mismatch")
            meta = dict(study=study,technology=h.attrs["technology"],library=lib,model=model,condition=cv.condition,
                        donor=cv.donor,n_libraries=1,n_source_model=n,n_qc_model=len(data["barcode"]),
                        n_independent_donors=len(set(data["donor"])-{""}),library_drug_released=admitted,
                        layer=h.attrs["layer"],unit=h.attrs["unit"],pathway_unit=h.attrs["pathway_unit"],
                        cycle_evidence=h.attrs["cycle_evidence"],depth_evidence=h.attrs["depth_evidence"])
            rows = list(estimates(meta,data,links,admitted))
            output.extend(rows)
            summaries.append({**meta,"drug":drug,"n_source_library":len(all_barcodes),"n_qc_library":len(keep),
                              "n_qc_other_models":len(keep)-len(data["barcode"]),
                              "n_qualified_scores":int(np.isfinite(data["score"]).sum()),
                              "n_missing_scores":int(np.isnan(data["score"]).sum()),
                              "n_estimated":sum(x["raw_status"]=="estimated" for x in rows),
                              "n_full":sum(x["adjusted_status"]=="full" for x in rows),
                              "n_partial":sum(x["adjusted_status"]=="partial" for x in rows)})
            if j==0:
                trace = [{"study":study,"library":lib,"barcode":b,"model":model,"condition":c,"donor":d,
                          "frozen_pair_row_0based":pos,"original_expression_row_0based":src,
                          "qc_frozen_score_eligibility_bitset":keep[b]}
                         for b,c,d,pos,src in zip(data["barcode"],data["condition"],data["donor"],
                                                data["pair_row"],data["source_row"],strict=True)]
    return summaries, output, trace, old


def run(qc):
    current,white,eligible,hashes = frozen_inputs()
    counts, selected, upstream_hashes = load_qc_keys(qc,white)
    details, denoms, traces, historical = [], [], [], []
    for study,lib,model in TARGETS:
        den,rows,keys,old = evaluate_library(study,lib,model,selected[(study,lib)],current=current,eligible=eligible)
        denoms.extend(den); details.extend(rows); traces.extend(keys); historical.append(old)
    frame = pd.DataFrame(details)
    require(len(frame)==3*8*50 and not frame.duplicated(KEY).any(),"Pilot coverage failure")
    prev = pd.concat(historical)[KEY+["n_total","n_score","n_raw","n_adjusted","rho","partial_rank_r"]]
    prev = prev.rename(columns={k:"pre_qc_"+k for k in prev.columns if k not in KEY})
    diff = frame[KEY+["n_total","n_score","n_raw","n_adjusted","rho","rho_raw_common","partial_rank_r","raw_status","adjusted_status"]].merge(
        prev, on=KEY, validate="one_to_one", how="outer", indicator=True)
    require(diff["_merge"].eq("both").all(),"Pre/post audit keys differ")
    diff = diff.drop(columns="_merge")
    for col in ("rho","partial_rank_r","n_total","n_score","n_raw","n_adjusted"):
        diff["delta_qc_"+col] = diff[col]-pd.to_numeric(diff["pre_qc_"+col],errors="coerce")
    fig3 = frame[KEY+["technology","donor","n_qc_model","n_raw","n_common_support","rho_raw_common",
                     "rho_adjusted_common","adjusted_status","covariates","covariate_limitations","comparable_coefficients",
                     "adjustment_delta","sign_flip","near_zero_raw","near_zero_adjusted","moved_to_near_zero","near_zero_band"]].copy()
    fig3["prespecified_case"] = fig3.drug.eq("Oxaliplatin") & (
        (fig3.model.eq("GSE202051/010") & fig3.pathway.eq("HALLMARK_G2M_CHECKPOINT")) |
        (fig3.model.eq("GSE303732/KG208Ap") & fig3.pathway.eq("HALLMARK_OXIDATIVE_PHOSPHORYLATION")))
    fig6 = fig3[fig3.prespecified_case & fig3.model.eq("GSE202051/010")].copy()
    for i,row in fig6.iterrows():
        ids = selected[(row.study,row.library)]
        src = next(r["cells_csv"] for r in counts if r["library"]==row.library and r["study"]==row.study)
        cells = {r["barcode"]:r["odrp_cell_subtype"] for r in csv_records(ROOT/src)
                 if r["study"]==row.study and r["library"]==row.library and r["model"]==row.model}
        require(cells.keys()==ids.keys(),"010 composition uses different QC keys")
        n = sum(z=="ductal-like" for z in cells.values())
        fig6.loc[i,["n_ductal_like","n_all_qc_nuclei","ductal_like_fraction","composition_source"]] = [
            n,len(cells),n/len(cells),src]
    fig6[["n_ductal_like","n_all_qc_nuclei"]] = fig6[["n_ductal_like","n_all_qc_nuclei"]].astype(int)
    files = {"逐库QC分母.csv":counts,"小试逐库逐药分母.csv":denoms,"目标三元键.csv.gz":traces,
             "QC后候选通路.csv":frame,"质控前后差异.csv":diff,"图3B_小试源表.csv":fig3,"图6C_010源表.csv":fig6}
    for name, data in files.items():
        if name.endswith(".gz"):
            tmp=OUT/(name+".tmp")
            pd.DataFrame(data).to_csv(tmp,index=False,encoding="utf-8-sig",compression={"method":"gzip","mtime":0})
            tmp.replace(OUT/name)
        else:
            save_csv(name,data)
    summary=dict(target_observations=len(traces),models=2,studies=2,libraries=3,
                 independent_donors=len(set((r["study"],r["donor"]) for r in traces if r["donor"])),
                 drugs=8,pathways=50,candidates=len(frame),raw_estimable=int(frame.rho.notna().sum()),
                 full=int(frame.adjusted_status.eq("full").sum()),partial=int(frame.adjusted_status.eq("partial").sum()),
                 common_estimable=int(frame.comparable_coefficients.sum()),sign_flip=int(frame.sign_flip.eq(True).sum()),
                 adjusted_near_zero=int(frame.near_zero_adjusted.eq(True).sum()))
    json_write("运行清单.json",dict(scope="two-line offline diagnostic",gate=current["method_gate"],release=current["release"],
        full_release_analysis=False,summary=summary,inputs={**hashes,**upstream_hashes},
        chunks_per_read_observations=256,compute_threads=1,executable=sys.executable,python=sys.version,
        runtime={n:version(n) for n in ("numpy","pandas","scipy","h5py","anndata")},
        code={f.name:digest(f) for f in sorted(OUT.glob("*.py"))},outputs={k:digest(OUT/k) for k in files}))
    print(json.dumps(summary,ensure_ascii=False))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--qc",type=Path,help="01发布的QC键文件，须有同目录发布依据")
    parser.add_argument("--check-inputs",action="store_true")
    args=parser.parse_args()
    if args.check_inputs:
        current,_,_,hashes=frozen_inputs()
        print(current["release"], len(hashes),"scientific inputs verified")
    else:
        run(args.qc)
