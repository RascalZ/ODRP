"""Recompute library-stratified Hallmark rank associations on the released atlas QC keys."""
import os
for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[variable] = "1"

import gzip
import hashlib
import json
import sys
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.stats import rankdata

OUT = Path(__file__).resolve().parent
QC_ROOT = OUT.parents[1]
ROOT = QC_ROOT.parent
UP = QC_ROOT / "v1.1执行/01"
PILOT = UP.parent / "03"
OLD = ROOT / "1130_New/DrugCellFunction_株内通路关联补算"
sys.path.insert(0, str(PILOT))
import pilot
from association import correlations, corr_matrix, design
from inputs import DRUGS, GMT, SIG, NCBI, MARKERS

KEY = pilot.KEY
MAIN = "qc-hallmark.csv.gz"
AUDIT = "qc-sensitivity.csv.gz"
LIBS = "library-denominators.csv"
STRATA = "stratum-drug-denominators.csv"
RUN = "qc-hallmark-run.json"
GATE = "HOLD_FOR_SCIENTIFIC_VALIDATION"


def check(test, message):
    if not test:
        raise ValueError(message)


def read_json(path):
    return json.loads(path.read_bytes())


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def rel(path):
    return path.relative_to(ROOT).as_posix()


def canonical(name):
    parts = Path(name).parts
    if parts and parts[0] == "ODRP修正_20261104":
        return QC_ROOT.joinpath(*parts[1:])
    return ROOT / Path(name)


def csv_frame(path):
    return pd.read_csv(path, keep_default_na=False)


def emit(frame, name):
    temp = OUT / (name + ".tmp")
    zipped = name.endswith(".gz")
    if zipped:
        with temp.open("wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, compresslevel=3, mtime=0) as stream:
            frame.to_csv(stream, encoding="utf-8-sig", index=False, lineterminator="\n")
    else:
        frame.to_csv(temp, encoding="utf-8-sig", index=False, lineterminator="\n")
    temp.replace(OUT / name)


class Inputs:
    def __init__(self):
        self.used = {}
        self.expected = {}
        qc = read_json(UP / "QC验收.json")
        frozen = read_json(OLD / "manifest.json")
        pilot_receipt = read_json(PILOT / "运行清单.json")
        for record in qc["inputs"] + qc["outputs"] + frozen["input_files"] + frozen["outputs_and_code"]:
            self.expected[canonical(record["path"])] = record["sha256"]
        for path, digest in pilot_receipt["inputs"].items():
            self.expected[canonical(path)] = digest
        for name in ("pilot.py", "QC后候选通路.csv"):
            self.expected[PILOT / name] = (pilot_receipt["code"] | pilot_receipt["outputs"])[name]
        for path in (UP / "QC验收.json", OLD / "manifest.json", GMT, SIG, NCBI, MARKERS,
                     OLD / "association.py", OLD / "inputs.py", PILOT / "pilot.py",
                     PILOT / "QC后候选通路.csv", QC_ROOT / "current_repair_release.json",
                     ROOT / "1130_New/current_singscore_release.json", UP / "94库QC索引.csv",
                     ROOT / "ODRP_New_Site/web/cell-signatures/manifest.json"):
            self.verify(path)
        repair = read_json(QC_ROOT / "current_repair_release.json")
        self.verify(QC_ROOT / repair["active_eligibility_errata"])
        current = read_json(ROOT / "1130_New/current_singscore_release.json")
        self.release = current["release"]
        check(qc["status"] == "PASS_OFFLINE_IDENTITY_AND_COUNTS" and
              qc["score_release"] == frozen["release"] == self.release and
              qc["scientific_gate"] == frozen["scientific_method_gate"] == current["method_gate"] ==
              repair["scientific_method_gate"] == GATE, "Incompatible releases")
        atlas = read_json(ROOT / "ODRP_New_Site/web/cell-signatures/manifest.json")
        check(atlas["drugs"] == list(DRUGS), "Frozen eligibility bit order differs")
        frames = []
        for key in ("现行表达及评分白名单.csv", "现行合格singscore.csv"):
            item = current["files"][key]
            path = ROOT / "1130_New" / item["path"]
            self.expected[path] = item["sha256"]
            frame = csv_frame(self.verify(path))
            frames.append(frame.loc[frame["技术"].isin(["scRNA-seq", "snRNA-seq"])])
        whitelist, eligible = frames
        check(len(whitelist) == 94 and whitelist["表达测量ID"].is_unique and
              whitelist["当前singscore资格"].eq("included").all(), "Scoring whitelist")
        self.libraries = set(zip(whitelist["研究"], whitelist["表达测量ID"]))
        self.eligible = set(zip(eligible["研究"], eligible["表达测量ID"], eligible["药物"]))
        check(len(self.eligible) == len(eligible) == 730, "Library/drug eligibility")

    def verify(self, path):
        actual = sha(path)
        check(path in self.expected and self.expected[path] == actual, f"Frozen SHA-256 mismatch: {path}")
        self.used[rel(path)] = actual
        return path


def estimate(score, paths, depth, detected, cycle, links, allowed):
    # Batch only pathways with identical finite masks. The estimator and average-rank convention
    # are the frozen implementation. Compare common-support and adjusted ranks on the same cells.
    groups = {}
    for j, link in enumerate(links):
        valid = np.isfinite(paths[:, j]) & (link["remaining"] >= 15)
        groups.setdefault((link["remaining"] >= 15, valid.tobytes()), []).append(j)
    rows = [None] * len(links)
    for (mapped, _), cols in groups.items():
        y = paths[:, cols]
        links_group = [links[i] for i in cols]
        stats = correlations(score, y, depth, detected, cycle, links_group, allowed)
        finite = np.isfinite(score) & np.isfinite(y[:, 0]) & mapped
        keep, C, terms, reasons = design(depth, detected, cycle, finite)
        comparable = bool(terms) and keep.sum() >= 3 and keep.sum() - C.shape[1] >= 2
        common = (corr_matrix(rankdata(score[keep]), rankdata(y[keep], axis=0))
                  if comparable else np.full(len(cols), np.nan))
        covariates = {}
        for name, x in (("off_depth", depth), ("off_detected", detected), ("cycle", cycle)):
            covariates.update(pilot.covariate_info(name, x, finite, terms, reasons))
        for i, j, row in zip(cols, range(len(cols)), stats, strict=True):
            raw = common[j]
            adj = row["partial_rank_r"]
            both = bool(np.isfinite(raw) and np.isfinite(adj))
            status = row["adjusted_status"]
            rows[i] = row | covariates | dict(
                frozen_adjusted_status=status,
                adjusted_status="partial" if status == "full" and "_collinear" in reasons else status,
                gmt_members=links[i]["gmt_members"], n_common_support=int(keep.sum()) if comparable else 0,
                rho_raw_common=raw, rho_adjusted_common=adj, comparable_coefficients=both,
                adjustment_delta=adj-raw if both else np.nan,
                sign_flip=bool(raw*adj < 0) if both else None,
                near_zero_raw=bool(abs(raw) <= pilot.NEAR) if both else None,
                near_zero_adjusted=bool(abs(adj) <= pilot.NEAR) if both else None,
                moved_to_near_zero=bool(abs(raw) > pilot.NEAR and abs(adj) <= pilot.NEAR) if both else None,
                near_zero_band=pilot.NEAR, residual_df=int(keep.sum()-C.shape[1]) if terms else None)
    return rows


def analyze_library(row, inputs):
    study, library = row.study, row.library
    check(row.index_status == "exact_key_join_verified", f"QC index: {library}")
    keys = csv_frame(inputs.verify(canonical(row.whitelist_file)))
    check(len(keys) == row.atlas_observations == row.source_observations-row.qc_excluded and
          keys.barcode.is_unique and keys.study.eq(study).all() and keys.library.eq(library).all(),
          f"QC identifiers: {library}")
    folder = OLD / "by_library" / library
    mapping = csv_frame(inputs.verify(folder / "mapping.csv.gz")).set_index(["drug", "pathway"])
    coverage = csv_frame(inputs.verify(folder / "coverage.csv")).set_index(["model","condition","drug"])
    old_path = inputs.verify(folder / "results.csv.gz")
    details, denoms, pre_descriptive = [], [], []
    with h5py.File(inputs.verify(OLD / "pairs" / (library + ".h5")), "r") as h:
        check((h.attrs["study"], h.attrs["library"], h.attrs["release"], h.attrs["gate"]) ==
              (study, library, inputs.release, GATE), f"Pair release: {library}")
        barcodes = pd.Index(h["barcode"].asstr()[:])
        check(barcodes.is_unique and len(barcodes) == row.source_observations, f"Pair keys: {library}")
        positions = barcodes.get_indexer(keys.barcode)
        check((positions >= 0).all(), f"Unmatched QC barcode: {library}")
        keep = np.zeros(len(barcodes), bool)
        keep[positions] = True
        scores = h["score"][:]
        bitsets = np.isfinite(scores[positions]) @ (1 << np.arange(8))
        check(np.array_equal(bitsets, keys.frozen_score_eligibility_bitset), f"Score mask: {library}")
        drugs = h["drug"].asstr()[:].tolist()
        paths = h["pathway"].asstr()[:].tolist()
        check(drugs == list(DRUGS) and len(set(paths)) == len(paths) == 50 and
              mapping.index.is_unique and len(mapping) == 400, f"Drug/pathway axes: {library}")
        model, cond, cycle, donors = [h[k].asstr()[:] for k in ("model", "condition", "cycle", "donor")]
        strata = sorted(set(zip(model, cond)))
        check(bool(row.library_only) == all(not m for m,c in strata), f"Model resolution: {library}")
        meta = dict(study=study, library=library, technology=row.technology,
                    layer=h.attrs["layer"], unit=h.attrs["unit"], pathway_unit=h.attrs["pathway_unit"],
                    cycle_evidence=h.attrs["cycle_evidence"], depth_evidence=h.attrs["depth_evidence"])
        for j, drug in enumerate(drugs):
            admitted = (study, library, drug) in inputs.eligible
            check(bool(h["drug_released"][j]) == admitted and (admitted or not np.isfinite(scores[:,j]).any()),
                  f"Library/drug gate: {library}/{drug}")
            links = mapping.loc[[(drug,p) for p in paths]].reset_index().to_dict("records")
            check(all(x["mapped"] == x["removed"] + x["remaining"] for x in links), "Mapping counts")
            values = h["pathway_mean"][:, j, :]
            depth, detected = h["off_depth"][:, j], h["off_detected"][:, j]
            for stock, condition in strata:
                before = (model == stock) & (cond == condition)
                after = before & keep
                cv = coverage.loc[(stock, condition, drug)]
                check(int(before.sum()) == cv.n_total, f"Frozen stratum: {library}")
                scope = "within_model" if stock else "library_description_only"
                check(scope == cv.scope, "Scope drift")
                known = set(donors[after]) - {""}
                stratum = meta | dict(model=stock, condition=condition, scope=scope,
                            donor="|".join(sorted(known)), n_independent_donors=len(known),
                            n_without_donor=int((donors[after] == "").sum()), n_libraries=1,
                            n_source_stratum=int(before.sum()), n_qc_stratum=int(after.sum()),
                            library_drug_released=admitted)
                result = estimate(scores[after,j], values[after], depth[after], detected[after], cycle[after], links, admitted)
                details.extend(stratum | r for r in result)
                denoms.append(stratum | dict(drug=drug, n_finite=int(np.isfinite(scores[after,j]).sum()),
                              n_missing=int(np.isnan(scores[after,j]).sum()), n_true_zero=int((scores[after,j] == 0).sum()),
                              n_raw_paths=sum(r["raw_status"] == "estimated" for r in result),
                              n_full=sum(r["adjusted_status"] == "full" for r in result),
                              n_partial=sum(r["adjusted_status"] == "partial" for r in result)))
                if not stock:
                    # The archived within-model table excludes these libraries by design.
                    # Obtain the matching descriptive baseline directly from their pre-QC arrays.
                    prior = correlations(scores[before,j], values[before], depth[before], detected[before],
                                         cycle[before], links, admitted)
                    pre_descriptive.extend(stratum | r for r in prior)
    old = pd.DataFrame(pre_descriptive) if pre_descriptive else csv_frame(old_path)
    baseline = "recomputed_pre_qc_library_description" if pre_descriptive else "archived_pre_qc_within_model"
    frame = pd.DataFrame(details)
    values = ["rho", "partial_rank_r", "n_total", "n_score", "n_raw", "n_adjusted"]
    fields = values + ["raw_status","adjusted_status"]
    previous = old[KEY+fields].rename(columns={f:"pre_qc_"+f for f in fields})
    diff = frame[KEY+["scope"]+fields].merge(previous, on=KEY, how="outer", validate="one_to_one", indicator=True)
    check(diff["_merge"].eq("both").all(), f"Pre/post key mismatch: {library}")
    diff.drop(columns="_merge", inplace=True)
    diff["pre_qc_source"] = baseline
    for col in values:
        old_v = pd.to_numeric(diff["pre_qc_"+col], errors="coerce")
        diff["delta_qc_"+col] = diff[col] - old_v
    denom = dict(study=study, library=library, technology=row.technology,
                 pre_qc=row.source_observations, excluded=row.qc_excluded, post_qc=len(keys),
                 qualified_cell_drug_scores=int(np.isfinite(scores[keep]).sum()), library_only=row.library_only,
                 n_strata=len(strata), whitelist_file=rel(canonical(row.whitelist_file)))
    return frame, diff, denoms, denom


def main():
    inputs = Inputs()
    index = csv_frame(UP / "94库QC索引.csv")
    check(len(index) == 94 and index.study.nunique() == 15 and
          set(zip(index.study,index.library)) == inputs.libraries, "QC and release libraries")
    results, audits, denoms, libraries = [], [], [], []
    for row in index.itertuples(index=False):
        frame, diff, records, lib = analyze_library(row, inputs)
        results.append(frame)
        audits.append(diff)
        denoms.extend(records)
        libraries.append(lib)
        print(f"{row.library_index} {row.library} {lib['post_qc']} QC observations", flush=True)
    frame = pd.concat(results, ignore_index=True)
    audit = pd.concat(audits, ignore_index=True)
    denom = pd.DataFrame(denoms)
    libs = pd.DataFrame(libraries)
    check(tuple(libs[k].sum() for k in ("pre_qc","excluded","post_qc","qualified_cell_drug_scores")) ==
          (373819,40433,333386,1955240), "Global QC denominators")
    check(not frame.duplicated(KEY).any() and len(frame) == 97*8*50 and
          len(audit) == len(frame) and len(denom) == 97*8 and denom.n_finite.sum() == 1955240 and
          denom.groupby("drug").n_qc_stratum.sum().eq(333386).all(), "Stratum coverage")
    check(frame.loc[frame.scope.eq("within_model"), "library"].nunique() == 73 and
          frame.loc[frame.scope.eq("library_description_only"), "library"].nunique() == 21, "Scope")
    pilot_frame = pd.read_csv(PILOT / "QC后候选通路.csv")
    replay = pilot_frame.merge(frame, on=KEY, validate="one_to_one", how="left", suffixes=("_pilot",""), indicator=True)
    check(len(replay) == 1200 and replay["_merge"].eq("both").all(), "Pilot join")
    discrepancy = {}
    for col in ("rho","rho_raw_common","partial_rank_r","n_raw","n_adjusted","n_common_support"):
        a,b = replay[col+"_pilot"],replay[col]
        check(np.allclose(a,b,atol=1e-12,rtol=0,equal_nan=True), "Pilot mismatch: "+col)
        discrepancy[col] = float(np.nanmax(np.abs(a-b)))
    check(replay["adjusted_status_pilot"].equals(replay["adjusted_status"]), "Pilot statuses")
    unchanged = audit[audit.delta_qc_n_total.eq(0)]
    for col in ("rho","partial_rank_r"):
        check(np.allclose(unchanged[col],pd.to_numeric(unchanged["pre_qc_"+col],errors="coerce"),
                         atol=1e-12,rtol=0,equal_nan=True), "Unchanged membership: "+col)
    for data, name in ((frame,MAIN),(audit,AUDIT),(denom,STRATA),(libs,LIBS)):
        emit(data,name)
    scope_summary = {}
    for scope, sub in frame.groupby("scope"):
        subset = libs.loc[libs.library.isin(sub.library.unique())]
        scope_summary[scope] = dict(libraries=len(subset), cells_or_nuclei=int(subset.post_qc.sum()), candidates=len(sub),
            raw_estimable=int(sub.rho.notna().sum()), adjusted_estimable=int(sub.partial_rank_r.notna().sum()),
            adjusted_status={k:int(v) for k,v in sub.adjusted_status.value_counts().items()},
            libraries_with_full=int(sub[sub.adjusted_status.eq("full")].library.nunique()),
            libraries_with_partial=int(sub[sub.adjusted_status.eq("partial")].library.nunique()))
    summary = dict(status="PASS_OFFLINE_QC_RECALCULATION", calculated_utc=datetime.now(timezone.utc).isoformat(),
          release=inputs.release, method_gate=GATE, scope="within-model exploratory associations and separate library-only descriptive associations",
          studies=15, libraries=94, pre_qc_cells_or_nuclei=373819, qc_excluded=40433, cells_or_nuclei=333386,
          qualified_cell_drug_scores=1955240, drugs=len(DRUGS), hallmarks=50, library_model_condition_strata=97,
          candidates=len(frame), raw_estimable=int(frame.rho.notna().sum()), adjusted_estimable=int(frame.partial_rank_r.notna().sum()),
          adjusted_status={k:int(v) for k,v in frame.adjusted_status.value_counts().items()},
          scope_counts=scope_summary, baseline_sources=audit.pre_qc_source.value_counts().to_dict(),
          unchanged_membership_rows=len(unchanged), pilot_checked_rows=len(replay), pilot_max_abs_delta=discrepancy,
          qc_sensitivity={c:dict(comparable=int(audit["delta_qc_"+c].notna().sum()),
              median_abs_change=float(audit["delta_qc_"+c].abs().median()),
              max_abs_change=float(audit["delta_qc_"+c].abs().max()),
              sign_flips=int((audit[c]*pd.to_numeric(audit["pre_qc_"+c],errors="coerce") < 0).sum())) for c in ("rho","partial_rank_r")},
          runtime={k:version(k) for k in ("numpy","scipy","pandas","h5py","anndata")},
          reproducible_command='python -B -X utf8 "'+rel(Path(__file__).resolve())+'"',
          local_skills=[".agents/skills/statistical-analysis/SKILL.md",".agents/skills/anndata/SKILL.md"],
          code_sha256=sha(Path(__file__)), input_sha256=inputs.used,
          output_sha256={name:sha(OUT / name) for name in (MAIN,AUDIT,LIBS,STRATA)})
    temp = OUT / (RUN+".tmp")
    temp.write_text(json.dumps(summary,ensure_ascii=False,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    temp.replace(OUT/RUN)
    print(json.dumps(scope_summary, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
