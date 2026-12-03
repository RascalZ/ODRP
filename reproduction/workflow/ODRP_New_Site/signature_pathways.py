"""Read the verified within-line Hallmark results for the loopback ODRP preview."""
from collections import defaultdict
import csv
from functools import lru_cache
import gzip
import hashlib
import io
import json
from pathlib import Path

from flask import Blueprint, Response, abort, jsonify, redirect, request, send_file


SITE = Path(__file__).resolve().parent
ROOT = SITE.parent
NEW = ROOT / "1130_New"
CANDIDATE = ROOT / "05_论文与图表/05_P0修订候选稿/offline"
MANIFEST = CANDIDATE / "release_manifest.json"
HALL = ROOT / "02_数据质控与准入/P0修订/P0-2_Hallmark"
INPUT_PATHS = {
    "p0_hall": HALL / "qc-hallmark.csv.gz",
    "p0_hall_strata": HALL / "stratum-drug-denominators.csv",
    "p0_hall_libs": HALL / "library-denominators.csv",
    "p0_hall_run": HALL / "qc-hallmark-run.json",
    "p0_hall_witness": HALL / "independent-audit.json",
    "repair": ROOT / "02_数据质控与准入/current_repair_release.json",
    "score": NEW / "current_singscore_release.json",
}
GATE = "HOLD_FOR_SCIENTIFIC_VALIDATION"
CONDITIONS = {
    "此样本未核到相对于药敏试验给药的采样时点": "Sampling time relative to the drug assay unconfirmed",
    "体外取RNA与用药时序未证实": "Timing of RNA collection relative to treatment unconfirmed",
    "体外给药/放化疗": "In vitro chemoradiation",
    "样本注明体外未处理": "Untreated in vitro",
    "Matrigel-free": "Matrigel-free", "BME": "BME", "Collagen": "Collagen",
}
UNITS = {
    "作者基因计数 X": "Author gene counts (X)", "作者TPM": "Author TPM",
    "与作者原表抽验相符的基因计数": "Gene counts checked against the author table",
    "作者 raw.X，log1p(TP10K)，全基因层": "Author raw.X, log1p(TP10K), full gene axis",
    "作者10x基因表达计数": "Author 10x gene expression counts", "作者 Seurat LogNormalized": "Author Seurat LogNormalized",
    "作者log表达": "Author log expression", "作者标准化单细胞表达": "Author normalized single-cell expression",
    "作者UMI计数": "Author UMI counts", "CellBender校正UMI": "CellBender-corrected UMI counts",
    "作者整合表达矩阵": "Author integrated expression", "作者基因计数": "Author gene counts",
}
COEFFICIENTS = ("rho", "partial_rank_r", "rho_raw_common", "rho_adjusted_common")
RESULT_COUNTS = ("mapped", "removed", "remaining", "n_total", "n_score", "n_raw", "n_adjusted", "n_common_support")
RESULT_CODES = ("raw_status", "adjusted_status", "covariates", "covariate_limitations")


def _verified(path, ref):
    data = path.read_bytes()
    if len(data) != ref["bytes"] or hashlib.sha256(data).hexdigest() != ref["sha256"]:
        raise ValueError("Published file fingerprint changed")
    return data


def _table(data, compressed=False):
    if compressed:
        data = gzip.decompress(data)
    return csv.DictReader(io.StringIO(data.decode("utf-8-sig"), newline=""))


def _stratum(row):
    fields = ("technology", "study", "library", "model", "condition")
    key = tuple(row[k] for k in fields)
    ident = hashlib.sha256(json.dumps(key, ensure_ascii=False).encode("utf-8")).hexdigest()[:16]
    return ident, dict(id=ident, technology=key[0], study=key[1], library=key[2],
                       model=key[3], condition=CONDITIONS[key[4]], library_only=row["scope"] == "library_description_only")


@lru_cache(maxsize=1)
def _load(version, file_revisions):
    # file_revisions makes a changed input or release invalidate the cache.
    manifest = json.loads(MANIFEST.read_bytes())
    blobs = {}
    for key, path in INPUT_PATHS.items():
        ref = manifest["inputs"][key]
        if ref["path"] != path.relative_to(ROOT).as_posix():
            raise ValueError("Unexpected release source")
        blobs[key] = _verified(path, ref)
    run = json.loads(blobs["p0_hall_run"])
    witness = json.loads(blobs["p0_hall_witness"])
    repair, current = (json.loads(blobs[key]) for key in ("repair", "score"))
    if not (manifest["status"] == "offline_candidate" and manifest["production_import"] is False
            and manifest["local_site_release"] == version and manifest["score_release"] == current["release"] == run["release"]
            and manifest["scientific_method_gate"] == GATE == repair["scientific_method_gate"] == current["method_gate"] == run["method_gate"]
            and current["allow_production_website_import"] is False and repair["allow_production_website_import"] is False
            and run["status"] == "PASS_OFFLINE_QC_RECALCULATION" and witness["status"] == "PASS_INDEPENDENT_QC_AUDIT"
            and witness["main_sha256"] == manifest["inputs"]["p0_hall"]["sha256"]):
        raise ValueError("Unverified release")
    index = {}
    studies = {}
    for row in _table(blobs["p0_hall_libs"]):
        key = (row["technology"], row["study"])
        index[(*key, row["library"])] = row
        study = studies.setdefault(key, dict(technology=key[0], study=key[1], library_only=True))
        study["library_only"] &= row["library_only"] == "True"
    coverage, strata, results, drugs = {}, {}, defaultdict(list), set()
    for row in _table(blobs["p0_hall_strata"]):
        ident, group = _stratum(row)
        library = index[row["technology"], row["study"], row["library"]]
        group.update(n_libraries=int(row["n_libraries"]), n_donors_known=int(row["n_independent_donors"]), donor=row["donor"],
                     aggregation=row["scope"], scope=row["scope"])
        strata[ident] = group
        coverage[ident, row["drug"]] = dict(
            library=row["library"], model=row["model"], condition=group["condition"],
            unit=UNITS[row["unit"]], library_drug_released=row["library_drug_released"] == "True",
            n_donors_known=group["n_donors_known"], n_total=int(row["n_qc_stratum"]),
            n_score=int(row["n_finite"]), n_missing=int(row["n_missing"]), n_true_zero=int(row["n_true_zero"]),
            n_source_stratum=int(row["n_source_stratum"]), library_post_qc=int(library["post_qc"]))
        drugs.add(row["drug"])
    for row in _table(blobs["p0_hall"], compressed=True):
        ident, _ = _stratum(row)
        results[ident, row["drug"]].append(dict(pathway=row["pathway"],
            comparable_coefficients=row["comparable_coefficients"] == "True",
            **{field: int(row[field]) for field in RESULT_COUNTS},
            **{field: float(row[field]) if row[field] else None for field in COEFFICIENTS},
            **{field: row[field] for field in RESULT_CODES}))
    if not (len(index) == run["libraries"] and len(studies) == run["studies"] and len(drugs) == run["drugs"]
            and len(strata) == run["library_model_condition_strata"] and set(coverage) == set(results)
            and len(results) == len(strata) * len(drugs)
            and all(len(group) == len({r["pathway"] for r in group}) == run["hallmarks"] for group in results.values())):
        raise ValueError("Incomplete release")
    default = next(s for s in strata.values() if s["model"] == "GSE303732/KG208Ap")
    options = dict(technologies=sorted({s[0] for s in studies}), drugs=sorted(drugs),
                   studies=sorted(studies.values(), key=lambda s: (s["technology"], s["study"])),
                   strata=sorted(strata.values(), key=lambda s: (s["technology"], s["study"], s["model"], s["library"])),
                   defaults=dict(technology=default["technology"], study=default["study"], stratum=default["id"], drug="Oxaliplatin"),
                   release=manifest["release_id"], score_release=current["release"], scientific_gate=GATE)
    return options, results, coverage


def _selection(catalog):
    options, results, coverage = catalog
    preset = options["defaults"]
    sid, study, tech = (request.args.get(k, "") for k in ("stratum", "study", "technology"))
    drug = request.args.get("drug") or preset["drug"]
    candidates = [s for s in options["strata"] if (not study or s["study"] == study)
                  and (not tech or s["technology"] == tech) and (not sid or s["id"] == sid)]
    if not candidates or drug not in options["drugs"]:
        abort(400, description="Unknown or mismatched technology, study, stratum or drug.")
    choice = next((s for s in candidates if s["id"] == preset["stratum"]), candidates[0])
    selection = dict(stratum=choice["id"], drug=drug, **choice)
    rows = results[choice["id"], drug]
    support = [coverage[choice["id"], drug]]
    return dict(selection=selection, rows=rows, coverage=support, release=options["release"],
                score_release=options["score_release"], scientific_gate=GATE)


def _export_rows(selected, drug, rows, options):
    shared = {k: selected[k] for k in ("technology", "study", "library", "model", "condition",
                                         "n_libraries", "n_donors_known", "aggregation", "scope")}
    shared.update(stratum=selected["id"], drug=drug, release=options["release"],
                  score_release=options["score_release"], scientific_gate=GATE)
    for row in rows:
        yield shared | row


def _csv_stream(records):
    output = io.StringIO(newline="")
    writer = None
    for count, row in enumerate(records, start=1):
        if writer is None:
            writer = csv.DictWriter(output, fieldnames=list(row))
            writer.writeheader()
        writer.writerow(row)
        if count % 256 == 0:
            yield output.getvalue()
            output.seek(0)
            output.truncate()
    if output.tell():
        yield output.getvalue()


def register_signature_pathways(app, version):
    bp = Blueprint("signature_pathways", __name__, url_prefix="/api/signature-pathways")

    @app.get("/candidate/<path:filename>")
    def candidate_file(filename):
        pages = {"index.html":"home", "statistics.html":"statistics", "download.html":"download",
                 "screens.html":"search", "genes.html":"pdo-biomarkers", "cell-map.html":"single-cell-atlas"}
        if filename in pages:
            return redirect("/#" + pages[filename], code=302)
        if filename in {"site.css", "site.js"}:
            abort(410)
        try:
            frozen = MANIFEST.read_bytes()
            manifest = json.loads(frozen)
            if (manifest["local_site_release"] != version or manifest["scientific_method_gate"] != GATE
                    or manifest["production_import"] is not False or manifest["status"] != "offline_candidate"):
                raise ValueError("Candidate release verification failed")
            files = {entry["path"]: entry for entry in manifest["downloads"]}
            if filename == MANIFEST.name:
                content = frozen
            elif filename.startswith("download/") and filename in files and Path(filename).parts == ("download", Path(filename).name):
                content = _verified(CANDIDATE / filename, files[filename])
            else:
                abort(404)
            return send_file(io.BytesIO(content), download_name=Path(filename).name,
                             as_attachment=filename in files, max_age=0)
        except (OSError, ValueError, KeyError):
            abort(409, description="The verified manuscript release is unavailable.")

    def catalog():
        paths = (MANIFEST, *INPUT_PATHS.values())
        try:
            revisions = tuple((s.st_mtime_ns, s.st_size) for s in map(Path.stat, paths))
            data = _load(version, revisions)
            if request.args.get("rev", version) not in {version, data[0]["release"]}:
                abort(409, description="The requested data release is unavailable.")
            return data
        except (OSError, KeyError, ValueError, StopIteration) as exc:
            app.logger.error("Signature pathway release verification failed: %s", exc)
            abort(409, description="The verified local signature and pathway release is unavailable.")

    @bp.get("/options")
    def options():
        return jsonify(catalog()[0])

    @app.get("/api/atlas-signature-pathways")
    def atlas_signature_pathways():
        options, results, _ = catalog()
        drug = request.args.get("drug", "")
        model = request.args.get("model", "")
        pathways = []
        for group in options["strata"]:
            short = group["model"].removeprefix("GSE303732/")
            if group["study"] != "GSE303732" or model not in ("", short, group["model"]):
                continue
            for row in results.get((group["id"], drug), ()):
                pathways.append(dict(pathway=row["pathway"], model=short, donor=group["donor"], cells=row["n_common_support"],
                    members=row["remaining"], excluded_signature=row["removed"], rho=row["rho_raw_common"],
                    partial_rank_r=row["rho_adjusted_common"], gene_set_version="Hallmark 2025.1.Hs",
                    adjusted_status=row["adjusted_status"], comparable_coefficients=row["comparable_coefficients"]))
        return jsonify(study="GSE303732", drug=drug, model=model, scope="within-line descriptive",
                       release=options["release"], pathways=pathways)

    @bp.get("")
    def result():
        return jsonify(_selection(catalog()))

    @bp.get("/export")
    def export():
        dataset = catalog()
        options, results, _ = dataset
        scope = request.args.get("scope", "selection")
        if scope == "technology":
            tech = request.args.get("technology")
            if tech not in options["technologies"]:
                abort(400, description="Select a sequencing technology for this download.")
            records = (row for s in options["strata"] if s["technology"] == tech
                       for drug in options["drugs"]
                       for row in _export_rows(s, drug, results[s["id"], drug], options))
            filename = f"signature-pathways-{tech}.csv"
        elif scope == "selection":
            data = _selection(dataset)
            selected = data["selection"]
            records = _export_rows(selected, selected["drug"], data["rows"], options)
            filename = f"signature-pathways-{selected['stratum']}-{selected['drug']}.csv"
        else:
            abort(400, description="Unknown download scope.")
        return Response(_csv_stream(records), mimetype="text/csv",
                        headers={"Content-Disposition": f'attachment; filename="{filename}"'})

    app.register_blueprint(bp)
