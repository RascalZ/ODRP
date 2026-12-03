"""Read-only figure data for the local single-cell and pathway workspaces."""
from collections import defaultdict
import csv
from functools import lru_cache
import gzip
import hashlib
import io
import json
from pathlib import Path
from statistics import median

import signature_pathways as pathways

ROOT = Path(__file__).resolve().parent.parent
P1 = ROOT / "05_论文与图表/06_P1修订候选稿/release_manifest.json"
COMPOSITION = ROOT / "02_数据质控与准入/P1修订/03_顺铂组成"
PILOT = ROOT / "02_数据质控与准入/v1.1执行/07"
ERRATA = ROOT / "02_数据质控与准入/cohort/eligibility_errata_20261104.json"
FROZEN = ("图5C_来源尺度混合梯度.csv", "跨株排序的重抽不确定性.csv", "图5D_同库中位差.csv", "独立核验.json", "复算来源.json")


def revisions(files):
    return tuple((s.st_mtime_ns, s.st_size) for s in map(Path.stat, files))


def verified(path, digest):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError("The selected single-cell source differs from its release.")
    return data


def table(data):
    return csv.DictReader(io.StringIO(data.decode("utf-8-sig"), newline=""))


@lru_cache(maxsize=1)
def composition(stamps):
    manifest = json.loads(P1.read_bytes())
    section = manifest["sections"]["混合组成"]
    refs = {(P1.parent / f["path"]).resolve(): f["sha256"] for f in section["files"]}
    blobs = {name: verified(COMPOSITION / name, refs[COMPOSITION / name]) for name in FROZEN}
    witness = json.loads(blobs["独立核验.json"])
    provenance = json.loads(blobs["复算来源.json"])
    inputs = provenance["source_sha256"]
    for path in (pathways.INPUT_PATHS["repair"], pathways.INPUT_PATHS["score"], ERRATA):
        verified(path, inputs[path.relative_to(ROOT).as_posix()])
    if (manifest["scientific_method_gate"] != pathways.GATE or
            provenance["method_gate"] != pathways.GATE or witness["status"] != "PASS_OFFLINE_P1_COMPOSITION"):
        raise ValueError("The single-cell composition release is unavailable.")
    audit_path = PILOT / "验收.json"
    pilot = json.loads(verified(audit_path, inputs[audit_path.relative_to(ROOT).as_posix()]))
    rows = list(table(gzip.decompress(verified(PILOT / "figure5A_cells.csv.gz", pilot["output_sha256"]["figure5A_cells.csv.gz"]))))
    by_type = defaultdict(list)
    for cell in rows:
        by_type[cell["type"]].append(cell)
    detection = []
    for population, cells in by_type.items():
        for arm, members in (("sensitivity", 18), ("resistance", 42)):
            def quartiles(field, scale):
                values = sorted(float(c[arm + field]) * scale for c in cells)
                result = []
                for fraction in (.25, .5, .75):
                    position = (len(values) - 1) * fraction
                    index = int(position)
                    result.append(values[index] + (position - index) * (values[min(index + 1, len(values) - 1)] - values[index]))
                return result
            detection.append(dict(population=population, arm=arm, members=members, cells=len(cells),
                                  detection=quartiles("_detected", 100/members), expression=quartiles("_mean_expression", 1)))
    gradients = []
    for row in table(blobs[FROZEN[0]]):
        pct = int(row["fibroblast_pct"])
        if pct <= 30:
            gradients.append(dict(model=row["model"], library=row["library"], signature=row["signature"], size=int(row["sample_size"]),
                                  pct=pct, median=float(row["median"]), low=float(row["lower"]), high=float(row["upper"]),
                                  change=float(row["difference_from_0pct"]), n=int(row["qualified"]), draws=int(row["replicates"])))
    uncertainty = [
        dict(signature=r["signature"], size=int(r["sample_size"]), pct=int(r["pct_a"]),
             low=float(r["empirical_difference_lo"]), high=float(r["empirical_difference_hi"]))
        for r in table(blobs[FROZEN[1]]) if r["pct_a"] == r["pct_b"] and int(r["pct_a"]) <= 30
    ]
    effects = [dict(model=r["model"], library=r["library"], fibroblast=int(r["n_common_fibroblast"]),
                    epithelial=int(r["n_common_epithelial"]), original=float(r["common_original"]), reduced=float(r["common_reduced"]))
               for r in table(blobs[FROZEN[2]])]
    return dict(release=manifest["release_id"], gate=provenance["method_gate"], detection=detection,
                gradients=gradients, uncertainty=uncertainty, effects=effects)


@lru_cache(maxsize=1)
def overview(stamps):
    version = json.loads(pathways.MANIFEST.read_bytes())["local_site_release"]
    options, results, _ = pathways._load(version, stamps)
    libraries = defaultdict(list)
    for group in options["strata"]:
        libraries[group["study"], group["library"]].append(group)
    columns = []
    cells = []
    for (study, library), strata in sorted(libraries.items()):
        column = len(columns)
        columns.append(dict(study=study, library=library, technology=strata[0]["technology"],
                            strata=[dict(id=s["id"], model=s["model"], condition=s["condition"]) for s in strata],
                            libraryOnly=all(s["library_only"] for s in strata)))
        for drug_index, drug in enumerate(options["drugs"]):
            rows = [r for item in strata for r in results[item["id"], drug]]
            valid = [r for r in rows if r["comparable_coefficients"] and r["rho_raw_common"] is not None and r["rho_adjusted_common"] is not None]
            shifts = [r["rho_adjusted_common"] - r["rho_raw_common"] for r in valid]
            cells.append(dict(column=column, drug=drug_index, delta=median(shifts) if shifts else None,
                              comparable=len(valid), candidates=len(rows), full=sum(r["adjusted_status"] == "full" for r in valid),
                              partial=sum(r["adjusted_status"] == "partial" for r in valid)))
    return dict(release=options["release"], libraries=columns, drugs=options["drugs"], cells=cells)


def route(path, query):
    if path == "/api/research/cell/admixture":
        files = [P1, *(COMPOSITION / name for name in FROZEN), PILOT / "验收.json", PILOT / "figure5A_cells.csv.gz",
                 pathways.INPUT_PATHS["repair"], pathways.INPUT_PATHS["score"], ERRATA]
        return composition(revisions(files))
    if path == "/api/research/cell/pathway-overview":
        return overview(revisions((pathways.MANIFEST, *pathways.INPUT_PATHS.values())))
    return None
