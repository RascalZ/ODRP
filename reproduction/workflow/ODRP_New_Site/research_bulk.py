"""Read-only views of the local P2 biomarker and benchmark sources."""
import csv
import gzip
import hashlib
import json
import sqlite3
import struct
import zlib
from collections import defaultdict
from contextlib import closing
from functools import lru_cache
from pathlib import Path
from statistics import median

SITE = Path(__file__).resolve().parent
ROOT = SITE.parent
P2 = ROOT / "05_论文与图表/07_P2修订候选稿/site/local"
B31 = SITE / "results/odrp-local-20261202-v2/batch31"
INDEX = SITE / ".runtime/research-bulk-p2-v1.sqlite"
EXPR = ROOT / "1130_New/31_六工具补算/03_基因表达与实测/基因表达索引.sqlite"
RECORD = struct.Struct("<Bddd")
CLASSES = {"细胞毒化疗": "Cytotoxic chemotherapy", "激酶或信号通路抑制/调节": "Kinase / signaling",
           "DNA损伤应答抑制": "DNA damage response", "凋亡调节": "Apoptosis",
           "代谢或炎症酶抑制": "Metabolic / inflammatory enzymes", "表观遗传调节": "Epigenetic",
           "蛋白稳态或靶向降解": "Proteostasis / degradation", "跨类或多机制": "Multiple mechanisms",
           "来源身份未定": "Unresolved identity"}
MATERIALS = {"organoid": "Intact organoids", "organoid_derived_cells": "Organoid-derived cells"}
COHORTS = {"Tiriac": "Tiriac 2018", "长海医院": "HRA002013"}


def ro(path):
    return sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True)


@lru_cache(maxsize=128)
def verified(path, size, modified, expected):
    with path.open("rb") as handle:
        if hashlib.file_digest(handle, "sha256").hexdigest() != expected:
            raise RuntimeError(f"Source fingerprint mismatch: {path.name}")
    return path


def checked(path, entry):
    stat = path.stat()
    if "size" in entry and stat.st_size != entry["size"]:
        raise RuntimeError(f"Source size mismatch: {path.name}")
    return verified(path, stat.st_size, stat.st_mtime_ns, entry["sha256"])


@lru_cache(maxsize=1)
def catalog():
    release = json.loads((P2 / "release.json").read_text("utf8"))
    if (release["release"], release["edition"]) != ("odrp-p2-20261203", "local"):
        raise RuntimeError("Unexpected research release")
    return {Path(e["url"]).name: e for e in release["downloads"]}


def source(name):
    entry = catalog()[name]
    return checked(P2 / entry["url"], entry)


def read_csv(path):
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt", encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


@lru_cache(maxsize=24)
def table(name):
    return read_csv(source(name + ".csv"))


@lru_cache(maxsize=4)
def batch(name):
    entry = next(e for e in json.loads((B31 / "manifest.json").read_text("utf8"))["files"] if e["id"] == name)
    return read_csv(checked(B31 / entry["filename"], entry))


@lru_cache(maxsize=1)
def groups():
    ids = {r["group_id"]: r for r in table("native-compound-identity-and-group-eligibility")}
    return {r["group_id"]: dict(r, mechanism=CLASSES[ids[r["group_id"]]["pharmacological_class"]],
            identity=ids[r["group_id"]]["validated_identity"], material=MATERIALS[r["material"]],
            endpoint={"归一化AUC": "Normalized AUC"}.get(r["endpoint"], r["endpoint"]))
            for r in table("native-native-study-drug-association-groups")}


def effect(gid, feature, symbol, rho, p, q):
    return {"group": gid, "feature": feature, "symbol": symbol or feature, "rho": float(rho),
            "p": float(p), "q": float(q)}


@lru_cache(maxsize=1)
def hallmarks():
    return [effect(r["group_id"], r["feature"], r["symbol"], r["rho_sensitivity"], r["p"], r["q_BH"])
            for r in table("native-native-assay-hallmark-associations")]


def norm(value):
    return value.casefold().replace(" ", "_")


def search(query):
    terms = (query.get("q") or "THBS3").strip()[:180]
    kind = query.get("kind", "auto")
    group_map = groups()
    allowed = {k: v for k, v in group_map.items() if all(not query.get(key) or query[key] == v[key]
               for key in ("mechanism", "material", "study"))}
    if kind == "auto":
        if any(norm(v["drug"]) == norm(terms) for v in group_map.values()):
            kind = "drug"
        elif any(norm(terms) in (norm(r["feature"]), norm(r["feature"][9:])) for r in hallmarks()):
            kind = "pathway"
        else:
            kind = "gene"
    tops = []
    if kind == "drug":
        allowed = {k: v for k, v in allowed.items() if norm(v["drug"]) == norm(terms)}
        rows = [r for r in hallmarks() if r["group"] in allowed]
        with closing(ro(INDEX)) as conn:
            tops = [effect(*r) for r in conn.execute("SELECT gid,feature,symbol,rho,p,q FROM leading ORDER BY gid,q,p,feature") if r[0] in allowed]
    elif kind == "pathway":
        rows = [r for r in hallmarks() if r["group"] in allowed and norm(terms) in (norm(r["feature"]), norm(r["feature"][9:]))]
    elif kind == "gene":
        rows = []
        with closing(ro(INDEX)) as conn:
            for feature, symbol, blob in conn.execute(
                    "SELECT feature,symbol,vec FROM genes WHERE symbol=? COLLATE NOCASE OR feature=? COLLATE NOCASE",
                    (terms, terms)):
                for num, rho, p, q in RECORD.iter_unpack(zlib.decompress(blob)):
                    gid = f"G{num:03}"
                    if gid in allowed:
                        rows.append(effect(gid, feature, symbol, rho, p, q))
    else:
        raise ValueError("Unknown search mode")
    if query.get("sig") == "1":
        rows = [r for r in rows if r["q"] < .05]
        tops = [r for r in tops if r["q"] < .05]
    rows.sort(key=lambda r: (r["q"], r["p"], r["group"], r["feature"]))
    return {"kind": kind, "term": terms, "effects": rows, "top": tops}


@lru_cache(maxsize=1)
def assay_records():
    return {r["Batch 18 source row"]: r for r in table("ref-original-assay-record-index")}


@lru_cache(maxsize=1)
def checked_expression():
    entries = json.loads(source("native-input-fingerprints.json").read_text("utf-8-sig"))
    record = next(e for e in entries if Path(e["path"]).name == EXPR.name)
    return checked(EXPR, record)


@lru_cache(maxsize=128)
def detail(gid, feature):
    g = groups().get(gid)
    if not g:
        raise ValueError("Unknown study–drug group")
    with closing(ro(checked_expression())) as db:
        samples = {(gsm, model, cond): (idx, json.loads(meta)["expression_unit"]) for idx, gsm, model, cond, meta
                   in db.execute("SELECT sample_index,gsm,model,condition,metadata FROM sample WHERE study=?", (g["study"],))}
        if feature.startswith("HALLMARK_"):
            with closing(ro(INDEX)) as idx:
                row = idx.execute("SELECT vec FROM pathways WHERE study=? AND feature=?", (g["study"], feature)).fetchone()
        else:
            row = db.execute("SELECT display_values FROM gene WHERE study=? AND feature=?", (g["study"], feature)).fetchone()
    if not row:
        raise ValueError("Feature unavailable in this matrix")
    values = [v[0] for v in struct.iter_unpack("<d", row[0])]
    records = assay_records()
    points = []
    unit = "Mean within-sample Entrez rank (0–1)"
    for r in table("native-model-level-assay-endpoints"):
        if any(g[k] != r[k] for k in ("study", "drug", "arm", "rna_condition")):
            continue
        ids = r["rna_ids"].split(";")
        axes = [samples[(i, r["model"], r["rna_condition"])] for i in ids]
        if not feature.startswith("HALLMARK_"):
            unit = {"作者归一化counts": "Author-normalized counts", "作者FPKM": "Author FPKM"}.get(axes[0][1], axes[0][1])
        refs = [records[i] for i in r["source_rows"].split("|")]
        points.append({"model": r["model"], "donor": r["donor"], "x": median(values[k] for k, _ in axes),
                       "y": float(r["negative_median_endpoint"]), "rna": r["rna_ids"],
                       "hours": g["hours"], "material": g["material"], "source_rows": r["source_rows"],
                       "evidence": " | ".join(sorted({v["Measurement type"] for v in refs})),
                       "records": " | ".join(v["Record ID"] for v in refs),
                       "condition": " | ".join(sorted({v["Assay comparison context"] for v in refs}))})
    if len(points) != int(g["models"]):
        raise RuntimeError("Mismatch in the frozen group denominator")
    boot = next((r for r in table("native-donor-resampling-for-leading-features")
                 if r["group_id"] == gid and r["feature"] == feature), None)
    return {"points": points, "unit": unit, "endpoint": g["endpoint"],
            "bootstrap": [float(boot["donor_boot_lo"]), float(boot["donor_boot_hi"])] if boot else None}


@lru_cache(maxsize=1)
def waterfall_rows():
    eligible = {(r["研究"], r["表达测量ID"], r["模型键"], r["药物"]) for r in table("ref-measurement-level-rank-scores")
                if r["逐株定位"] == "是" and r["归株待核"] == "否"}
    return [r for r in batch("stocks-line-scores") if r["Score"] and r["technology"] == "bulk RNA-seq"
            and all((r["study"], m, r["model_id"], r["drug"]) in eligible for m in r["eligible_measurements"].split(" | "))]


@lru_cache(maxsize=1)
def benchmark():
    lines = [dict(study=COHORTS[r["cohort"]], drug=r["drug"], model=r["stock"], donor=r["donor_key"], score=float(r["score"]),
                  source=r["signature"], gdsc=float(r["gdsc_available_score"]) if r["gdsc_available_score"] else None,
                  auc=float(r["auc"]), PurIST=r["PurIST"], Moffitt=r["Moffitt"]) for r in table("external-line-level-subtype-cycle-and-drug-response")]
    forest = []
    for gdsc, name in [(False, "external-rank-concordance-within-each-pancreatic-study"),
                       (True, "external-whole-study-tests-of-gdsc2-trained-signatures")]:
        for r in table(name):
            forest.append(dict(study=COHORTS[r.get("cohort") or r["held_out_study"]], drug=r["drug"],
                source="GDSC2 25+25" if gdsc else r["method"], coverage=r.get("coverage_primary") != "False",
                **{k:float(r[k]) for k in ("rho", "concordance", "conc_lo", "conc_hi","pairs","units","n")}))
    cycles = [dict(study=COHORTS[r["cohort"]], **r) for r in table("external-bulk-cell-cycle-partial-correlations")]
    conditions = sorted({(r["study"], r["drug"], r["condition"], r["platform"]) for r in waterfall_rows()})
    return {"lines": lines, "forest": forest, "cycles": cycles, "waterfalls": conditions,
            "dose": batch("paired-dose-points"), "ovary": table("ref-gse172016-abcb1-example")}


def route(path, query):
    prefix = "/api/research/bulk/"
    if not path.startswith(prefix):
        return None
    action = path[len(prefix):]
    if action == "catalog":
        return {"groups": groups(), "hallmarks": sorted({r["feature"] for r in hallmarks()}),
                "summary": json.loads(source("native-summary.json").read_text("utf-8-sig"))}
    if action == "search":
        return search(query)
    if action == "detail":
        return detail(query.get("group", ""), query.get("feature", "")[:200])
    if action == "benchmark":
        return benchmark()
    if action == "waterfall":
        return {"rows": [r for r in waterfall_rows() if all(r[k] == query.get(k) for k in ("study", "drug", "condition","platform"))]}
    return None
