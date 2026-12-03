"""Read-only projections of batch 31 treatment contrasts and the verified Figure 6 tables."""
import csv
import gzip
import hashlib
import itertools
import json
import math
import os
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
import sqlite3
import tempfile
import threading
import zlib

ROOT = Path(__file__).resolve().parent
BATCH = ROOT / "results/odrp-local-20261202-v2/batch31"
FIGURE = ROOT.parent / "05_论文与图表/04_修订工作_v1.1/08_培养条件与治疗暴露的同株比较/交付_v2_路径更新"
MANIFEST = BATCH / "manifest.json"
INDEX = ROOT / ".runtime/research-drift-v1.sqlite"
LOCK = threading.Lock()


def numeric(value):
    if value in (None, "", "NA", "NaN"):
        return None
    n = float(value)
    return n if math.isfinite(n) else None


def source_rows(files, key):
    record = files[key]
    path = BATCH / record["filename"]
    if hashlib.sha256(path.read_bytes()).hexdigest() != record["sha256"]:
        raise RuntimeError("Batch 31 dataset fingerprint mismatch: " + key)
    with gzip.open(path, "rt", encoding="utf-8-sig", newline="") as data:
        yield from csv.DictReader(data)


def build(db, checksum):
    manifest = json.loads(MANIFEST.read_text("utf-8-sig"))
    files = {r["id"]: r for r in manifest["files"]}
    contrasts = list(source_rows(files, "pathways-contrasts"))
    designs = {row["contrast"]: row for row in contrasts}
    followup = next(r for r in source_rows(files, "pathways-followup-contrasts") if r["contrast"] == "FH535_vs_DMSO")
    designs[followup["contrast"]] = dict(contrast=followup["contrast"], study=followup["study"],
        model="Shared genetic source", matrix="", treatment="FH535 vs DMSO", duration="",
        control_libraries=3, treatment_libraries=3, model_count=None, method=followup["inference"],
        genes_with_p=0, control_gsm=followup["control_gsm"], treatment_gsm=followup["treated_gsm"])
    allowed = set(designs)
    if any(d["study"] in {"GSE131640", "GSE244082"} for d in designs.values()):
        raise RuntimeError("Excluded study in primary contrast table.")
    db.execute("CREATE TABLE payload (key TEXT PRIMARY KEY, data BLOB NOT NULL)")

    def put(key, value):
        encoded = json.dumps(value, ensure_ascii=False, separators=(",", ":"), allow_nan=False).encode()
        db.execute("INSERT INTO payload VALUES (?,?)", (key, zlib.compress(encoded, 3)))

    pathways = defaultdict(list)
    leading = defaultdict(list)
    for row in source_rows(files, "pathways-members"):
        if row["contrast"] in allowed and row["leading_edge"].upper() == "TRUE":
            leading[row["contrast"], row["pathway"]].append(row["gene_id"])
    for row in source_rows(files, "pathways-hallmark"):
        key, pathway = row["contrast"], row["pathway"]
        if key in allowed:
            pathways[key].append(dict(pathway=pathway, es=numeric(row["ES"]), nes=numeric(row["NES"]),
                q=numeric(row["BH"]), members=int(row["ranked_members"]), leading=leading[key, pathway]))
    for row in source_rows(files, "pathways-followup-hallmark"):
        if row["contrast"] == followup["contrast"]:
            pathways[followup["contrast"]].append(dict(pathway=row["term"], es=numeric(row["ES"]),
                nes=None, q=numeric(row["FDR"]), members=int(row["overlap"]),
                leading=list(filter(None,row["leading_edge_entrez"].split("|")))))
    written = set()
    for key, rows in itertools.groupby(source_rows(files, "pathways-gene-effects"), key=lambda r: r["contrast"]):
        if key not in allowed:
            continue
        points = [[r["gene_symbol"] or r["feature"], r["entrez"], numeric(r["effect"]),
                   numeric(r["fit_log2FC"]), numeric(r["fit_BH"])] for r in rows]
        put(key, dict(design=designs[key], genes=points, pathways=pathways[key]))
        written.add(key)
    key = followup["contrast"]
    points = [[r["symbol"] or r["source_feature"], r["entrez"], numeric(r["effect"]), None, None]
              for r in source_rows(files, "pathways-genes-fh535-vs-dmso")]
    put(key, dict(design=designs[key], genes=points, pathways=pathways[key]))
    if written | {key} != allowed:
        raise RuntimeError("A released contrast has no corresponding treatment results.")
    put("options", list(designs.values()))
    put("manifest", checksum)
    db.commit()


@lru_cache(maxsize=2)
def ready(mtime, size):
    checksum = hashlib.sha256(MANIFEST.read_bytes()).hexdigest()
    with LOCK:
        if INDEX.is_file():
            with sqlite3.connect(INDEX.as_uri()+"?mode=ro", uri=True) as db:
                saved = db.execute("SELECT data FROM payload WHERE key='manifest'").fetchone()
            if saved and json.loads(zlib.decompress(saved[0])) == checksum:
                return
        handle, tmp = tempfile.mkstemp(dir=INDEX.parent, prefix="drift-", suffix=".sqlite")
        os.close(handle)
        try:
            db = sqlite3.connect(tmp)
            try:
                build(db, checksum)
            finally:
                db.close()
            os.replace(tmp, INDEX)
        finally:
            Path(tmp).unlink(missing_ok=True)


def result(key):
    st = MANIFEST.stat()
    ready(st.st_mtime_ns, st.st_size)
    with sqlite3.connect(INDEX.as_uri()+"?mode=ro", uri=True) as db:
        row = db.execute("SELECT data FROM payload WHERE key=?", (key,)).fetchone()
    return json.loads(zlib.decompress(row[0])) if row else None


def matrices():
    manifest = json.loads((FIGURE / "manifest.json").read_text("utf-8-sig"))
    tables = {}
    for key, filename in (("lines", "图6A_株条件取值链.csv"), ("matrices", "图6A_逐条件.csv"), ("readings", "图6A_原表AUC读数.csv")):
        path = FIGURE / filename
        if hashlib.sha256(path.read_bytes()).hexdigest() != manifest["输出SHA256"][filename]:
            raise RuntimeError("Figure 6 dataset fingerprint mismatch.")
        with path.open(encoding="utf-8-sig", newline="") as source:
            tables[key] = list(csv.DictReader(source))
    return tables


def route(path, query):
    suffix = path.removeprefix("/api/research/drift/")
    if suffix == "matrix":
        return matrices()
    if suffix == "options":
        return result("options")
    if suffix == "contrast" and query.get("id") not in ("options", "manifest"):
        return result(query.get("id", "paired_donors|Matrigel"))
    return None


if __name__ == "__main__":
    print(f"{len(result('options'))} contrasts; {len(matrices()['lines'])} matrix–line observations")
