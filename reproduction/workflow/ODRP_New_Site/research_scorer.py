"""Read-only, local custom signature evaluation on frozen bulk and native-screen axes."""
import csv
from collections import defaultdict
from functools import lru_cache
import hashlib
import io
import json
from pathlib import Path
import re
from zipfile import ZipFile

import numpy as np
from scipy.stats import rankdata
from werkzeug.exceptions import BadRequest


ROOT = Path(__file__).resolve().parent.parent
CACHE = ROOT / "02_数据质控与准入/P2修订/03_网站/custom-scorer"
P2 = ROOT / "05_论文与图表/07_P2修订候选稿"
LOCAL = P2 / "site/local"
NEW = ROOT / "1130_New"
MATERIAL = {"organoid": "Intact organoid", "organoid_derived_cells": "Organoid-derived cells"}
CANCER = {"Tiriac 2018": "Pancreatic", "HRA002013": "Pancreatic",
          "GSE103990": "Urothelial", "GSE280749": "Urothelial"}
CLASSES = {"细胞毒化疗": "Cytotoxic chemotherapy", "激酶或信号通路抑制/调节": "Kinase / signaling",
           "表观遗传调节": "Epigenetic", "DNA损伤应答抑制": "DNA damage response",
           "跨类或多机制": "Multiple mechanisms", "蛋白稳态或靶向降解": "Proteostasis / degradation",
           "凋亡调节": "Apoptosis", "代谢或炎症酶抑制": "Metabolic / inflammatory enzymes",
           "来源身份未定": "Unresolved source identity"}
BOOTSTRAPS = 1000


def load_json(p):
    return json.loads(p.read_text(encoding="utf-8-sig"))


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


@lru_cache(maxsize=1)
def state():
    manifest = load_json(CACHE / "manifest.json")
    current = load_json(NEW / "current_singscore_release.json")
    if (manifest["release"] != current["release"] or manifest["method_gate"] != current["method_gate"]
            or manifest["p2"] != load_json(P2 / "release_manifest.json")["release_id"]):
        raise RuntimeError("The signature index must be rebuilt for the current release.")
    for name in ("现行表达及评分白名单.csv", "现行合格singscore.csv"):
        rec = current["files"][name]
        path = NEW / rec["path"]
        if (manifest["inputs"].get(path.relative_to(ROOT).as_posix()) != rec["sha256"]
                or sha(path) != rec["sha256"]):
            raise RuntimeError("The current expression qualification roster has changed.")
    index = CACHE / manifest["file"]
    if sha(index) != manifest["sha256"]:
        raise RuntimeError("The custom rank index failed its release fingerprint.")
    with np.load(index, allow_pickle=False) as bundle:
        symbols = bundle["symbols"].tolist()
        ranks = bundle["ranks"]
        columns = json.loads(str(bundle["records"]))
    exact = {g: i for i, g in enumerate(symbols)}
    folded = {}
    for i, sym in enumerate(symbols):
        name = sym.upper()
        folded[name] = i if name not in folded else None
    catalog = {r["url"]: r for r in load_json(LOCAL / "catalog.json")}

    def read(name):
        key = "downloads/native-" + name + ".csv"
        path = LOCAL / key
        if sha(path) != catalog[key]["sha256"]:
            raise RuntimeError(f"Changed P2 data file {name}")
        with path.open(encoding="utf-8-sig", newline="") as f:
            return list(csv.DictReader(f))

    by_key = defaultdict(list)
    native = {(r["study"], r["sample"]): i for i, r in enumerate(columns) if r["layer"] == "native"}
    for r in read("model-level-assay-endpoints"):
        key = (r["study"], r["drug"], r["arm"], r["rna_condition"])
        by_key[key].append(r)
    classes = {r["group_id"]: CLASSES[r["pharmacological_class"]]
               for r in read("compound-identity-and-group-eligibility")}
    groups = []
    for r in read("native-study-drug-association-groups"):
        study = r["study"]
        key = (study, r["drug"], r["arm"], r["rna_condition"])
        rows = by_key[key]
        assert len(rows) == int(r["models"]) and len({v["donor"] for v in rows}) == int(r["donors"])
        lines = []
        for v in rows:
            ids = [native[study, s] for s in v["rna_ids"].split(";")]
            assert all(columns[i]["model"] == v["model"] for i in ids) and v["donor"]
            lines.append((v["donor"], v["model"], ids, float(v["negative_median_endpoint"]), v["source_rows"]))
        group = dict(id=r["group_id"], study=study, drug=r["drug"], cancer=CANCER[study],
                     drug_class=classes[r["group_id"]], material=MATERIAL[r["material"]], hours=r["hours"],
                     endpoint={"AUC": "−AUC", "归一化AUC": "−Normalized AUC"}[r["endpoint"]],
                     arm=r["arm"], source_lines=len(lines), source_donors=int(r["donors"]))
        groups.append((group, lines))
    # A frozen E2F value belongs to one line and its exact matched RNA aliquots.
    bench = load_json(ROOT / "ODRP_New_Site/web/transfer-benchmark-data.json")
    assay_lines = {g["id"]: {model: tuple(ids) for _, model, ids, _, _ in lines}
                   for g, lines in groups}
    references = {}
    for item in bench["groups"]:
        for model, _, _, value in item["stocks"]:
            key = (item["study"], model, assay_lines[item["id"]][model])
            if references.setdefault(key, value) != value:
                raise RuntimeError("Conflicting E2F values for one matched RNA input.")
    return dict(manifest=manifest, symbols=symbols, index=exact, folded=folded, ranks=ranks, columns=columns,
                references=references,
                backgrounds=np.array([r["background"] for r in columns], dtype=float),
                detection=np.array([r["detection_rank"] for r in columns]), groups=groups)


@lru_cache(maxsize=1)
def options():
    db = state()
    with ZipFile(ROOT / "scDrugAct/sens_resi_druginfo.zip") as z:
        arms = []
        for side in ("Sensitivity", "Resistance"):
            with z.open(f"sens_resi_druginfo/{side} gene.csv") as f:
                arm = {r["Paclitaxel"].strip() for r in csv.DictReader(io.TextIOWrapper(f, encoding="utf-8-sig"))}
                arms.append(sorted(arm - {""}))
    examples = [
        dict(label="Paclitaxel signature", up=arms[0], down=arms[1]),
        dict(label="EMT markers", up="VIM ZEB1 ZEB2 SNAI1 SNAI2 TWIST1 FN1 CDH2".split(),
             down="EPCAM CDH1 KRT8 KRT18 KRT19".split()),
        dict(label="ABC transporters", up="ABCB1 ABCC1 ABCC2 ABCC3 ABCG2 ABCC4".split(), down=[]),
    ]
    return dict(examples=examples, classes=sorted({g["drug_class"] for g, _ in db["groups"]}),
                cancers=sorted(set(CANCER.values())), release=db["manifest"]["release"],
                p2=db["manifest"]["p2"], catalogue=db["manifest"]["catalogue"], groups=len(db["groups"]))


def parse_arm(value, name, optional=False):
    if isinstance(value, str):
        if len(value) > 8000:
            raise BadRequest(f"{name} gene list exceeds the input limit.")
        value = re.split(r"[\s,;]+", value.strip()) if value.strip() else []
    if not isinstance(value, list) or len(value) > 200:
        raise BadRequest(f"Enter up to 200 gene symbols in the {name} arm.")
    result = {}
    for gene in value:
        if not isinstance(gene, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]{0,39}", gene):
            raise BadRequest(f"Use gene symbols separated by spaces, commas or newlines in the {name} arm.")
        result.setdefault(gene.upper(), gene)
    if (result or not optional) and len(result) < 5:
        raise BadRequest(f"The {name} arm needs at least five distinct genes.")
    return tuple(sorted(result.values(), key=str.upper))


def score_arm(genes, db):
    indices, missing = [], []
    for s in genes:
        i = db["index"].get(s, db["folded"].get(s.upper()))
        if i is None:
            missing.append(s)
        else:
            indices.append(i)
    n = db["backgrounds"]
    subset = db["ranks"][indices]
    mapped = np.count_nonzero(subset, axis=0)
    detected = np.count_nonzero(subset >= db["detection"], axis=0)
    m = mapped.astype(float)
    good = (m >= 5) & (detected > 0) & (n > m)
    scores = np.full(len(n), np.nan)
    scores[good] = ((2 * subset.sum(axis=0)[good] - m[good] * (m[good] + 1))
                    / (2 * m[good] * (n[good] - m[good])))
    return scores, mapped, detected, missing


def rho_rows(x, y):
    a, b = rankdata(x, axis=-1), rankdata(y, axis=-1)
    a -= a.mean(axis=-1, keepdims=True)
    b -= b.mean(axis=-1, keepdims=True)
    denom = np.sqrt((a * a).sum(axis=-1) * (b * b).sum(axis=-1))
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.clip((a * b).sum(axis=-1) / denom, -1, 1)


def interval(values):
    good = values[np.isfinite(values)]
    return np.quantile(good, [0.025, 0.975]).tolist() if len(good) > 1 else [None, None]


@lru_cache(maxsize=40)
def resamples(size):
    return np.random.default_rng(20361203 + size).integers(size, size=(BOOTSTRAPS, size))


def statistics(points):
    empty = dict(rho=None, cindex=None, rho_ci=[None, None], cindex_ci=[None, None], pairs=0)
    if len(points) < 3:
        return empty, "Fewer than three complete donors"
    x, y = np.array([(p["score"], p["response"]) for p in points]).T
    if np.ptp(x) == 0 or np.ptp(y) == 0:
        return empty, "Constant score or response"
    i, j = np.triu_indices(len(x), 1)
    keep = y[i] != y[j]
    i, j = i[keep], j[keep]
    credit = (1 + np.sign(x[i] - x[j]) * np.sign(y[i] - y[j])) / 2
    drawn = resamples(len(x))
    boot_rho = rho_rows(x[drawn], y[drawn])
    # Counts weight donor pairs in resamples; repeated copies of one donor have tied outcomes.
    freq = np.zeros((BOOTSTRAPS, len(x)), dtype=np.int16)
    np.add.at(freq, (np.arange(BOOTSTRAPS)[:, None], drawn), 1)
    weights = freq[:, i] * freq[:, j]
    den = weights.sum(axis=1)
    weighted = np.einsum("ij,j->i", weights, credit)
    boot_c = np.divide(weighted, den, out=np.full(BOOTSTRAPS, np.nan), where=den > 0)
    return dict(rho=float(rho_rows(x, y)), cindex=float(credit.mean()), pairs=len(i),
                rho_ci=interval(boot_rho), cindex_ci=interval(boot_c)), "Estimated"


def evaluate_group(group, lines, scores, coverage, references):
    donors = defaultdict(list)
    donor_e2f = defaultdict(list)
    assay_ids = set()
    for donor, model, ids, response, rows in lines:
        assay_ids.update(ids)
        valid = [i for i in ids if np.isfinite(scores[i])]
        if valid:
            score = scores[valid[0]] if len(valid) == 1 else np.median(scores[valid])
            donors[donor].append((model, float(score), response, rows))
            donor_e2f[donor].append(references.get((group["study"], model, tuple(valid))))
    points = []
    for donor, group_rows in donors.items():
        models, raw_scores, outcomes, sources = zip(*group_rows)
        score, response = ((raw_scores[0], outcomes[0]) if len(models) == 1 else
                           (float(np.median(raw_scores)), float(np.median(outcomes))))
        points.append(dict(donor=donor, score=score, response=response, models=" | ".join(models),
                           source_rows=" | ".join(sources)))
    measured_lines = sum(map(len, donors.values()))
    if measured_lines < 8:
        stats, reason = statistics([])
        reason = "Fewer than eight scoreable lines"
    else:
        stats, reason = statistics(points)
    ref = dict(e2f_rho=None, e2f_cindex=None)
    if stats["rho"] is not None and all(v is not None for vals in donor_e2f.values() for v in vals):
        x = np.array([np.median(donor_e2f[p["donor"]]) for p in points])
        y = np.array([p["response"] for p in points])
        if np.ptp(x) > 0:
            i, j = np.triu_indices(len(x), 1)
            take = y[i] != y[j]
            credit = .5 * (1 + np.sign(x[i]-x[j]) * np.sign(y[i]-y[j]))
            ref = dict(e2f_rho=float(rho_rows(x,y)), e2f_cindex=float(credit[take].mean()))
    return dict(**group, **stats, **ref, status=reason, coverage=float(coverage[list(assay_ids)].min()),
                lines=measured_lines, donors=len(points), points=points)


@lru_cache(maxsize=4)
def evaluate(up, down, cancer, drug_class):
    db = state()
    pos, mapped_up, detected_up, unknown_up = score_arm(up, db)
    coverage = mapped_up.astype(float) / len(up)
    mapped_down = np.zeros_like(mapped_up)
    detected_down = np.zeros_like(mapped_up)
    unknown_down = []
    if down:
        neg, mapped_down, detected_down, unknown_down = score_arm(down, db)
        pos = pos - neg
        coverage = np.minimum(coverage, mapped_down.astype(float) / len(down))
    groups = [evaluate_group(g, lines, pos, coverage, db["references"]) for g, lines in db["groups"]
              if (not cancer or g["cancer"] == cancer) and (not drug_class or g["drug_class"] == drug_class)]
    samples = [dict(study=r["study"], sample=r["sample"], model=r["model"],
                    score=float(pos[i]) if np.isfinite(pos[i]) else None,
                    background=r["background"], up_mapped=int(mapped_up[i]), up_detected=int(detected_up[i]),
                    down_mapped=int(mapped_down[i]), down_detected=int(detected_down[i]))
               for i, r in enumerate(db["columns"]) if r["layer"] == "catalogue"]
    return dict(groups=groups, samples=samples, up=up, down=down, unknown_up=unknown_up, unknown_down=unknown_down,
                catalogue_scored=int(sum(s["score"] is not None for s in samples)),
                groups_estimated=sum(g["rho"] is not None for g in groups), resamples=BOOTSTRAPS,
                release=db["manifest"]["release"], result_release=db["manifest"]["p2"])


def route(path, query):
    if path == "/api/research/scorer/options":
        return options()
    if path != "/api/research/scorer/evaluate":
        return None
    up = parse_arm(query.get("up", ""), "positive")
    down = parse_arm(query.get("down", ""), "negative", optional=True)
    if {s.upper() for s in up} & {s.upper() for s in down}:
        raise BadRequest("A gene cannot occur in both directions. Remove overlapping symbols.")
    cancer, drug_class = query.get("cancer", ""), query.get("drug_class", "")
    if cancer and cancer not in options()["cancers"] or drug_class and drug_class not in options()["classes"]:
        raise BadRequest("Select a listed cancer type or drug class.")
    return evaluate(up, down, cancer, drug_class)
