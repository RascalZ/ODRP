"""Audit named compounds for the frozen GDSC2 screen and the 147 PDO protocol groups."""
import csv
import gzip
import hashlib
import json
import re
import sys
import unicodedata
from collections import defaultdict
from pathlib import Path

import openpyxl
import pandas as pd

OUT = Path(__file__).resolve().parent
QC = OUT.parent
ROOT = QC.parent
P1 = QC / "P1修订"
SOURCE = P1/"02_机制与外推/来源"
IDENT = P1/"01_药理分类"
NATIVE = P1/"01_原生关联"
SCREEN = OUT/"GDSC2_训练读数.csv.gz"
CAT = OUT/"screened_compounds_rel_8.5.csv"


def extract():
    workbook = SOURCE/"gdsc2_screen.xlsx"
    expected = "f950a7027be265f8a7a74220a27fd18cbd368485349bd8c2048e88bb1cd07560"
    assert hashlib.sha256(workbook.read_bytes()).hexdigest() == expected
    wb = openpyxl.load_workbook(workbook,read_only=True,data_only=True)
    ws = wb.active
    ws.reset_dimensions()
    rows = iter(ws.values)
    head = next(rows)
    fields = ["DRUG_ID","DRUG_NAME","SANGER_MODEL_ID","LN_IC50"]
    ix = [head.index(k) for k in fields]
    tmp = SCREEN.with_suffix(".part")
    with gzip.open(tmp,"wt",newline="",encoding="utf8",compresslevel=2) as f:
        out = csv.writer(f)
        out.writerow(fields)
        out.writerows(tuple(r[i] for i in ix) for r in rows)
    wb.close()
    tmp.replace(SCREEN)


def norm(s):
    s = unicodedata.normalize("NFKC",s).strip().casefold()
    return re.sub(r'(?<=[a-z0-9])[- ]+(?=[a-z0-9])', '', s)


def candidates():
    if not SCREEN.exists():
        extract()
    # Verify CSV content independently of gzip header timestamps.
    with gzip.open(SCREEN,"rb") as f:
        assert hashlib.file_digest(f,"sha256").hexdigest()=="639d198116e3a757f7b534b7c7218eb664322fa4ee97aed1e15d0e4b5217c9ec"
    assert hashlib.sha256(CAT.read_bytes()).hexdigest()=="d3cbb8b595980b36bf92d54af1da1dd995d2e2ce624c7cc70aacf2a754dce782"
    screen = pd.read_csv(SCREEN)
    assert len(screen) == 242036
    cat = pd.read_csv(CAT,keep_default_na=False)
    cat = screen[["DRUG_ID","DRUG_NAME"]].drop_duplicates().merge(cat,on=["DRUG_ID","DRUG_NAME"],validate="one_to_one",how="left")
    assert cat.SCREENING_SITE.notna().all()
    group = pd.read_csv(NATIVE/"groups.csv",keep_default_na=False)
    ids = pd.read_csv(IDENT/"source_drug_evidence.csv",keep_default_na=False)
    group = group.merge(ids,left_on=["study","drug"],right_on=["研究","来源内药名或方案"],validate="one_to_one")
    assert len(group)==147
    lookup = defaultdict(set)
    for f in (IDENT/"database_records").glob("synonyms-*.json"):
        for rec in json.loads(f.read_text(encoding="utf-8-sig"))["InformationList"]["Information"]:
            for syn in rec.get("Synonym",[]):
                lookup[norm(syn)].add(str(rec["CID"]))
    for r in group.to_dict("records"):
        cid = r["精确PubChemCID"]
        if cid and r["可跨研究合并键"]:
            for name in [r["drug"],r["PubChem名称"]]:
                lookup[norm(name)].add(cid)
    eligible = set(group.loc[group["可跨研究合并键"].ne(""),"精确PubChemCID"])
    # Release 8.5 appends the sign. Author reagent Cayman 18585 is (-)-Nutlin-3a.
    # The unspecified Tiriac Nutlin-3 group has no eligible compound key.
    lookup[norm("Nutlin-3a (-)")].add("11433190")
    rows=[]
    for r in cat.itertuples():
        terms = [r.DRUG_NAME,*r.SYNONYMS.split(",")]
        hits = [(s.strip(),cid) for s in terms if s.strip() for cid in sorted(lookup[norm(s)] & eligible)]
        for cid in sorted({v for _,v in hits}):
            rows.append(dict(gdsc_id=r.DRUG_ID,gdsc_name=r.DRUG_NAME,cid=cid,
                             matched_alias=" | ".join(dict.fromkeys(s for s,v in hits if v==cid)),
                             project_drugs=" | ".join(group.loc[group["精确PubChemCID"].eq(cid),"drug"].str.strip().unique())))
    return group,pd.DataFrame(rows),screen


if __name__=="__main__":
    if "--refresh-screen" in sys.argv:
        extract()
    _,c,_=candidates()
    print(c.to_string(index=False))

