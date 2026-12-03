"""Pairwise cross-study agreement for adjudicated identical source structures."""
import csv
import gzip
import hashlib
import itertools
import json
import re
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

from verify_native import NEW, OUT, conn, gene_groups, id_map, symbol_dictionary

EVIDENCE = OUT.parent/"01_药理分类/source_drug_evidence.csv"
THRESHOLD = .05
EPSILON = 1e-12
STATS = ["rho_sensitivity","p","q_BH"]


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for buf in iter(lambda:f.read(1024*1024), b""):
            h.update(buf)
    return h.hexdigest()


def read(path):
    return pd.read_csv(path, keep_default_na=False, dtype=str)


def features_for_pairs(groups):
    selected = set(groups.group_id)
    dictionary = symbol_dictionary()
    db = conn(next(NEW.glob("31*/03*/*.sqlite")))
    data = {}
    mapping_log = []
    for study in groups.study.unique():
        mapping = id_map(db, study, dictionary)
        count = Counter(mapping.values())
        # Removes every duplicated source feature for a given Entrez, even when
        # only one feature in the group varied. A group never selects its best hit.
        unique = {source:entrez for source,entrez in mapping.items() if count[entrez] == 1}
        for gid,g in gene_groups(OUT/(study.replace(" ","_")+"-genes.csv.gz")):
            if gid not in selected:
                continue
            ids = g.feature.map(unique)
            matrix = g.loc[ids.notna(), STATS].copy()
            matrix.index = ids[ids.notna()].to_numpy()
            assert matrix.index.is_unique
            data[(gid,"gene")] = matrix
            mapping_log.append(dict(group_id=gid,study=study,tested_source_features=len(g),
                retained_unique_entrez=len(matrix),unmapped=int((~g.feature.isin(mapping)).sum()),
                ambiguous_duplicate_entrez=int((g.feature.isin(mapping)&ids.isna()).sum())))
    path = pd.read_csv(OUT/"hallmark-associations.csv")
    for gid,g in path[path.group_id.isin(selected)].groupby("group_id"):
        data[(gid,"hallmark")] = g.set_index("feature",verify_integrity=True)[STATS]
    return data, mapping_log


def main():
    groups = read(OUT/"groups.csv")
    identities = read(EVIDENCE)
    assert not identities.duplicated(["研究","来源内药名或方案"]).any()
    ids = identities.set_index(["研究","来源内药名或方案"])
    rows = []
    for g in groups.itertuples():
        assert (g.study,g.drug) in ids.index, (g.study,g.drug)
        ident = ids.loc[(g.study,g.drug)]
        key = ident["可跨研究合并键"]
        if key:
            assert re.fullmatch(r"PubChem:\d+",key,re.IGNORECASE), key
            assert key.partition(":")[-1] == str(ident["精确PubChemCID"]), (key,ident)
        rows.append(dict(group_id=g.group_id,study=g.study,drug=g.drug,
                         validated_identity=key,identity_decision=ident["身份结论"],
                         pharmacological_class=ident["药理类别"]))
    audit = pd.DataFrame(rows)
    valid = groups.merge(audit.drop(columns=["study","drug"]),on="group_id",validate="one_to_one")
    validated = valid[valid.validated_identity.ne("")]
    pairs = []
    for identity,g in validated.groupby("validated_identity"):
        for a,b in itertools.combinations(g.sort_values(["study","group_id"]).to_dict("records"),2):
            if a["study"] != b["study"]:
                pairs.append((identity,a,b))
    used = {g["group_id"] for _,a,b in pairs for g in [a,b]}
    audit["cross_study_pair_available"] = audit.group_id.isin(used).astype(int)
    audit.to_csv(OUT/"cross-study-group-eligibility.csv",index=False,encoding="utf-8-sig")
    data, log = features_for_pairs(groups[groups.group_id.isin(used)])
    pd.DataFrame(log).to_csv(OUT/"cross-study-entrez-mapping.csv",index=False,encoding="utf-8-sig")
    output = []
    paired_fdr = []
    all_path = OUT/"cross-study-effects.csv.gz"
    fields = ["pair_id","validated_identity","group_a","group_b","family","feature_id",
              "rho_a","p_a","q_a","rho_b","p_b","q_b","direction",
              "both_q05","concordant_both_q05"]
    with gzip.GzipFile(filename=str(all_path), mode="wb", compresslevel=4, mtime=0) as binary:
        import io
        with io.TextIOWrapper(binary,encoding="utf-8",newline="") as f:
            csv.writer(f).writerow(fields)
            for i,(identity,a,b) in enumerate(pairs,1):
                pair_id = f"P{i:03d}"
                hdr = dict(pair_id=pair_id,validated_identity=identity)
                for side,g in [("a",a),("b",b)]:
                    for key in ["group_id","study","drug","arm","material","endpoint","hours","dose_scope",
                                "rna_condition","models","donors","timing","pharmacological_class"]:
                        hdr[f"{key}_{side}"] = g[key]
                hdr["same_material"] = int(a["material"] == b["material"])
                hdr["same_endpoint_label"] = int(a["endpoint"] == b["endpoint"])
                hdr["same_duration"] = int(a["hours"] == b["hours"])
                hdr["same_reported_dose_scope"] = int(a["dose_scope"] == b["dose_scope"])
                for family in ["gene","hallmark"]:
                    aa,bb = data[(a["group_id"],family)],data[(b["group_id"],family)]
                    join = aa.join(bb,how="inner",lsuffix="_a",rsuffix="_b").rename(
                        columns={"rho_sensitivity_a":"rho_a","q_BH_a":"q_a","rho_sensitivity_b":"rho_b","q_BH_b":"q_b"})
                    # Near-zero correlations are treated as directionally indeterminate.
                    sign_a = np.where(join.rho_a.abs()<=EPSILON,0,np.sign(join.rho_a))
                    sign_b = np.where(join.rho_b.abs()<=EPSILON,0,np.sign(join.rho_b))
                    product = sign_a*sign_b
                    both = (join.q_a<THRESHOLD) & (join.q_b<THRESHOLD)
                    one = (join.q_a<THRESHOLD) | (join.q_b<THRESHOLD)
                    agree = product>0
                    opposite = product<0
                    row = dict(**hdr,family=family,common_features=len(join),nonzero_both=int((product!=0).sum()),
                        same_direction=int(agree.sum()),opposite_direction=int(opposite.sum()),
                        indeterminate_direction=int((product==0).sum()),either_q05=int(one.sum()),
                        both_q05=int(both.sum()),concordant_both_q05=int((agree&both).sum()),
                        opposite_both_q05=int((opposite&both).sum()),
                        concordant_both_q10=int((agree&(join.q_a<.1)&(join.q_b<.1)).sum()))
                    output.append(row)
                    join = join.assign(pair_id=pair_id,validated_identity=identity,group_a=a["group_id"],
                        group_b=b["group_id"],family=family,feature_id=join.index,
                        direction=np.select([agree,opposite],["same","opposite"],default="indeterminate"),
                        both_q05=both.astype(int),concordant_both_q05=(agree&both).astype(int))
                    join[fields].to_csv(f,index=False,header=False,float_format="%.10g")
                    paired_fdr.extend(join.loc[both,fields].to_dict("records"))
    out = pd.DataFrame(output)
    assert len(out) == 2*len(pairs) and len(pairs)>0
    out.to_csv(OUT/"cross-study.csv",index=False,encoding="utf-8-sig")
    pd.DataFrame(paired_fdr,columns=fields).to_csv(OUT/"cross-study-both-q05.csv",index=False,encoding="utf-8-sig")
    by_class = []
    for (family,same),part in out.groupby(["family","same_material"]):
        by_class.append(dict(family=family,same_material=int(same),pairs=len(part),
            **{c:int(part[c].sum()) for c in ["common_features","nonzero_both","same_direction","both_q05",
            "concordant_both_q05","opposite_both_q05","concordant_both_q10"]}))
    totals = {fam:{c:int(part[c].sum()) for c in ["common_features","nonzero_both","same_direction",
        "either_q05","both_q05","concordant_both_q05","opposite_both_q05","concordant_both_q10"]}
              for fam,part in out.groupby("family")}
    result = dict(verified_pairwise_groups=len(pairs),distinct_compounds=len({p[0] for p in pairs}),
        groups_with_identity=len(validated),total_groups=len(groups),groups_with_cross_study_match=len(used),
        same_material_pairs=sum(a["material"]==b["material"] for _,a,b in pairs),
        same_duration_pairs=sum(a["hours"]==b["hours"] for _,a,b in pairs),
        groups_with_all_protocol_labels_equal=sum(all(a[k]==b[k] for k in
            ("hours","material","dose_scope","endpoint")) for _,a,b in pairs),
        same_reported_dose_scope_pairs=sum(a["dose_scope"]==b["dose_scope"] for _,a,b in pairs),
        same_endpoint_label_pairs=sum(a["endpoint"]==b["endpoint"] for _,a,b in pairs),
        study_pairs=out.drop_duplicates("pair_id").groupby(["study_a","study_b"]).size().rename("pairs").reset_index().to_dict("records"),
        class_counts=by_class,comparison_counts=totals,identity_source=str(EVIDENCE.relative_to(OUT.parents[2])),
        identity_source_sha256=sha(EVIDENCE),effect_table_sha256=sha(all_path),
        q_threshold=THRESHOLD,direction_zero_tolerance=EPSILON,
        interpretation="同药结构以逐来源审查表的精确CID为准。每一检验保留原研究内的敏感方向、材料、终点、剂量与时长。两侧q源于各自研究药物组×基因或Hallmark家族。计数单位为药物组对×可对齐特征，同一药物和特征可在多个组对中重复出现，同一研究也可贡献多个组对。协议不齐时仅报告并列效应和方向，回顾性比较不支持药前预测。")
    write_summary(result)
    print(json.dumps(result,ensure_ascii=False),flush=True)


def write_summary(result):
    totals = result["comparison_counts"]
    pair_count = result["verified_pairwise_groups"]
    result["paragraph"] = (
        f"按逐来源核准的同一化合物结构，{result['distinct_compounds']} 种药物在至少两个研究中有可估计的组，"
        f"形成 {pair_count} 个跨研究组对。其中 {result['same_material_pairs']} 对材料类型相同，"
        f"{pair_count-result['same_duration_pairs']} 对的暴露时长有差异。材料、时长、剂量范围记录与终点标签"
        f"四项均相同的组对共 {result['groups_with_all_protocol_labels_equal']} 个。"
        "仅比较两侧均唯一映射到同一 Entrez ID 的基因及同名 Hallmark。"
        f"共有 {totals['gene']['common_features']:,} 个组对–基因和 {totals['hallmark']['common_features']:,} 个组对–Hallmark 比较，"
        f"其中至少一侧研究内 BH q<0.05 的分别为 {totals['gene']['either_q05']} 和 {totals['hallmark']['either_q05']} 个。"
        f"两侧均达该阈值且相关方向一致的基因和 Hallmark 比较分别为 "
        f"{totals['gene']['concordant_both_q05']} 和 {totals['hallmark']['concordant_both_q05']} 个。"
        "所有效应按研究并列报告。表达取样时序未获确认，以上结果限于回顾性药敏关联。")
    tmp = OUT/"cross-study-summary.json.tmp"
    tmp.write_text(json.dumps(result,indent=2,ensure_ascii=False),encoding="utf-8")
    tmp.replace(OUT/"cross-study-summary.json")


if __name__ == "__main__":
    main()
