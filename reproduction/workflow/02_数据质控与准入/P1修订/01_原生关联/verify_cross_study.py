"""Verify pair eligibility, original q-values and all cross-study direction tallies."""
import itertools
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

from verify_native import OUT, NEW, gene_groups, id_map, conn, symbol_dictionary


def main():
    report = json.loads((OUT/"cross-study-summary.json").read_text(encoding="utf-8"))
    table = pd.read_csv(OUT/"cross-study.csv",keep_default_na=False)
    groups = pd.read_csv(OUT/"groups.csv",keep_default_na=False).set_index("group_id")
    identities = pd.read_csv(OUT.parent/"01_药理分类/source_drug_evidence.csv",
        dtype=str,keep_default_na=False).set_index(["研究","来源内药名或方案"])
    expected = set()
    for a,b in itertools.combinations(groups.itertuples(),2):
        compound = identities.loc[(a.study,a.drug),"可跨研究合并键"]
        other = identities.loc[(b.study,b.drug),"可跨研究合并键"]
        if compound and compound==other and a.study!=b.study:
            expected.add((compound,*sorted([a.Index,b.Index])))
    actual = { (r.validated_identity,*sorted([r.group_id_a,r.group_id_b]))
               for r in table.itertuples() }
    assert expected==actual and len(expected)*2==len(table)
    for r in table.itertuples():
        for side in ("a","b"):
            g = groups.loc[getattr(r,"group_id_"+side)]
            for name in ("study","drug","arm","material","endpoint","hours","dose_scope","models","donors"):
                assert getattr(r,name+"_"+side) == g[name]
    counts = defaultdict(Counter)
    values = defaultdict(list)
    sparse_checks = {}
    seen = defaultdict(set)
    bh_hits = set()
    for chunk in pd.read_csv(OUT/"cross-study-effects.csv.gz",dtype={"feature_id":str},chunksize=45000):
        for (pair,fam),g in chunk.groupby(["pair_id","family"]):
            key = (pair,fam)
            ids = set(g.feature_id)
            assert len(ids)==len(g) and not seen[key].intersection(ids)
            seen[key].update(ids)
            rho_a,rho_b = g.rho_a.to_numpy(),g.rho_b.to_numpy()
            nz = (np.abs(rho_a)>1e-12) & (np.abs(rho_b)>1e-12)
            direction = np.where(~nz,"indeterminate",np.where((rho_a>0)==(rho_b>0),"same","opposite"))
            agree = direction=="same"
            opp = direction=="opposite"
            both = (g.q_a<.05) & (g.q_b<.05)
            assert np.array_equal(direction,g.direction) and np.array_equal(both,g.both_q05)
            assert np.array_equal(agree&both,g.concordant_both_q05)
            bh_hits.update((row.pair_id,row.family,str(row.feature_id)) for row in g[both].itertuples())
            counts[key].update(dict(common_features=len(g),nonzero_both=int(nz.sum()),same_direction=int(agree.sum()),
                opposite_direction=int(opp.sum()),indeterminate_direction=int((~nz).sum()),
                either_q05=int(((g.q_a<.05)|(g.q_b<.05)).sum()),both_q05=int(both.sum()),
                concordant_both_q05=int((agree&both).sum()),opposite_both_q05=int((opp&both).sum()),
                concordant_both_q10=int((agree&(g.q_a<.1)&(g.q_b<.1)).sum())))
            # Include every cross-study FDR hit, the first/last feature in
            # every chunk, and all Hallmarks. These are compared to both source files.
            selected = g if fam=="hallmark" else g.loc[g.index[g.index.isin(g[both].index)|
                (g.index==g.index[0])|(g.index==g.index[-1])]]
            for row in selected.itertuples():
                for side in ("a","b"):
                    gid = getattr(row,"group_"+side)
                    refkey = (gid,fam,str(row.feature_id))
                    result = np.array([getattr(row,field+"_"+side) for field in ("rho","p","q")])
                    if refkey in sparse_checks:
                        assert np.array_equal(sparse_checks[refkey],result)
                    sparse_checks[refkey] = result
    for row in table.itertuples():
        counted = counts[(row.pair_id,row.family)]
        assert all(getattr(row,col)==num for col,num in counted.items())
    both_file = pd.read_csv(OUT/"cross-study-both-q05.csv",dtype={"feature_id":str})
    assert bh_hits == {(r.pair_id,r.family,r.feature_id) for r in both_file.itertuples()}
    for row in pd.read_csv(OUT/"hallmark-associations.csv").itertuples():
        k = (row.group_id,"hallmark",row.feature)
        if k in sparse_checks:
            expected_value = sparse_checks.pop(k)
            assert np.allclose(expected_value,[row.rho_sensitivity,row.p,row.q_BH],atol=1e-10,rtol=1e-9)
    n_genes = len(sparse_checks)
    dictio = symbol_dictionary()
    db = conn(next(NEW.glob("31*/03*/*.sqlite")))
    target_groups = {gid for gid,_,_ in sparse_checks}
    for study in groups.loc[sorted(target_groups)].study.unique():
        fields = id_map(db,study,dictio)
        duplicates = Counter(fields.values())
        unique_ids = {k:v for k,v in fields.items() if duplicates[v]==1}
        for gid,grp in gene_groups(OUT/(study.replace(" ","_")+"-genes.csv.gz")):
            if gid not in target_groups:
                continue
            for row in grp.itertuples():
                k = (gid,"gene",unique_ids.get(row.feature))
                if k in sparse_checks:
                    val = sparse_checks.pop(k)
                    assert np.allclose(val,[row.rho_sensitivity,row.p,row.q_BH],atol=1e-10,rtol=1e-9)
    assert not sparse_checks
    result = dict(status="pass",compound_verified_pairs=len(expected),pair_by_feature_rows=sum(
        c["common_features"] for c in counts.values()),summary_cells_recomputed=sum(len(c) for c in counts.values()),
        all_shared_fdr_hits_checked=len(bh_hits),source_gene_tuples_checked=n_genes,
        all_shared_hallmark_tuples_checked=True)
    (OUT/"cross-study-verification.json").write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding="utf-8")
    print(json.dumps(result),flush=True)


if __name__=="__main__":
    main()
