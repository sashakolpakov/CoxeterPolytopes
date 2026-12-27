"""Find compact nine-dimensional incidence targets among generic transportation polytopes."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import json
from math import gcd
from pathlib import Path

import numpy as np
from solve_compact_distance_lp import ROOT, inherited_lock


def partitions(total):
    return [r for r in combinations_with_replacement(range(1,total-2),4) if sum(r)==total]


def main():
    inherited_lock()
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--out",required=True,type=Path)
    ap.add_argument("--rows",default=23,type=int)
    ap.add_argument("--cols",default=29,type=int)
    a=ap.parse_args()
    out=(ROOT/a.out).resolve()
    if not __debug__ or out.exists() or not out.is_relative_to(ROOT/"results") or gcd(a.rows,a.cols)!=1:
        raise ValueError("Use a fresh output and coprime sums for genericity")
    ids = {i:tuple(j for j in range(4) if i>>j&1) for i in range(1,16)}
    rect = {(i,j):sum(1<<(4*h+k) for h in ids[i] for k in ids[j]) for i in ids for j in ids}
    rows,cols = partitions(a.rows),partitions(a.cols)
    sums = {v:{i:sum(v[j] for j in ids[i]) for i in ids} for v in rows+cols}
    vmasks = np.array([sum(1<<j for j in v) for v in combinations(range(16),9)],dtype=np.int64)
    counts = Counter()
    types = {}
    for r in rows:
        for c in cols:
            if a.cols*r[-1]+a.rows*c[-1] >= a.rows*a.cols:
                counts["fewer_than_16_facets"] += 1
                continue
            rv,cv=sums[r],sums[c]
            missing=[]
            large=False
            for i in ids:
                for j in ids:
                    excess=rv[i]*a.cols+cv[j]*a.rows-a.rows*a.cols
                    if excess<=0:
                        continue
                    if len(ids[i])>1 and excess>min(r[k] for k in ids[i])*a.cols:
                        continue
                    if len(ids[j])>1 and excess>min(c[k] for k in ids[j])*a.rows:
                        continue
                    mask=rect[i,j]
                    if mask.bit_count()>5:
                        large=True
                        break
                    missing.append(mask)
                if large:
                    break
            if large:
                counts["large_minimal_nonface"] += 1
                continue
            if not any(s.bit_count()==2 for s in missing):
                counts["every_facet_pair_meets"] += 1
                continue
            key=tuple(sorted(missing))
            if key not in types:
                good=np.ones(len(vmasks),dtype=bool)
                for s in missing:
                    good &= vmasks&s != s
                disjoint=[list(j for j in range(16) if s>>j&1) for s in missing if s.bit_count()==2]
                types[key]=dict(rows=r,columns=c,vertex_count=int(np.count_nonzero(good)),
                                minimal_nonfaces=key,disjoint_facet_pairs=disjoint,samples=0)
            types[key]["samples"]+=1
            counts["surviving_margin_pairs"]+=1
    ordered=sorted(types.values(),key=lambda x:(-x["vertex_count"],x["rows"],x["columns"]))
    result=dict(row_sum=a.rows,column_sum=a.cols,row_partitions=len(rows),column_partitions=len(cols),
                counts=dict(counts),surviving_labeled_complexes=len(types),
                vertex_counts=dict(Counter(x["vertex_count"] for x in ordered)),types=ordered,
                source_sha256=sha256(Path(__file__).read_bytes()).hexdigest())
    out.write_text(json.dumps(result,indent=2)+"\n")
    print("Margin pairs",len(rows)*len(cols),"surviving types",len(ordered),
          "max vertices",ordered[0]["vertex_count"] if ordered else 0,flush=True)


if __name__=="__main__":
    main()
