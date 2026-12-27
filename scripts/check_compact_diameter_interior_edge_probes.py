"""Price Hodge-index and containment inequalities at interior points of actual edges."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from math import isqrt
from pathlib import Path
import sys

from flint import fmpq, fmpq_mat

from solve_compact_distance_lp import ROOT, inherited_lock


PARENT = ROOT / "results/compact_distance_20261223/n9/facetcountlinks1sdp"


def rational(x):
    return fmpq(x.numerator, x.denominator)


def sqrt_upper(x, scale=10**7):
    floor = isqrt((x.numerator*scale**2)//x.denominator)
    return Q(floor if floor**2*x.denominator == x.numerator*scale**2 else floor+1, scale)


def build_forms(types, Cs):
    n = len(Cs[0])
    fs = [[2+i for i in range(n)], [2+n+i for i in range(n)]]
    z = [[2+2*n+i*n+j for j in range(n)] for i in range(n)]
    forms = {}
    def add(key, terms):
        row = {}
        for i,c in terms:
            row[i] = row.get(i,0) + c
        row = {i:c for i,c in row.items() if c}
        forms[key] = row
    add("mass", [(0,1)])
    add("r", [(1,1)])
    probes = []
    for side, (frame,C,field) in enumerate(zip(types, Cs, fs)):
        for i in range(n):
            add(f"h{side}_{i}", [(field[i],1)])
            add(f"wall_height_cap{side}_{i}", [(0,sqrt_upper(1/C[i][i])), (field[i],-1)])
        # Positive cone triangle inequality and sqrt(1-r^2) >= 1-r/11.
        add(f"orthant_sphere{side}", [(0,-1),(1,Q(1,11))]+
            [(field[i], sqrt_upper(C[i][i])) for i in range(n)])
        # In D9 the first two edges have tanh(length) >= 1/sqrt(2)
        # and >= 8/sqrt(79), respectively (first-opening bounds).
        side_probes = [(Q(1),[Q(0)]*n)]
        if frame=="D9":
            for i,t,lo2 in [(0,Q(2928,10000),Q(1,2)),(1,Q(313,1000),Q(64,79))]:
                d = C[i][i]
                c = (1+d*t*t)/(1-d*t*t)
                s = 2*t/(1-d*t*t)
                assert c>1 and c*c-d*s*s==1 and d*s*s <= lo2*c*c
                side_probes.append((c,[s*x for x in C[i]]))
                add(f"max_distance{side}_{i}", [(field[j],s*C[i][j]) for j in range(n)] + [(0,1-c)])
            # The pure first opposite wall contains the other endpoint
            # in its inward halfspace. Hence (C f)_0 <= sqrt(79)/8.
            upper = sqrt_upper(Q(79,64))
            assert C[0][0]==2
            add(f"pure_opposite_height{side}", [(0,upper)] +
                [(field[j],-C[0][j]) for j in range(n)])
            # For an old remote wall, either it is the pure opposite
            # (contact -r), or the two outward normals pair nonpositively.
            # The resulting inequality remains valid with these upper bounds.
            for j in range(n):
                cross = [z[k][j] if side==0 else z[j][k] for k in range(n)]
                add(f"pure_opposite_contact{side}_{j}",
                    [(fs[1-side][j],upper),(1,Q(1))]+[(cross[k],-C[0][k]) for k in range(n)])
        probes.append(side_probes)
    for i in range(n):
        for j in range(n):
            add(f"wall_contact_{i}_{j}", [(z[i][j],1),(1,1)])
    for side in range(2):
        for k,(c,x) in enumerate(probes[side][1:],1):
            for j in range(n):
                cross = [z[i][j] if side==0 else z[j][i] for i in range(n)]
                add(f"interior_wall_height{side}_{k}_{j}",
                    [(fs[1-side][j],c)]+[(cross[i],-x[i]) for i in range(n)])
    for i,(c,x) in enumerate(probes[0]):
        for j,(b,y) in enumerate(probes[1]):
            if not i or not j:
                continue
            K = [(0,c*b)] + [(fs[0][k],-b*x[k]) for k in range(n)] + [(fs[1][k],-c*y[k]) for k in range(n)]
            K += [(z[k][l],x[k]*y[l]) for k in range(n) for l in range(n)]
            add(f"distance_lower_{i}_{j}", K + [(1,-1)])
            add(f"distance_upper_{i}_{j}", [(k,-v) for k,v in K]+[(0,1)])
    return forms, fs


def price(matrix, types, Cs):
    forms, fs = build_forms(types,Cs)
    labels = list(forms)
    N = matrix.nrows()
    rows = fmpq_mat([[rational(Q(forms[label].get(i,0))) for i in range(N)] for label in labels])
    weighted = rows*matrix
    paired = weighted*rows.transpose()
    negatives = []
    for i,label in enumerate(labels):
        for j in range(i+1):
            x = paired[i,j]
            if x<0:
                negatives.append((x,label,labels[j]))
    norms = []
    for side in range(2):
        c = fmpq_mat([[rational(v) for v in row] for row in Cs[side]])
        W = fmpq_mat([[weighted[j,k] for k in fs[side]] for j in range(len(labels))])
        WC = W*c
        for j,label in enumerate(labels):
            gap = weighted[j,0]**2-weighted[j,1]**2-sum(WC[j,k]*W[j,k] for k in range(W.ncols()))
            if gap<0:
                norms.append((gap,side,label))
    def record(entry):
        return [str(entry[0]),*entry[1:]]
    return dict(affine_factors=len(labels),product_rows=len(labels)*(len(labels)+1)//2,
                lorentz_rows=2*len(labels),product_violations=len(negatives),lorentz_violations=len(norms),
                worst_products=[record(t) for t in sorted(negatives)[:5]],
                worst_lorentz=[record(t) for t in sorted(norms)[:5]])


def main():
    inherited_lock()
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    out=(ROOT/parser.parse_args().out).resolve()
    if not __debug__ or out.exists() or not out.is_relative_to(ROOT/"results"):
        raise ValueError("Use a fresh result path with assertions enabled")
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic, compact_diameter_pair as pair, compact_nine_traces as traces
    point_path=PARENT/"primal1/original_point.exact.json"
    receipt_path=PARENT/"primal1/result.json"
    receipt=json.loads(receipt_path.read_bytes())
    point={k:Q(v) for k,v in json.loads(point_path.read_bytes()).items()}
    assert conic.digest_bytes(conic.canonical(point))==receipt["point_sha256"]
    Cs=traces.trace_forms()[2]
    result={}
    for s,t in combinations_with_replacement(pair.TYPES,2):
        tag=s.replace(":","_")+"_"+t.replace(":","_")
        coord=pair.cell("diameter_"+tag,pair.metric(s),Cs[s],pair.metric(t),Cs[t],s==t,(s,t))["coord"]
        matrix=fmpq_mat([[rational(point[coord(i,j)]) for j in range(101)] for i in range(101)])
        result[tag]=price(matrix,(s,t),(Cs[s],Cs[t]))
    sources=[point_path,receipt_path,Path(__file__).resolve(),ROOT/"research/global_formulation/compact_d9_opening_rows.md"]
    data=dict(status="EXACT_INTERIOR_EDGE_PROBE_PRICING",cells=result,
              cuts_saved_point=any(r["product_violations"] or r["lorentz_violations"] for r in result.values()),
              point_sha256=receipt["point_sha256"],source_sha256={p.relative_to(ROOT).as_posix():sha256(p.read_bytes()).hexdigest() for p in sources})
    out.write_text(json.dumps(data,indent=2)+"\n")
    print(data["cuts_saved_point"],{k:(v["product_violations"],v["lorentz_violations"]) for k,v in result.items()})


if __name__=="__main__":
    main()
