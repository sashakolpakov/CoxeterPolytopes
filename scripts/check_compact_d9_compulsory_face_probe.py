"""Price a compulsory interior point of the same D9 two-face in both diameter frames."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
import sys

from flint import fmpq_mat
from check_compact_diameter_interior_edge_probes import build_forms, rational
from solve_compact_distance_lp import ROOT, inherited_lock


BASE = ROOT / "results/compact_distance_20261223/n9/radialSphere1sdp"


def sparse(pairs):
    result = {}
    for k,c in pairs:
        result[k] = result.get(k, 0) + c
    return {k:c for k,c in result.items() if c}


def compulsory_points(C):
    # Start with the identity and the two previously certified one-edge points.
    probes = [(Q(1), [Q(0)]*9)]
    for i,t in [(0,Q(2928,10000)),(1,Q(313,1000))]:
        d = C[i][i]
        probes.append(((1+d*t*t)/(1-d*t*t),[2*t*c/(1-d*t*t) for c in C[i]]))
    a,b = Q(35,100),Q(28,100)
    d = 2*(a*a+b*b)
    # Klein coordinates x,y = 2 sqrt(2) (a,b)/(1+d).
    # The point fits in each compulsory polygon x<=t, x+y<=1/t, 0<=y<=x.
    assert 0 <= b <= a and d < 1
    assert 16*a*a <= (1+d)**2
    assert 8*(a+b)**2*Q(79,128) <= (1+d)**2
    assert C[0][0] == 2 and C[1][1] == 4
    coeff = [2*((a+b)*C[0][i]-2*b*int(i == 0))/(1-d) for i in range(9)]
    probes.append(((1+d)/(1-d),coeff))
    return probes


def main():
    inherited_lock()
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--point", type=Path, default=BASE/"sphereSupported1/original_point.exact.json")
    args = parser.parse_args()
    out = (ROOT / args.out).resolve()
    if not __debug__ or out.exists() or not out.is_relative_to(ROOT/"results"):
        raise ValueError("Use a fresh project result path with assertions enabled")
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic, compact_nine_traces as traces, compact_diameter_pair as pair

    C = traces.trace_forms()[2]["D9"]
    probes = compulsory_points(C)
    forms, fs = build_forms(("D9","D9"),(C,C))
    old = set(forms)
    z = [[20+9*i+j for j in range(9)] for i in range(9)]
    for side in range(2):
        c,x = probes[-1]
        forms[f"turn_distance_{side}"] = sparse([(0,1-c),*zip(fs[side],x)])
        for j in range(9):
            cross = [z[i][j] if side == 0 else z[j][i] for i in range(9)]
            forms[f"turn_wall_{side}_{j}"] = sparse([(fs[1-side][j],c),*zip(cross,[-v for v in x])])
    for i,(c,x) in enumerate(probes[1:],1):
        for j,(b,y) in enumerate(probes[1:],1):
            if i != 3 and j != 3:
                continue
            K = [(0,c*b)] + [(fs[0][k],-b*x[k]) for k in range(9)] + [(fs[1][k],-c*y[k]) for k in range(9)]
            K += [(z[k][l],x[k]*y[l]) for k in range(9) for l in range(9)]
            forms[f"turn_pair_lower_{i}_{j}"] = sparse(K + [(1,-1)])
            forms[f"turn_pair_upper_{i}_{j}"] = sparse([(k,-v) for k,v in K] + [(0,1)])
    raw = json.loads(args.point.read_bytes())
    point_hash = conic.digest_bytes(conic.canonical(raw))
    coord = pair.cell("diameter_D9_D9",pair.metric("D9"),C,pair.metric("D9"),C,True,("D9","D9"))["coord"]
    M = fmpq_mat([[rational(Q(raw[coord(i,j)])) for j in range(101)] for i in range(101)])
    labels = list(forms)
    rows = fmpq_mat([[rational(Q(forms[s].get(k,0))) for k in range(101)] for s in labels])
    weighted = rows*M
    paired = weighted*rows.transpose()
    products, norms = [],[]
    for j,s in enumerate(labels):
        if s in old:
            continue
        for i in range(j+1):
            products.append((paired[j,i],s,labels[i]))
        for side in range(2):
            v = [weighted[j,k] for k in fs[side]]
            margin = weighted[j,0]**2-weighted[j,1]**2
            margin -= sum(v[p]*rational(C[p][q])*v[q] for p in range(9) for q in range(9))
            norms.append((margin,s,side))
    def record(prices):
        value,s,t = min(prices)
        return dict(rows=len(prices),negative_rows=sum(v < 0 for v,*_ in prices),
                    lowest_slack=str(value), at=[s,t])
    result = dict(status="EXACT_D9_D9_COMPULSORY_FACE_PRICING",point_sha256=point_hash,
                  observed_pair_mass=raw[coord(0,0)],new_factors=len(forms)-len(old),
                  compulsory_probe=list(map(str, [probes[-1][0],*probes[-1][1]])),
                  products=record(products),lorentz=record(norms), source_sha256={})
    result["cuts_saved_point"] = bool(result["products"]["negative_rows"] or result["lorentz"]["negative_rows"])
    files = [args.point,Path(__file__).resolve(),ROOT/"scripts/check_compact_diameter_interior_edge_probes.py",
             ROOT/"research/global_formulation/compact_second_edge_floors.md",
             ROOT/"research/global_formulation/compact_d9_opening_rows.md"]
    result["source_sha256"] = {str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in files}
    out.write_text(json.dumps(result,indent=2)+"\n")
    print(result["cuts_saved_point"], result["products"]["negative_rows"], result["lorentz"]["negative_rows"])


if __name__ == "__main__":
    main()
