"""Verify the associahedron obstruction directly on individual polygon diagonals."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from solve_compact_distance_lp import ROOT, inherited_lock


def main():
    inherited_lock()
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--input",required=True,type=Path)
    parser.add_argument("--out",required=True,type=Path)
    args=parser.parse_args()
    source=(ROOT/args.input).resolve()
    dest=(ROOT/args.out).resolve()
    if dest.exists() or not dest.is_relative_to(ROOT/"results") or not __debug__:
        raise ValueError("Use a fresh output path")
    rows=json.loads(source.read_bytes())["dual_rows"]
    # Use endpoint pairs throughout, so the resulting inequality has one
    # variable per actual pair of walls. Orbits are never LP variables here.
    chords=[(a,b) for a in range(12) for b in range(a+2,12) if (a,b)!=(0,11)]

    def intersect(a,b):
        # The open chords cross iff exactly one endpoint belongs to the
        # cyclic open arc bounded by the other chord, with no shared endpoint.
        if set(a)&set(b):
            return False
        return sum(a[0]<j<a[1] for j in b)==1

    lhs=defaultdict(Fraction)
    needed=Fraction()
    available=Fraction()
    kinds=Counter()
    for record in rows:
        row=record["geometric_row"]
        w=Fraction(record["weight"])
        assert w>0
        kind=row["kind"]
        kinds[kind]+=1
        for sign in (-1,1):
            for shift in range(12):
                def wall(i):
                    return tuple(sorted((shift+sign*k)%12 for k in chords[i]))
                v=list(map(wall,row["diagonals"]))
                assert len(v)==len(set(v))
                if kind=="square":
                    assert len(v)==4 and intersect(v[0],v[1]) and intersect(v[2],v[3])
                    edges=[tuple(sorted((a,b))) for a in v[:2] for b in v[2:]]
                    assert all(not intersect(a,b) for a,b in edges)
                    needed+=w
                    for e in edges:
                        lhs[e]-=w
                else:
                    assert 2<=len(v)<=9 and all(not intersect(a,b) for a,b in combinations(v,2))
                    if kind=="forest":
                        available+=(len(v)-1)*w
                        edges=list(combinations(sorted(v),2))
                    else:
                        assert kind=="degree"
                        u=wall(row["center"])
                        assert u in v
                        available+=3*w
                        edges=[tuple(sorted((u,a))) for a in v if a!=u]
                    for e in edges:
                        lhs[e]+=w
    # Rows, once multiplied by w and added, give
    # needed*t + sum(lhs[e]*x[e]) <= available. All support bits lie in [0,1].
    correction=sum(max(0,-a) for a in lhs.values())
    ratio=(available+correction)/needed
    assert needed>0 and ratio<1
    report=dict(status="EXACT_ARBITRARY_SUPPORT_CONTRADICTION",square_upper=str(ratio),
                sparse_row_counts=dict(kinds),lifted_rows=24*len(rows),
                actual_wall_pair_coefficients=len(lhs),negative_residue_cost=str(correction),
                total_forest_degree_budget=str(available),required_square_budget=str(needed),
                positive_deficit=str(needed-available-correction),
                source_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                input_sha256=sha256(source.read_bytes()).hexdigest())
    dest.write_text(json.dumps(report,indent=2)+"\n")
    print(report["status"],ratio,"from",len(rows),"representative rows",flush=True)


if __name__=="__main__":
    main()
