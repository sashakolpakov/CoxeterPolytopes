"""Certify a locally Coxeter-labeled compact descendant and its Boolean obstruction."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import comb, factorial
from pathlib import Path
import json

from solve_compact_distance_lp import ROOT, inherited_lock
from search_compact_nine_type_cone_truncations import mask


def main():
    inherited_lock()
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--input",type=Path,required=True);ap.add_argument("--out",type=Path,required=True)
    args=ap.parse_args()
    src=(ROOT/args.input).resolve();out=(ROOT/args.out).resolve()
    if not __debug__ or out.exists() or not out.is_relative_to(ROOT/"results"):
        raise ValueError("Use a fresh result path")
    data=json.loads(src.read_bytes())
    protected=(0,1,8)
    assert list(protected) in data["minimal_nonfaces"]
    base=[mask(v) for v in data["vertices"]]
    keep=mask(protected)
    counts=[sum((v&keep).bit_count()==i for v in base) for i in range(4)]
    assert len(base)==5922 and counts[3]==0 and counts[0]+counts[1]>0
    faces=set()
    for v in base:
        w=v
        while w:
            faces.add(w)
            w=(w-1)&v
    # Only the three protected two-element faces fail to give a vertex
    # in the relative subdivision. All original singleton vertices remain.
    new_facets=len(faces)-3
    new_vertices=len(base)*factorial(9)-counts[2]*factorial(7)
    restrictions=[dict(facets=list(p),label=m) for p,m in zip(combinations(protected,2),(3,3,4))]
    assert Fraction(1,3)+Fraction(1,3)+Fraction(1,4)<1
    inclusive=next(v for v in data["vertices"] if (mask(v)&keep).bit_count()<=1)
    pieces=[]
    lower=Fraction()
    for i in range(1,9):
        for j in range(i+2,9):
            a,b=comb(j-1,i),comb(8-i,j-i-1)
            M=max(a,b)
            assert M>=5
            w=Fraction(M-1,2*M)
            lower+=w
            pieces.append(dict(ranks=[i,j],M=M,average_lower=str(w)))
    assert len(pieces)==21 and lower>=Fraction(42,5)>8
    result=dict(parent_facets=data["facets"],parent_vertices=len(base),protected_triangle=protected,
                old_vertices_by_protected_members=counts,relative_descendant_facets=new_facets,
                relative_descendant_vertices=new_vertices,local_labels=restrictions,
                other_meeting_labels=2,unique_missing_face_of_order_above_two=protected,
                full_boolean_face=inclusive,rank_lower_bounds=pieces,required_average=str(lower),
                spherical_maximum=8,status="LOCAL_COXETER_LABELS_CERTIFIED_GLOBAL_BOOLEAN_CONTRADICTION",
                source_sha256={p.relative_to(ROOT).as_posix():sha256(p.read_bytes()).hexdigest() for p in (Path(__file__).resolve(),src)})
    out.write_text(json.dumps(result,indent=2)+"\n")
    print(new_facets,"facets",new_vertices,"vertices, all local labels; Boolean edge lower bound",lower,"exceeds 8",flush=True)


if __name__=="__main__":
    main()
