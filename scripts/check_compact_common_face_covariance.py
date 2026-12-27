"""Replay the D9 common-face dual and price a rotated H9 point on 135 geometric rows."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
import os
import sys

from register_compact_transverse_neighbours import ROOT, inherited_lock, read


NINE = ROOT/"results/compact_distance_20261223/n9"
OLD = NINE/"threeSingletons1sdp"
BASE = NINE/"mixedSingletonOwners1sdp"
CHILD = NINE/"commonFaceCovariance1sdp"
SOURCE = ROOT/"results/compact_endpoint_face_patterns_20261226.json"
NOTE = "research/global_formulation/compact_common_face_covariance.md"
R0 = Q(1,10000)
CASES = ("balanced2","newSingletonWalls1","twoNodeMark601")


def endpoint(i,j):
    def flip(k):
        if 2<=k<=10:return k+9
        if 11<=k<=19:return k-9
        assert k in (0,1)
        return k
    a,b=min(tuple(sorted((i,j))),tuple(sorted((flip(i),flip(j)))))
    return f"diameter_D9_D9_{a}_{b}"


def pattern():
    from flint import fmpq_mat
    from research.global_formulation.compact_diameter_pair import metric
    src=read(SOURCE)
    assert src["status"]=="SHARED_SPHERICAL_FACE_INCIDENCE_TEST"
    facet=src["faces"]["0,2,4,5"]
    c=facet["pricing"]
    assert c["status"]=="EXACT_SEPARATION"
    H=metric("D9")
    supports=[I for I in combinations(range(9),4) if all(H[i][j]==0 for i,j in combinations(I,2))]
    assert len(supports)==19 and supports==list(map(tuple,facet["allowed_shared_subsets"]))
    P=tuple(tuple(Q(e) for e in line) for line in c["matrix"])
    assert len(P)==10 and P==tuple(zip(*P,strict=True))
    compressions=[]
    for I in supports:
        keep=[0,*[i+1 for i in range(9) if i not in I]]
        M=fmpq_mat([[str(-P[i][j]) for j in keep] for i in keep])
        coeffs=[Q(str(v)) for v in M.charpoly().coeffs()]
        assert len(coeffs)==7 and coeffs[-1]==1 and min(coeffs)>=0
        compressions.append(dict(zero_indices=I,negative_compression_charpoly=coeffs))
    return P,Q(c["price"]),compressions


def build(variables, P):
    K=1+sum(abs(v) for r in P for v in r)
    common=defaultdict(Q)
    for offset in (2,11):
        cells=[0,*range(offset,offset+9)]
        for i,ii in enumerate(cells):
            for j,jj in enumerate(cells):
                common[endpoint(ii,jj)]+=P[i][j]/2
    common[endpoint(1,1)]+=4*K/R0**2
    common[endpoint(0,1)]-=8*K/R0
    common[endpoint(0,0)]+=4*K
    rows=[]
    for I in combinations(range(9),4):
        row=defaultdict(Q,common)
        for i in I:
            # Both endpoint orientations of (l_i)^2 and (m_i)^2 are represented by (l_i)^2.
            row[f"tubemark_D9_D9_m_l{i}_l{i}"]+=72*K/R0**2
        for i,j in combinations(I,2):
            row[f"tubemark_D9_D9_m_c{i}_{j}_c{i}_{j}"]+=4*K
        row={k:v for k,v in row.items() if v}
        assert row.keys()<=variables
        mask=sum(1<<i for i in I)
        rows.append(dict(name=f"common_face_covariance_D9_D9_{mask}",entries=[[row]]))
    assert len(rows)==126
    return rows,K


def facet_fixture():
    import check_compact_wall_example as fixture
    _,_,dot,walls,gram,vertices,rays,_,_=fixture.example()
    p,q=32,33
    incidence=[]
    for v,V in enumerate(vertices):
        for I in combinations(V,4):
            if any(gram[i][j]!=0 for i,j in combinations(I,2)):
                continue
            common=all(dot(rays[e],walls[i])==0 for i in I for e in (p,q))
            assert common==(set(I)<=set(vertices[p])&set(vertices[q]))
            if common:
                incidence.append((v,I))
    assert incidence
    return dict(dimension=8,real_vertices=len(vertices),endpoints=[p,q],
                common_orthogonal_four_subsets_at_vertices=len(incidence),example=incidence[0])


def prices(rows,p):
    from research.global_formulation import conic
    return {b["name"]:conic.value(b["entries"][0][0],p) for b in rows}


def source_paths():
    return [Path(__file__),ROOT/NOTE,SOURCE,ROOT/"scripts/check_compact_endpoint_face_patterns.py",
            ROOT/"research/global_formulation/compact_diameter_pair.py",
            ROOT/"research/global_formulation/compact_rotated_d6_mark.py",
            ROOT/"research/global_formulation/compact_rotated_d6_mark.md",
            ROOT/"research/global_formulation/compact_central_singleton_owners.md",
            ROOT/"research/global_formulation/compact_central_singleton_owners.py",
            ROOT/"research/global_formulation/compact_mixed_singleton_owners.md",
            ROOT/"research/global_formulation/compact_mixed_singleton_owners.py",
            ROOT/"scripts/check_compact_wall_example.py",
            ROOT/"data/known_examples/bugaenko_compact_h8.json",
            ROOT/"scripts/check_arithmetic_dn_opposed_fork_models_20261019.py"]


def main():
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT))
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    from research.global_formulation import conic,solver_gate as gate
    from research.global_formulation import compact_central_singleton_owners as central
    from research.global_formulation import compact_mixed_singleton_owners as two
    from research.global_formulation.compact_rotated_d6_mark import candidate
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    out=(ROOT/args.out).resolve()
    assert out.is_relative_to(ROOT/"results") and not out.exists()
    P,target,compressions=pattern()
    assert target<0
    paths=source_paths()
    psha=gate.file_digest(OLD/"model.json")
    gate.check_registered_input(psha,OLD/"registration/result.json")
    paths.append(OLD/"registration/result.json")
    known={}
    signature=None
    covariance=None
    for name in CASES:
        receipt,src=OLD/name/"result.json",OLD/name/"original_point.exact.json"
        paths.extend((receipt,src))
        rc,raw=read(receipt),read(src)
        assert rc["model_sha256"]==psha and rc["point_sha256"]==conic.digest_bytes(conic.canonical(raw))
        point={k:Q(v) for k,v in raw.items()}
        new,K=build(point.keys(),P)
        mask=sum(1<<i for i in (0,2,4,5))
        costs=prices(new,point)
        assert costs[f"common_face_covariance_D9_D9_{mask}"]==target
        def side(offset):
            ids=[0,*range(offset,offset+9)]
            return tuple(tuple(point[endpoint(i,j)] for j in ids) for i in ids)
        cov=side(2)
        assert side(11)==cov and (covariance is None or covariance==cov)
        covariance=cov
        signature=conic.digest_bytes(conic.canonical(cov))
        assert sum(P[i][j]*cov[i][j] for i in range(10) for j in range(10))==target
        known[name]=dict(point_sha256=rc["point_sha256"],negative_rows=sum(v<0 for v in costs.values()),
                         minimum=min(costs.values()),common_mask_price=target)
    rotated=candidate(point)
    nine=two.build({"variables":list(rotated)})+central.build({"variables":list(rotated)})
    short=prices(nine,rotated)
    final=prices(new,rotated)
    assert len(short)==9 and min(short.values())==0 and min(final.values())>0
    assert all((v>0 if "D9_D9" in k else v==0) for k,v in short.items())
    fi=facet_fixture()
    pins={str(p.resolve().relative_to(ROOT)):gate.file_digest(p) for p in paths}
    conic.write_json(out,dict(status="EXACT_COMMON_FACE_COVARIANCE_CUT_AND_ROTATED_ROW_REPAIR",
        parent_sha256=psha,original_point_prices=known,rotated_point_sha256=conic.digest_bytes(conic.canonical(rotated)),
        original_covariance_sha256=signature,known_separating_price=target,
        allowed_endpoint_compressions=compressions,K=K,common_face_rotated_prices=final,
        nine_neighbour_rotated_prices=short,actual_facet_fixture=fi,
        source_sha256=pins,accepted_bounds_changed=False))
    print("verified",len(compressions),"endpoint compressions and",len(final)+len(short),"rotated rows",flush=True)


if __name__=="__main__":
    main()
