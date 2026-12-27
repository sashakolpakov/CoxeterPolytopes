"""Register the uniform short-edge comparisons at a transverse maximum in H9."""
from collections import defaultdict
from contextlib import redirect_stdout
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, permutations, product
from pathlib import Path
import gc
import json
import mmap
import os
import subprocess
import sys

from run_compact_distance_model import register
from solve_compact_distance_lp import ROOT, inherited_lock

BASE=ROOT/"results/compact_distance_20261223/n9/transverseSingletons1sdp"
CHILD=BASE.parent/"shortEdgeMatching1sdp"
NOTE=Path("research/global_formulation/compact_short_edge_matching.md")
GAP=Path("results/compact_universal_short_edges_20261226.json")
EDGE_GAP=Path("results/compact_universal_simplex_edge_gap_20261226.json")
TAU=Q(21,100)


def read(path):
    return json.loads(path.read_bytes())


def subset_rows(types,m):
    tag="_".join(types).replace(":","_")
    for size in range(2,10):
        for I in combinations(range(9),size):
            row=defaultdict(Q)
            for i in I:
                row[m("b",f"x{i}")]+=2
                row[m("a",f"y{i}")]+=2
            row[m(1,"W")]-=size*TAU
            mask=sum(1<<i for i in I)
            yield dict(name=f"transverse_short_matching_{tag}_{mask}",entries=[[dict(row)]])
    for i,j in permutations(range(9),2):
        row=defaultdict(Q)
        for axis,weight in ((i,79),(j,21)):
            row[m("b",f"x{axis}")]+=2*weight
            row[m("a",f"y{axis}")]+=2*weight
        row[m(1,"W")]-=21
        yield dict(name=f"transverse_short_collar_{tag}_{i}_{j}",entries=[[dict(row)]])


def h8_regression():
    import check_compact_wall_example as fixture
    _,_,dot,_,_,vertices,rays,norms,_=fixture.example()
    controls=[]
    for i,I in enumerate(vertices):
        neighbours=[j for j,J in enumerate(vertices) if len(set(I)&set(J))==7]
        assert len(neighbours)==8
        short=[]
        for j in neighbours:
            c=dot(rays[i],rays[j])
            s=1-norms[i]*norms[j]/(c*c)
            if (10000*s-441).sign()<0:
                short.append(j)
        assert len(short)<=1
        controls.append(short)
    return dict(actual_vertices=len(controls),directed_edge_tests=8*len(controls),short_neighbours=controls)


def balanced_edge_control(receipt):
    """Attach one pair of ultraparallel terminal walls to each marked atom."""
    from check_arithmetic_dn_opposed_fork_models_20261019 import field
    F=field(9999)
    r=Q(1,10000)
    a=(1+r)/2
    t=(1-r)/2
    law=receipt["exact_mark_law"]
    O=[[Q(v) for v in row] for row in law["unit_orthogonal_columns"]]
    gamma=F(0,r)
    assert Q(law["constant_residual_square"])==r*(1-r)
    w=Q(2,25)
    c=(1+w*w)/(1-w*w)
    s=2*w/(1-w*w)
    assert c*c-s*s==1 and 0<s/c<TAU
    diag=[2,4,6,8,3,3,1,1,1]
    counts=0
    for col1,col2 in ((1,2),(2,1)):
        for e1,e2 in product((-1,1),repeat=2):
            base=[F(t*k/3) for k in (2,4,6,8,4,4)]
            X=base+[F(t*v[0]/3)+gamma*(e1*v[col1]) for v in O]
            Y=base+[F(t*v[0]/3)+gamma*(e2*v[col2]) for v in O]
            for i,(x,y,j) in enumerate(zip(X,Y,diag,strict=True)):
                numerator=(x+y)*(2*a*(1-r))
                denominator=F(2*j*a*a*(1-r))+2*x*y-r*(x*x+y*y)
                lo=s/c if i==6 else TAU
                assert denominator.sign()>0 and numerator.sign()>0
                assert (j*numerator*numerator-lo*lo*denominator*denominator).sign()>0
            # On the isolated axis the direct and inverse Gram coefficients agree.
            a1,b1=F(c*a)-s*X[6],F(c*a)-s*Y[6]
            l1,m1=F(s*a)-c*X[6],F(s*a)-c*Y[6]
            assert min(l1.sign(),m1.sign())>0
            assert all((v-r).sign()>0 and (1-v).sign()>0 for v in (a1,b1))
            assert c*a1-s*l1==F(a) and s*a1-c*l1==X[6]
            assert c*b1-s*m1==F(a) and s*b1-c*m1==Y[6]
            # Difference of the scaled transverse heights; r is fixed.
            assert (F(2*a*a*(1-r))-(2*a1*b1-r*(a1*a1+b1*b1))).sign()>0
            counts+=1
    return dict(mark_atoms=counts,half_edge_tangent=w,cosh_length=c,sinh_length=s,
                tanh_length=s/c,marked_axis_zero_based=6,
                reverse_transport_checks=2*counts,other_edge_caps_checked=8*counts)


def write_child(parent,added,new_meta,conic,base=BASE,child_dir=CHILD):
    """Preserve identical disk extents where a filesystem supports file clones."""
    target=child_dir/"model.json"
    if sys.platform=="darwin":
        subprocess.run(["/bin/cp","-c",str(base/"model.json"),str(target)],check=True)
        marker=b'\n  ],\n  "equations":'
        with target.open("r+b") as f:
            with mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as view:
                end=view.find(marker)
                assert end>0 and view.find(marker,end+1)<0
            f.seek(end)
            for block in added:
                f.write(b",\n    ")
                f.write(conic.canonical(block))
            f.write(b"\n  ]")
            for key in sorted(parent.keys()-{"blocks"}):
                f.write((',\n  '+json.dumps(key)+': ').encode())
                f.write(conic.canonical(new_meta if key=="metadata" else parent[key]))
            f.write(b"\n}\n")
            f.truncate()
    else:
        conic.write_json(target,dict(parent,metadata=new_meta,blocks=parent["blocks"]+added))


def main():
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.set_int_max_str_digits(300000)
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic,solver_gate as gate,compact_diameter_pair as pair
    from research.global_formulation import compact_transverse_neighbour_cut as fork
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER") and not CHILD.exists()
    parent_hash=gate.file_digest(BASE/"model.json")
    preg=gate.check_registered_input(parent_hash,BASE/"registration/result.json")
    gap=read(ROOT/GAP)
    assert gap["status"]=="EXACT_UNIVERSAL_COMPACT_COXETER_SHORT_EDGE_GAP"
    assert gap["deletions_checked"]==61 and gap["uniform_tanh_floor_for_nonexceptional_edges"]=="1/6"
    edge_gap=read(ROOT/EDGE_GAP)
    assert edge_gap["status"]=="EXACT_SHARP_NONEXCEPTIONAL_COMPACT_COXETER_EDGE_GAP"
    assert edge_gap["finite_marked_pairs_checked"]==104 and Q(edge_gap["rational_tanh_floor"])==TAU
    sources=set(preg["bound_artifacts"])|set(gap["source_sha256"])|set(edge_gap["source_sha256"])
    sources.update(str(p.resolve().relative_to(ROOT)) for p in
                   (Path(__file__),Path(fork.__file__),ROOT/NOTE,ROOT/GAP,ROOT/EDGE_GAP,
                    ROOT/"research/global_formulation/compact_universal_short_edges.md",
                    ROOT/"research/global_formulation/compact_short_edge_collar.md",
                    BASE/"model.json",BASE/"registration/result.json"))
    pins={p:gate.file_digest(ROOT/p) for p in sorted(sources)}
    assert all(pins[k]==v for k,v in gap["source_sha256"].items())
    assert all(pins[k]==v for k,v in edge_gap["source_sha256"].items())
    lift=h8_regression()
    parent=conic.read_model(BASE/"model.json")
    assert parent["metadata"]["threshold"]==parent["metadata"]["upper_dimension"]==9
    all_rows=[]
    for types in combinations_with_replacement(pair.TYPES,2):
        all_rows.extend(subset_rows(types,fork.moments(types)))
    assert len(all_rows)==3*(502+72)
    meta=dict(parent["metadata"],actual_polytope_lift=str(NOTE),
              uniform_strengthening_level=parent["metadata"]["uniform_strengthening_level"]+1)
    point_dir=BASE/"balancedFrame1"
    old=read(point_dir/"result.json")
    assert old["model_sha256"]==parent_hash and old["status"]=="EXACT_FEASIBLE_FULL_TRANSVERSE_SINGLETON_NEIGHBOUR_SDP"
    raw=read(point_dir/"original_point.exact.json")
    ph=conic.digest_bytes(conic.canonical(raw))
    assert ph==old["point_sha256"]
    point={k:Q(v) for k,v in raw.items()}
    prices={b["name"]:conic.value(b["entries"][0][0],point) for b in all_rows}
    partial_edge=balanced_edge_control(old)
    CHILD.mkdir()
    write_child(parent,all_rows,meta,conic)
    frozen=conic.read_model(CHILD/"model.json")
    assert frozen==dict(parent,blocks=parent["blocks"]+all_rows,metadata=meta)
    assert gate.scientific_contract(frozen)["intrinsic_feature_coordinates"]==26
    counts=dict(variables=len(frozen["variables"]),equations=len(frozen["equations"]),cones=len(frozen["blocks"]))
    del parent,frozen
    gc.collect()
    for name in ("objective.json","reference.json"):
        os.link(BASE/name,CHILD/name)
    conic.write_json(CHILD/"local_lifts.json",dict(status="SHORT_EDGE_MATCHING_LIFTS_PASSED",
        source_bindings=pins,local_h8=lift,actual_short_neighbour=partial_edge,
        diagram_deletions=61,marked_pairs=104,tanh_floor=TAU,subsets_per_cell=502,ordered_pairs_per_cell=72))
    conic.write_json(CHILD/"family.json",dict(family_id="compact_H9_short_edges_at_one_transverse_maximum",
        parameter_domain="Fixed dimension nine, every facet count, spherical vertex link and Coxeter label.",
        uniform_lift_argument=str(NOTE),source_references=sorted(sources),implementation_modules=sorted(sources),
        local_lift_receipt=str((CHILD/"local_lifts.json").relative_to(ROOT)),
        moment_registry="All subset sums use the same original marked vertex and both ends of its generating diameter.",
        rank_conditions_treatment="The actual spherical inverse and Lorentz projections prove the length caps pointwise.",
        independence_status="The balanced parent point is priced on all added inequalities. Independent geometric review of overall bound remains pending."))
    with open(os.devnull,"w") as sink,redirect_stdout(sink):
        register(BASE/"model.json",CHILD/"model.json",CHILD)
    result=read(CHILD/"registration/result.json")
    assert result["all_parent_constraints_retained"] and result["parent_input_sha256"]==parent_hash
    active={k:v for k,v in prices.items() if "_D9_D9_" in k}
    conic.write_json(CHILD/"result.json",dict(status="REGISTERED_FIXED_NINE_MATCHING_ROWS",
        model_sha256=result["new_input_sha256"],parent_sha256=parent_hash,added_scalar_cones=len(prices),
        negative_rows=sum(v<0 for v in prices.values()),minimum_active=min(active.values()),**counts))
    if min(prices.values())>=0:
        dest=CHILD/"balanced1"
        dest.mkdir()
        os.link(point_dir/"original_point.exact.json",dest/"original_point.exact.json")
        conic.write_json(dest/"result.json",dict(status="EXACT_PARENT_PRIMAL_AND_ALL_MATCHING_ROWS_FEASIBLE",
            model_sha256=result["new_input_sha256"],point_sha256=ph,parent_point_sha256=ph,
            parent_model_sha256=parent_hash,additional_rows=len(prices),minimum_active=min(active.values())))
    print("registered",counts,"minimum active",float(min(active.values())),"negative",sum(v<0 for v in prices.values()),flush=True)


if __name__=="__main__":
    main()
