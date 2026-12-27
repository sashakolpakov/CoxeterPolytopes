"""Register all six pair-conditioned adaptive orthant blocks on the H9 diameter input."""
from argparse import ArgumentParser
from contextlib import redirect_stdout
from copy import deepcopy
from fractions import Fraction as Q
from itertools import combinations_with_replacement
import gc
import json
import os
from pathlib import Path
import sys

from register_compact_endpoint_weighted_heights import CHILD as BASE,upper
from run_compact_distance_model import register
from solve_compact_distance_lp import ROOT,inherited_lock


CHILD=BASE.parent/"jointOrthant1sdp"
NOTE=Path("research/global_formulation/compact_joint_adaptive_orthant.md")


def blocks(conic,pair,traces):
    inverse=traces.trace_forms()[2];extra=[]
    for l,r in combinations_with_replacement(pair.TYPES,2):
        tag="diameter_"+(l+"_"+r).replace(":","_")
        c=pair.cell(tag,pair.metric(l),inverse[l],pair.metric(r),inverse[r],l==r,(l,r))
        idx=c["coord"]
        for side,frame in enumerate((l,r)):
            C=inverse[frame];A=pair.metric(frame)
            axes=c["f"] if side==0 else c["g"]
            terms=[(0,Q(-1)),(1,Q(1,11)),*[(k,upper(C[i][i])) for i,k in enumerate(axes)]]
            def w(j):return conic.plus(*({idx(i,j):v} for i,v in terms))
            a,b,y=w(0),w(1),list(map(w,axes));mat=[[{} for _ in range(11)] for _ in range(11)]
            mat[0][0]=mat[1][1]=a;mat[1][0]=mat[0][1]=b
            for i in range(9):
                mat[0][i+2]=mat[i+2][0]=y[i]
                for j in range(9):mat[i+2][j+2]=conic.times(A[i][j],a)
            extra.append(dict(name=f"{tag}_adaptive_orthant_{side}",entries=mat))
    assert len(extra)==6
    return extra


def control():
    import check_compact_wall_example as fixture
    F,_,dot,walls,gram,vertices,rays,norms,_=fixture.example()
    rows=[]
    for p,q in ((32,33),(33,32)):
        assert norms[p]==norms[q] and norms[p].sign()>0
        r=-norms[p]/dot(rays[p],rays[q]);assert r.sign()>0 and (F(1)-11*r).sign()>0
        ids=vertices[p];A=[[gram[i][j].a/2 for j in ids] for i in ids]
        assert all(gram[i][j].b==0 for i in ids for j in ids)
        C=fixture.inverse(A,Q);f=[-r*dot(rays[q],walls[i]) for i in ids];h=2*norms[q]
        b=[upper(C[i][i]) for i in range(len(ids))]
        linear=sum((v*w for v,w in zip(b,f)),F(0));threshold=1-r/11
        assert all(x.sign()>=0 for x in f) and linear.sign()>=0 and threshold.sign()>0
        assert (linear*linear-h*threshold*threshold).sign()>=0
        assert r*r+sum((C[i][j]*x*y for i,x in enumerate(f) for j,y in enumerate(f)),F(0))/h==1
        rows.append(dict(p=p,q=q))
    return rows


def main():
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    if not __debug__:raise RuntimeError("Enable exact assertions")
    sys.path.insert(0,str(ROOT));sys.set_int_max_str_digits(200000)
    from research.global_formulation import conic,solver_gate as gate,compact_diameter_pair as pair,compact_nine_traces as traces
    ap=ArgumentParser(description=__doc__);ap.add_argument("action",choices=["freeze","verify"])
    args=ap.parse_args();parent=ROOT/BASE;child=ROOT/CHILD
    def read(p):return json.loads(p.read_bytes())
    ph=gate.file_digest(parent/"model.json")
    preg=gate.check_registered_input(ph,parent/"registration/result.json")
    extra=blocks(conic,pair,traces)
    if args.action=="verify":
        out=child/"primal1";src=parent/"jointSearch1"
        if out.exists():raise ValueError("Use the saved verification")
        rep=read(src/"result.json");assert rep["model_sha256"]==ph and rep["status"]=="EXACT_FULL_H9_ENDPOINT_SDP_AND_ALL_JOINT_PROBE_TESTS_FEASIBLE"
        ch=gate.file_digest(child/"model.json");gate.check_registered_input(ch,child/"registration/result.json")
        reg=read(child/"registration/result.json");keep=reg["exact_retention"]
        assert reg["parent_input_sha256"]==ph and keep["exact_principal_submatrix_retention"]==[]
        point=read(src/"original_point.exact.json");assert conic.digest_bytes(conic.canonical(point))==rep["point_sha256"]
        p={k:Q(v) for k,v in point.items()};model=conic.read_model(child/"model.json")
        assert model["blocks"][-6:]==extra and len(model["blocks"])==keep["all_original_cones_retained"]+6 and set(model["variables"])==set(p)
        for b in extra:conic.psd_pivots([[conic.value(e,p) for e in row] for row in b["entries"]])
        out.mkdir();conic.write_json(out/"original_point.exact.json",point)
        conic.write_json(out/"result.json",dict(status="EXACT_FULL_JOINT_ADAPTIVE_ORTHANT_SDP_FEASIBLE",model_sha256=ch,
                 point_sha256=rep["point_sha256"],source_parent_check=gate.file_digest(src/"result.json"),
                 equations=len(model["equations"]),variables=len(p),cones=len(model["blocks"]),accepted_bounds_changed=False))
        print("EXACT_FULL_JOINT_ADAPTIVE_ORTHANT_SDP_FEASIBLE",flush=True);return
    if child.exists():raise ValueError("Use the registered model")
    old=conic.read_model(parent/"model.json");meta=deepcopy(old["metadata"])
    meta["uniform_strengthening_level"]+=1;meta["actual_polytope_lift"]=str(NOTE)
    new=conic.model(old["variables"],old["blocks"]+extra,old["equations"],meta)
    assert new["blocks"][:-6]==old["blocks"] and new["equations"]==old["equations"] and new["variables"]==old["variables"]
    assert gate.scientific_contract(new)["intrinsic_feature_coordinates"]==26
    tests=read(parent/"literal1/joint_pricing.json")
    assert tests["model_sha256"]==ph and tests["cells"]["D9_D9"]["lorentz_violations"]==2
    sample={k:Q(v) for k,v in read(parent/"covarianceRepair1/original_point.exact.json").items()}
    actual=[]
    for b in extra:
        try:conic.psd_pivots([[conic.value(e,sample) for e in row] for row in b["entries"]])
        except ValueError:actual.append(b["name"])
    assert actual==["diameter_D9_D9_adaptive_orthant_0","diameter_D9_D9_adaptive_orthant_1"]
    paths=set(preg["bound_artifacts"])
    paths.update(str(k) for k in (BASE/"model.json",BASE/"registration/result.json",BASE/"literal1/joint_pricing.json",
        BASE/"literal1/result.json",BASE/"covarianceRepair1/original_point.exact.json",NOTE,
        Path(__file__).resolve().relative_to(ROOT),Path(conic.__file__).relative_to(ROOT),Path(traces.__file__).relative_to(ROOT),
        Path(pair.__file__).relative_to(ROOT)))
    paths.update(["scripts/check_compact_wall_example.py","scripts/verify_compact_endpoint_primal_and_price.py",
       "scripts/register_compact_endpoint_weighted_heights.py","scripts/check_compact_diameter_interior_edge_probes.py",
       "research/global_formulation/compact_diameter_pair.md","data/known_examples/bugaenko_compact_h8.json"])
    bindings={k:gate.file_digest(ROOT/k) for k in sorted(paths)};lift=control()
    child.mkdir();conic.write_json(child/"model.json",new)
    for f in ("objective.json","reference.json"):conic.write_json(child/f,read(parent/f))
    del new,old;gc.collect()
    conic.write_json(child/"local_lifts.json",dict(status="JOINT_ADAPTIVE_ORTHANT_CONTROLS_PASSED",source_bindings=bindings,
                     actual_h8_diameter_orientations=lift,old_point_failed_blocks=actual))
    conic.write_json(child/"family.json",dict(family_id="compact_joint_adaptive_orthant",parameter_domain="Both slots in all three pair cells, with all facet counts and labels of the parent.",
       uniform_lift_argument=str(NOTE),source_references=sorted(paths),implementation_modules=sorted(paths),
       local_lift_receipt=str(CHILD/"local_lifts.json"),moment_registry="Existing joint radius and wall heights, with their degree-two moments.",
       rank_conditions_treatment="Average of nonnegative weights times unit Lorentz-slice observations.",
       independence_status="The independently verified preceding point fails both D9,D9 orientations."))
    with open(os.devnull,"w") as sink,redirect_stdout(sink):register(parent/"model.json",child/"model.json",child)
    conic.write_json(child/"result.json",dict(status="REGISTERED_COMPLETE_JOINT_ADAPTIVE_ORTHANT",model_sha256=gate.file_digest(child/"model.json"),
            parent_sha256=ph,added_order_eleven_cones=6,free_feature_potentials=26,accepted_bounds_changed=False))
    print("REGISTERED_COMPLETE_JOINT_ADAPTIVE_ORTHANT",flush=True)


if __name__=="__main__":main()
