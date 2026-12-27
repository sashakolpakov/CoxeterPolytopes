"""Freeze both endpoint types' weighted height cones in the original H9 model."""
from contextlib import redirect_stdout
from copy import deepcopy
from fractions import Fraction as Q
import gc
from math import isqrt
import os
from pathlib import Path
import sys

from register_compact_diameter_probe_hodge import CHILD as BASE, read
from run_compact_distance_model import register
from solve_compact_distance_lp import ROOT,inherited_lock


CHILD=BASE.parent/"endpointWeights1sdp"
NOTE=Path("research/global_formulation/compact_endpoint_weighted_heights.md")


def upper(x):
    den=10**7
    a=isqrt(x.numerator*den*den//x.denominator)
    return Q(a+(a*a*x.denominator!=x.numerator*den*den),den)


def edge_u(d,lower):
    lo,hi=0,10000
    while hi-lo>1:
        m=(lo+hi)//2
        v=d*Q(m,10000)**2
        if v<1 and 4*v<lower*(1+v)**2:
            lo=m
        else:
            hi=m
    assert lo>0
    return Q(lo,10000)


def weights(frame,C):
    n=len(C)
    yield "orthant",Q(-9958,10000),[upper(C[i][i]) for i in range(n)]
    if frame=="D9":
        axes=[(0,Q(2928,10000),Q(1,2)),(1,Q(313,1000),Q(64,79))]
    else:
        assert frame=="E8:1"
        low=Q(309,500)
        assert low*low+low<1
        axes=[(i,edge_u(C[i][i],low),low) for i in range(8)]
    for i,u,low in axes:
        d=C[i][i]; z=d*u*u
        c=(1+z)/(1-z); s=2*u/(1-z)
        assert 0<z<1 and c*c-d*s*s==1 and d*s*s<low*c*c
        yield "edge_"+str(i),1-c,[s*a for a in C[i]]


def blocks(conic,pair,traces):
    out=[]
    for t,C in traces.trace_forms()[2].items():
        if t not in pair.TYPES:continue
        I=range(9); k="flow_"+t.replace(":","_")+"_"
        A=pair.metric(t)
        for lab,const,b in weights(t,C):
            def moment(i,j):
                if i==j==-1:return k+"mass"
                if min(i,j)==-1:return k+"height_"+str(max(i,j))
                return k+f"square_{min(i,j)}_{max(i,j)}"
            def weighted(j):
                return conic.plus({moment(-1,j):const},*({moment(i,j):b[i]} for i in I if b[i]))
            a=weighted(-1)
            y=[weighted(i) for i in I]
            mat=[[a,*y],*[[y[i],*[conic.times(A[i][j],a) for j in I]] for i in I]]
            out.append(dict(name="endpoint_weight_"+t.replace(":","_")+"_"+lab,entries=mat))
    assert len(out)==12
    return out


def controls():
    import check_compact_wall_example as fixture
    F,_,dot,walls,gram,vertices,rays,norms,_=fixture.example()
    tested=0
    for p,q in ((32,33),(33,32)):
        inds=vertices[p]
        A=[[gram[i][j].a/2 for j in inds] for i in inds]
        assert all(gram[i][j].b==0 for i in inds for j in inds)
        C=fixture.inverse(A,Q)
        assert norms[p]==norms[q] and norms[p].sign()>0
        r=-norms[p]/dot(rays[p],rays[q])
        assert r.sign()>0 and (F(1)-11*r).sign()>=0
        f=[-r*dot(rays[q],walls[i]) for i in inds]
        h=2*norms[q]
        assert (r*r+sum((C[i][j]*f[i]*f[j] for i in range(8) for j in range(8)),F(0))/h)==1
        for lab,constant,b in weights("E8:1",C):
            linear=sum((x*y for x,y in zip(b,f)),F(0))
            assert constant<0 and linear.sign()>=0 and (linear*linear-h*constant*constant).sign()>=0
            if lab.startswith("edge_"):
                i=int(lab.split("_")[-1])
                end,=[v for v,S in enumerate(vertices) if v!=p and set(inds)-{inds[i]}<=set(S)]
                prod=dot(rays[p],rays[end])
                actual=1-norms[p]*norms[end]/(prod*prod)
                assert (actual-Q(309,500)).sign()>0
            tested+=1
    return dict(oriented_actual_diameters=2,orthant_and_edge_weights_tested=tested)


def main():
    if not __debug__:raise RuntimeError("Enable exact assertions")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic,solver_gate as gate,compact_diameter_pair as pair,compact_nine_traces as traces
    out=ROOT/CHILD
    if out.exists():raise ValueError("Use the frozen registered input")
    base=ROOT/BASE
    oldhash=gate.file_digest(base/"model.json")
    reg=gate.check_registered_input(oldhash,base/"registration/result.json")
    paths=set(reg["bound_artifacts"])
    paths.update(str(p) for p in (BASE/"local_lifts.json",BASE/"model.json",BASE/"registration/result.json",NOTE,
        Path(__file__).resolve().relative_to(ROOT),Path(pair.__file__).relative_to(ROOT),Path(traces.__file__).relative_to(ROOT)))
    paths.update("research/global_formulation/"+p for p in ("compact_d9_opening_rows.md","compact_e8_opening_rows.md",
        "compact_e8_opening_rows.py","compact_diameter_pair.md","compact_diameter_retained_union.md"))
    sources={p:gate.file_digest(ROOT/p) for p in sorted(paths)}
    local=controls()
    assert local["orthant_and_edge_weights_tested"]==18
    original=conic.read_model(base/"model.json")
    extra=blocks(conic,pair,traces)
    meta=deepcopy(original["metadata"])
    meta["actual_polytope_lift"]=str(NOTE)
    meta["uniform_strengthening_level"]+=1
    child=conic.model(original["variables"],original["blocks"]+extra,original["equations"],meta)
    assert child["blocks"][:-12]==original["blocks"] and child["equations"]==original["equations"]
    assert gate.scientific_contract(child)["intrinsic_feature_coordinates"]==26
    out.mkdir()
    conic.write_json(out/"model.json",child)
    for f in ("objective.json","reference.json"):
        conic.write_json(out/f,read(BASE/f))
    conic.write_json(out/"local_lifts.json",dict(status="ENDPOINT_WEIGHTED_HEIGHT_LIFT_PASSED",
        source_bindings=sources,D9_interior_edges=read(BASE/"local_lifts.json")["exact_H8_edge_probes"],**local))
    del child,original
    gc.collect()
    conic.write_json(out/"family.json",dict(family_id="compact_endpoint_weighted_heights",
        parameter_domain="Every diameter endpoint of the inherited two surviving types and all labels and counts.",
        uniform_lift_argument=str(NOTE),source_references=sorted(sources),implementation_modules=sorted(sources),
        local_lift_receipt=str(CHILD/"local_lifts.json"),moment_registry="Existing flow mass, heights and products.",
        rank_conditions_treatment="Averaged spatial vectors of a Lorentz-unit observation with nonnegative weights.",
        independence_status="This step makes no independent separation claim for all twelve blocks."))
    with open(os.devnull,"w") as sink,redirect_stdout(sink): register(base/"model.json",out/"model.json",out)
    reg=read(CHILD/"registration/result.json")
    assert reg["parent_input_sha256"]==oldhash and reg["all_parent_constraints_retained"]
    conic.write_json(out/"result.json",dict(status="REGISTERED_COMPLETE_ENDPOINT_WEIGHTED_HEIGHTS",
        model_sha256=gate.file_digest(out/"model.json"),added_order_ten_cones=12,free_feature_potentials=26,
        per_type={"D9":3,"E8:1":9},accepted_bounds_changed=False))
    print("REGISTERED_COMPLETE_ENDPOINT_WEIGHTED_HEIGHTS",flush=True)


if __name__=="__main__":main()
