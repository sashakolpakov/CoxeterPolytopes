"""Register the deliberately small weighted second-edge Lorentz extension of the H9 SDP."""
from contextlib import redirect_stdout
from copy import deepcopy
from fractions import Fraction as Q
import gc
from itertools import combinations_with_replacement
import json
import os
from pathlib import Path
import sys

from run_compact_distance_model import register
from solve_compact_distance_lp import ROOT, inherited_lock


BASE = Path("results/compact_distance_20261223/n9/facetcountlinks1sdp")
CHILD = BASE.parent/"probeHodge1sdp"
NOTE = Path("research/global_formulation/compact_diameter_probe_hodge.md")
PRICE = Path("results/compact_diameter_interior_edge_probes_20261226.json")


def read(rel):
    return json.loads((ROOT/rel).read_bytes())


def control():
    import check_compact_wall_example as fixture
    from check_arithmetic_dn_opposed_fork_models_20261019 import inverse

    F, _, dot, walls, gram, vertices, rays, norms, _ = fixture.example()
    out = []
    for p,q in ((32,33),(33,32)):
        assert norms[p]==norms[q]
        r = -norms[p]/dot(rays[p],rays[q])
        assert r.sign()>0
        frame=vertices[p]
        A=[[gram[i][j]/2 for j in frame] for i in frame]
        C=inverse(A,F)
        f=[-r*dot(rays[q],walls[i]) for i in frame]
        assert r*r+sum(f[i]*C[i][j]*f[j] for i in range(8) for j in range(8))/(2*norms[q])==1
        for j in range(8):
            across, = [k for k,side in enumerate(vertices) if k!=p and set(frame)-{frame[j]}<=set(side)]
            pq=dot(rays[p],rays[q])
            aq=dot(rays[across],rays[q])
            source=pq*pq*norms[across]
            dest=aq*aq*norms[p]
            # Sum/normalize the two future endpoint rays for an interior
            # probe on this physical edge. Convexity of distance also gives
            # the diameter bound at every intermediate probe.
            probe=[x+y for x,y in zip(rays[p],rays[across])]
            assert (source-dest).sign()>=0 and all(dot(probe,w).sign()<=0 for w in walls)
            h=-dot(probe,probe)
            pq2=dot(probe,rays[q])
            assert (pq*pq*h-pq2*pq2*norms[p]).sign()>=0
            V=[sum(C[j][i]*walls[frame[i]][k] for i in range(8)) for k in range(len(probe))]
            cp=-dot(probe,rays[p])/norms[p]
            sv=-dot(probe,V)/dot(V,V)
            assert sv.sign()>0 and cp.sign()>0
            assert all(x==cp*y-sv*z for x,y,z in zip(probe,rays[p],V))
            assert dot(probe,rays[q])==cp*dot(rays[p],rays[q])-sv*dot(V,rays[q])
            out.append({"p":p,"q":q,"edge":j,"neighbor":across})
    return out


def family(conic,pair,traces):
    C=traces.trace_forms()[2]
    out=[]
    u=Q(313,1000)
    d=C["D9"][1][1]
    c=(1+d*u*u)/(1-d*u*u)
    s=2*u/(1-d*u*u)
    assert d==4 and c*c-d*s*s==1 and d*s*s/c**2 < Q(64,79)
    for l,r in combinations_with_replacement(pair.TYPES,2):
        tag="diameter_"+(l+"_"+r).replace(":","_")
        get=pair.cell(tag,pair.metric(l),C[l],pair.metric(r),C[r],l==r,(l,r))["coord"]
        for side,t in enumerate((l,r)):
            if t!="D9":
                continue
            axes=list(range(2+9*side,11+9*side))
            coeff={0:1-c,**{i:s*x for i,x in zip(axes,C[t][1])}}
            def weighted(k):
                return conic.plus(*({get(i,k):v} for i,v in coeff.items() if v))
            a,b=weighted(0),weighted(1)
            y=[weighted(i) for i in axes]
            mat=[[{} for _ in range(11)] for _ in range(11)]
            mat[0][0]=a
            mat[1][1]=a
            mat[0][1]=mat[1][0]=b
            for i in range(9):
                mat[i+2][0]=mat[0][i+2]=y[i]
                for j in range(9):
                    mat[i+2][j+2]=conic.times(pair.metric(t)[i][j],a)
            out.append(dict(name=f"{tag}_second_edge_probe_hodge_{side}",entries=mat))
    assert len(out)==3
    return out


def main():
    if not __debug__:
        raise RuntimeError("Use assertions under the scientific watchdog")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic, solver_gate as gate, compact_diameter_pair as pair, compact_nine_traces as traces
    dst=ROOT/CHILD
    if dst.exists():
        raise ValueError("Use the frozen registration or a new scientific edition")
    parent_hash=read(BASE/"result.json")["model_sha256"]
    assert gate.file_digest(ROOT/BASE/"model.json")==parent_hash
    gate.check_registered_input(parent_hash,ROOT/BASE/"registration/result.json")
    price=read(PRICE)
    assert price["cuts_saved_point"] and price["point_sha256"]==read(BASE/"primal1/result.json")["point_sha256"]
    bindings=dict(price["source_sha256"])
    bind=[NOTE,PRICE,BASE/"model.json",BASE/"reference.json",BASE/"registration/result.json",
          Path(__file__).resolve().relative_to(ROOT),Path(pair.__file__).relative_to(ROOT),Path(traces.__file__).relative_to(ROOT),
          Path("research/global_formulation/compact_diameter_pair.md"),Path("scripts/check_compact_wall_example.py"),
          Path("scripts/check_arithmetic_dn_opposed_fork_models_20261019.py"),Path("data/known_examples/bugaenko_compact_h8.json")]
    bindings.update({str(p):gate.file_digest(ROOT/p) for p in bind})
    assert all(gate.file_digest(ROOT/p)==h for p,h in bindings.items())
    controls=control()
    parent=conic.read_model(ROOT/BASE/"model.json")
    meta=deepcopy(parent["metadata"])
    meta["uniform_strengthening_level"]+=1
    meta["actual_polytope_lift"]=str(NOTE)
    extra=family(conic,pair,traces)
    point={k:Q(v) for k,v in read(BASE/"primal1/original_point.exact.json").items()}
    margins={}
    C=traces.trace_forms()[2]["D9"]
    for block in extra:
        v=[conic.value(e,point) for e in block["entries"][0]]
        margins[block["name"]]=v[0]**2-v[1]**2-sum(v[i+2]*C[i][j]*v[j+2] for i in range(9) for j in range(9))
    assert sum(x<0 for x in margins.values())==2
    model=conic.model(parent["variables"],parent["blocks"]+extra,parent["equations"],meta)
    assert model["equations"]==parent["equations"] and model["variables"]==parent["variables"]
    assert model["blocks"][:-len(extra)]==parent["blocks"] and gate.scientific_contract(model)["intrinsic_feature_coordinates"]==26
    dst.mkdir()
    conic.write_json(dst/"model.json",model)
    conic.write_json(dst/"reference.json",read(BASE/"reference.json"))
    conic.write_json(dst/"objective.json",read(BASE/"objective.json"))
    conic.write_json(dst/"local_lifts.json",dict(status="PROBE_HODGE_LOCAL_LIFTS_PASSED",source_bindings=bindings,
                    exact_H8_edge_probes=controls,D9_proved_probe_time_square_lt="64/79",old_point_margins=margins))
    del model,parent
    gc.collect()
    conic.write_json(dst/"family.json",dict(family_id="compact_second_edge_probe_hodge",
        parameter_domain="All compact H9 chambers and endpoint orientations in the inherited reduction, all labels and facet counts.",
        uniform_lift_argument=str(NOTE),implementation_modules=sorted(bindings),source_references=sorted(bindings),
        local_lift_receipt=str(CHILD/"local_lifts.json"),moment_registry="Same existing degree-two marked endpoint moments.",
        rank_conditions_treatment="Averaging nonnegative weighted physical Lorentz unit vectors gives three affine PSD blocks; no rank-one cut on averages.",
        independence_status="Original donor has negative exact Schur-complement margin in both D9-only orientations."))
    with open(os.devnull,"w") as sink,redirect_stdout(sink):
        register(ROOT/BASE/"model.json",dst/"model.json",dst)
    reg=read(CHILD/"registration/result.json")
    assert reg["parent_input_sha256"]==parent_hash and reg["all_parent_constraints_retained"]
    conic.write_json(dst/"result.json",dict(status="REGISTERED_DIMENSION_NINE_SECOND_EDGE_PROBE_HODGE",
        model_sha256=gate.file_digest(dst/"model.json"),added_cones=3,added_equations=0,added_variables=0,
        old_point_margins=margins,free_feature_potentials=26,accepted_bounds_changed=False))
    print("REGISTERED_DIMENSION_NINE_SECOND_EDGE_PROBE_HODGE",flush=True)


if __name__=="__main__":
    main()
