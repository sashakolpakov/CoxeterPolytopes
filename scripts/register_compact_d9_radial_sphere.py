"""Register the face-certified quadratic support row at every D9 diameter endpoint."""
from contextlib import redirect_stdout
from copy import deepcopy
from fractions import Fraction as Q
import gc
from itertools import combinations,combinations_with_replacement
import json
from math import isqrt
import os
from pathlib import Path
from random import Random
import sys

from run_compact_distance_model import register
from solve_compact_distance_lp import ROOT,inherited_lock

BASE=Path("results/compact_distance_20261223/n9/jointOrthant1sdp")
CHILD=BASE.parent/"radialSphere1sdp"
NOTE=Path("research/global_formulation/compact_d9_radial_sphere_cut.md")
PROOF=Path("results/compact_divisor_spherical_faces_20261226.json")
PRICING=Path("results/compact_divisor_radial_pricing_20261226.json")


def read(p):
    return json.loads((ROOT/p).read_bytes())


def data(gate):
    proof=read(PROOF);priced=read(PRICING)
    assert proof["status"]=="EXACT_UNIVERSAL_HEIGHT_SPHERE_BOUND" and proof["cuts_saved_point"]
    assert proof["pricing_sha256"]==gate.file_digest(ROOT/PRICING)
    assert proof["worker_sha256"]==gate.file_digest(ROOT/"scripts/certify_compact_divisor_spherical_faces.py")
    assert proof["face_count"]==511 and len(proof["faces"])==511
    assert all(v["status"]=="EXACT_FACE_UPPER_BOUND" for v in proof["faces"].values())
    assert sum(v["root_count"] for v in proof["faces"].values())==2492
    sep=priced["cases"]["heights"]["sampled_separator"]
    coeff=[Q(round(float(t)*10**6),10**6) for t in sep["quadratic"]]
    assert proof["jitter"];rng=Random(12173)
    coeff=[t+Q(rng.randint(-999,999),10**13) for t in coeff]
    assert coeff==list(map(Q,proof["rounded_quadratic"]))
    c=coeff[0];b=coeff[1:10];quad=coeff[10:]
    tau=Q(proof["upper_bound"]);r0=Q(proof["r"]);E0=Q(proof["E"])
    assert len(quad)==45 and max(b)<0 and E0==1-r0*r0 and r0==Q(1,10000) and tau==Q(997525283,10**12)
    return proof,(c,b,quad,tau,r0,E0)


def forms(conic,pair,traces,parameters):
    c,b,q,tau,r0,E0=parameters;C=traces.trace_forms()[2];out=[]
    A=pair.metric("D9");base=list(range(9));swaps=[]
    for i,j in combinations(base,2):
        order=base[:];order[i],order[j]=order[j],order[i]
        if all(A[u][v]==A[order[u]][order[v]] for u in base for v in base):
            assert all(C["D9"][u][v]==C["D9"][order[u]][order[v]] for u in base for v in base)
            swaps.append(order)
    assert len(swaps)==1
    for l,t in combinations_with_replacement(pair.TYPES,2):
        tag="diameter_"+(l+"_"+t).replace(":","_")
        cell=pair.cell(tag,pair.metric(l),C[l],pair.metric(t),C[t],l==t,(l,t));pos=cell["coord"]
        for side,frame in enumerate((l,t)):
            if frame!="D9":continue
            physical=cell["f"] if side==0 else cell["g"]
            for label,order in (("identity",base),("fork_exchange",swaps[0])):
                axes=[physical[i] for i in order]
                expr=[{pos(0,0):tau-c},{pos(1,1):c-tau}]
                for a,i in zip(b,axes):
                    expr.extend(({pos(0,i):-a},{pos(1,i):r0*a}))
                for a,(i,j) in zip(q,combinations_with_replacement(axes,2)):
                    expr.append({pos(i,j):-E0*a})
                name=f"{tag}_radial_sphere_{side}_{label}";e=conic.plus(*expr)
                out.append((dict(name=name,entries=[[e]]),pos,axes))
    assert len(out)==6 and all(out[k][0]["entries"]==out[k+2][0]["entries"] for k in range(2))
    return out


def controls(conic,parameters,C,rows):
    import check_compact_wall_example as fixture
    c,b,quad,tau,r0,E0=parameters;q=dict(zip(combinations_with_replacement(range(9),2),quad))
    source=fixture.example();F,_,dot,walls,gram,vertices,rays,norms,_=source
    assert len(set(vertices[32])&set(vertices[33]))==7
    checks=[]
    for p,t in ((32,33),(33,32)):
        assert norms[p]==norms[t] and norms[p].sign()>0
        r=-norms[p]/dot(rays[p],rays[t]);e=1-r*r
        assert r.sign()>0 and (F(1)-11*r).sign()>0
        ids=vertices[p];A=[[gram[i][j].a/2 for j in ids] for i in ids]
        assert all(gram[i][j].b==0 for i in ids for j in ids)
        inv=fixture.inverse(A,Q);h=[-r*dot(rays[t],walls[i]) for i in ids]
        assert sum(z.sign()>0 for z in h)==1 and all(z.sign()>=0 for z in h)
        assert sum((u*v*inv[i][j] for i,u in enumerate(h) for j,v in enumerate(h)),F(0))==e*(2*norms[t])
        for i in range(9):
            linear=(1-r0*r)*b[i];other=(c-tau+E0*q[i,i]/C[i][i])*e
            assert linear.sign()<0
            assert other.sign()<=0 or (linear*linear*e/C[i][i]-other*other).sign()>=0
        checks.append(dict(p=p,q=t,transferred_axis_directions=9))
    # Positive rational points meeting the strict H9 reciprocal-diameter
    # bound, on each coordinate support of the actual D9 ellipsoid.
    tested=0
    for mask in range(1,512):
        d=[int(mask & (1<<i)!=0) for i in range(9)]
        norm=sum(C[i][j]*d[i]*d[j] for i in range(9) for j in range(9))
        k=isqrt(norm.denominator*10**10//norm.numerator)
        t=Q(k,10**5)
        if t*t*norm==1:t-=Q(1,10**5)
        s=t*t*norm;r=(1-s)/(1+s);f=[2*t*u/(1+s) for u in d]
        assert 0<r<=Q(1,11) and all(v>=0 for v in f)
        assert sum(C[i][j]*f[i]*f[j] for i in range(9) for j in range(9))==1-r*r
        expected=-((c-tau)*(1-r*r)+(1-r0*r)*sum(a*v for a,v in zip(b,f))+
                   E0*sum(a*f[i]*f[j] for (i,j),a in q.items()))
        assert expected>=0
        for block,pos,axes in rows:
            obs=[(0,Q(1)),(1,r),*zip(axes,f)]
            point={pos(i,j):u*v for i,u in obs for j,v in obs}
            assert conic.value(block["entries"][0][0],point)==expected
            tested+=1
    return dict(h8_actual_sphere_orientations=checks,exact_D9_nonempty_supports=511,
                synthetic_rational_D9_lifts_on_original_rows=tested)


def main():
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    if not __debug__:raise RuntimeError("Enable assertions")
    sys.path.insert(0,str(ROOT));sys.set_int_max_str_digits(200000)
    from research.global_formulation import conic,solver_gate as gate,compact_diameter_pair as pair,compact_nine_traces as traces
    child=ROOT/CHILD;parent=ROOT/BASE
    if child.exists():raise ValueError("Use the saved registered input")
    ph=gate.file_digest(parent/"model.json");preg=gate.check_registered_input(ph,parent/"registration/result.json")
    proof,params=data(gate)
    assert proof["model_sha256"]==ph
    oldpoint=read(BASE/"primal1/original_point.exact.json");replay=read(BASE/"literal1/result.json")
    assert conic.digest_bytes(conic.canonical(oldpoint))==proof["point_sha256"]==replay["point_sha256"]
    assert replay["model_sha256"]==ph and replay["status"]=="EXACT_FULL_ORIGINAL_H9_SDP_PRIMAL_REPLAY"
    point={k:Q(v) for k,v in oldpoint.items()};rows=forms(conic,pair,traces,params)
    c,b,quad,tau,r0,E0=params
    fp=rows[0][1];axes=rows[0][2]
    expectation=c+sum(a*point[fp(0,j)] for a,j in zip(b,axes))+sum(a*point[fp(i,j)] for a,(i,j) in zip(quad,combinations_with_replacement(axes,2)))
    assert expectation==Q(proof["donor_value"]) and expectation>tau
    old_values=[conic.value(v["entries"][0][0],point) for v,_,_ in rows]
    assert old_values[0]==-E0*(expectation-tau) and old_values[:2]==old_values[2:4] and old_values[4:]==[0,0]
    reordered=rows[1][2]
    exchange_value=c+sum(a*point[fp(0,j)] for a,j in zip(b,reordered))+sum(a*point[fp(i,j)] for a,(i,j) in zip(quad,combinations_with_replacement(reordered,2)))
    assert old_values[1]==-E0*(exchange_value-tau)
    lift=controls(conic,params,traces.trace_forms()[2]["D9"],rows)
    orig=conic.read_model(parent/"model.json");meta=deepcopy(orig["metadata"]);meta["uniform_strengthening_level"]+=1;meta["actual_polytope_lift"]=str(NOTE)
    extra=[v for v,_,_ in rows]
    model=conic.model(orig["variables"],orig["blocks"]+extra,orig["equations"],meta)
    assert model["variables"]==orig["variables"] and model["equations"]==orig["equations"] and model["blocks"][:-6]==orig["blocks"]
    assert gate.scientific_contract(model)["intrinsic_feature_coordinates"]==26
    counts=dict(variables=len(model["variables"]),equations=len(model["equations"]),cones=len(model["blocks"]))
    sources=set(preg["bound_artifacts"])
    sources.update(str(v) for v in (BASE/"model.json",BASE/"registration/result.json",BASE/"primal1/original_point.exact.json",
        BASE/"literal1/result.json",NOTE,PROOF,PRICING,Path(__file__).resolve().relative_to(ROOT),
        Path(conic.__file__).relative_to(ROOT),Path(pair.__file__).relative_to(ROOT),Path(traces.__file__).relative_to(ROOT)))
    sources.update(["scripts/certify_compact_divisor_spherical_faces.py","scripts/price_compact_divisor_radial_atoms.py",
        "scripts/check_compact_divisor_radial_law.py","scripts/check_compact_diameter_interior_edge_probes.py",
        "scripts/check_compact_wall_example.py","scripts/check_arithmetic_dn_opposed_fork_models_20261019.py",
        "data/known_examples/bugaenko_compact_h8.json","research/global_formulation/compact_diameter_pair.md"])
    pins={p:gate.file_digest(ROOT/p) for p in sorted(sources)}
    child.mkdir();conic.write_json(child/"model.json",model)
    for name in ("objective.json","reference.json"):conic.write_json(child/name,read(BASE/name))
    del orig,model;gc.collect()
    conic.write_json(child/"local_lifts.json",dict(status="D9_RADIAL_SPHERE_REGRESSIONS_PASSED",source_bindings=pins,
               exact_parent_point_margins=dict(zip([v["name"] for v in extra],old_values)),**lift))
    conic.write_json(child/"family.json",dict(family_id="compact_d9_radial_sphere_every_diameter_endpoint",
        parameter_domain="Both fork labelings of each D9 endpoint in the three existing pair cells, with all parent facet counts and dihedral labels.",
        uniform_lift_argument=str(NOTE),source_references=sorted(sources),implementation_modules=sorted(sources),
        local_lift_receipt=str(CHILD/"local_lifts.json"),moment_registry="Existing joint diameter heights, reciprocal diameter, and degree-two products.",
        rank_conditions_treatment="Integrate the proven pointwise quadratic on the original pair measure.",
        independence_status="The preceding full rational feasible point violates both equal-type orientations."))
    with open(os.devnull,"w") as sink,redirect_stdout(sink):register(parent/"model.json",child/"model.json",child)
    conic.write_json(child/"result.json",dict(status="REGISTERED_EVERY_D9_RADIAL_SPHERE_SCALAR",parent_sha256=ph,
       model_sha256=gate.file_digest(child/"model.json"),old_point_sha256=proof["point_sha256"],pointwise_upper_bound=tau,
       reference_radius_E=E0,exact_old_positive_violation=-old_values[0],free_feature_potentials=26,
       exact_fork_exchange_violation=-old_values[1],added_oriented_scalar_cones=6,accepted_bounds_changed=False,**counts))
    print("REGISTERED_EVERY_D9_RADIAL_SPHERE_SCALAR",counts,flush=True)


if __name__=="__main__":main()
