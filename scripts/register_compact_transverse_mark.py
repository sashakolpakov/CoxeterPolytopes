"""Register the fixed-nine transverse maximum and replay an extended rational witness."""
from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction as Q
import gc
import json
import os
from pathlib import Path
import sys
from time import monotonic

from solve_compact_distance_lp import ROOT,inherited_lock
from run_compact_distance_model import register

BASE=ROOT/"results/compact_distance_20261223/n9/radialSphere1sdp"
CHILD=BASE.parent/"transverseMark1sdp"


def read(path):
    return json.loads(path.read_bytes())


def control():
    import check_compact_wall_example as fixture
    field,_,dot,walls,gram,vertices,rays,norms,_=fixture.example()
    p,q=32,33
    pp,pq,qq=-norms[p],dot(rays[p],rays[q]),-norms[q]
    det=pp*qq-pq*pq
    u=pp*qq/(pq*pq)
    def height(x):
        a,b=dot(x,rays[p]),dot(x,rays[q])
        return (qq*a*a-2*pq*a*b+pp*b*b)/(det*dot(x,x))-1
    levels=list(map(height,rays))
    mark=0
    for i,level in enumerate(levels):
        if (level-levels[mark]).sign()>0:
            mark=i
    W=(1-u)*levels[mark]
    assert W.sign()>0 and levels[p]==levels[q]==0
    # Exact Lorentz decompositions at all three frames in both orientations.
    for i in (p,q,mark):
        idx=vertices[i]
        inv=fixture.inverse([[gram[j][k] for k in idx] for j in idx],field)
        for s in (p,q,mark):
            comp=[dot(rays[s],walls[j]) for j in idx]
            weights=[sum(a*b for a,b in zip(row,comp)) for row in inv]
            time=-dot(rays[i],rays[s])/norms[i]
            assert all(time*a+sum(w*walls[j][l] for w,j in zip(weights,idx))==rays[s][l]
                       for l,a in enumerate(rays[i]))
            assert all(t.sign()<=0 for t in comp+weights)
    comparisons=0
    for i,j in ((p,q),(q,p)):
        for mask in range(1,1<<len(vertices[i])):
            ids=[k for bit,k in enumerate(vertices[i]) if mask&(1<<bit)]
            B=fixture.inverse([[gram[k][l] for l in ids] for k in ids],field)
            d=[dot(rays[j],walls[k]) for k in ids]
            coeff=[sum(x*y for x,y in zip(row,d)) for row in B]
            project=[a-sum(w*walls[k][l] for w,k in zip(coeff,ids)) for l,a in enumerate(rays[j])]
            assert all(dot(project,n).sign()<=0 for n in walls)
            z=u*sum(x*y for x,y in zip(d,coeff))/norms[j]
            demand=z*(1-u-z)
            assert (u+z)*(1-u)*height(project)==demand
            assert ((u+z)*W-demand).sign()>=0 and z.sign()>=0 and (1-u-z).sign()>=0
            comparisons+=1
    assert comparisons==510
    return dict(dimension=8,diameter=[p,q],transverse_maximizer=mark,vertices_compared=len(levels),
                maximality_rows_checked=comparisons,all_projected_points_in_all_halfspaces=True,
                three_exact_frame_decompositions=True,scaled_squared_tube_sine=W.encoded())


def generate(ext,conic,gate):
    if CHILD.exists():
        raise ValueError("Registered models are immutable; use the saved input.")
    parhash=gate.file_digest(BASE/"model.json")
    preg=gate.check_registered_input(parhash,BASE/"registration/result.json")
    sources=set(preg["bound_artifacts"])
    sources.update(str(Path(p).resolve().relative_to(ROOT)) for p in (
        __file__,ext.__file__,ROOT/ext.NOTE,BASE/"model.json",BASE/"registration/result.json",
        ROOT/"scripts/check_compact_wall_example.py",ROOT/"scripts/check_arithmetic_dn_opposed_fork_models_20261019.py",
        ROOT/"data/known_examples/bugaenko_compact_h8.json",ROOT/"research/global_formulation/compact_diameter_pair.md",
        ROOT/"research/global_formulation/compact_diameter_pair.py",ROOT/"research/global_formulation/compact_transverse_orthogonal_edges.md",
        ROOT/"research/global_formulation/compact_transverse_small_dihedral_links.md",ROOT/"research/global_formulation/compact_transverse_dihedral_links.md",
        ROOT/"scripts/run_compact_distance_model.py"))
    pins={f:gate.file_digest(ROOT/f) for f in sorted(sources)}
    C=control()
    print("Exact compact control",C,flush=True)
    parent=conic.read_model(BASE/"model.json")
    model,stats=ext.build(parent)
    assert gate.scientific_contract(model)["intrinsic_feature_coordinates"]==26
    assert model["equations"][:len(parent["equations"])]==parent["equations"]
    assert model["blocks"][:len(parent["blocks"])]==parent["blocks"]
    reference=read(BASE/"reference.json")
    reference.update({k:0 for k in model["variables"] if k not in reference})
    counts=dict(variables=len(model["variables"]),equations=len(model["equations"]),cones=len(model["blocks"]))
    CHILD.mkdir()
    conic.write_json(CHILD/"model.json",model)
    conic.write_json(CHILD/"reference.json",reference)
    conic.write_json(CHILD/"objective.json",read(BASE/"objective.json"))
    del parent,model,reference
    gc.collect()
    conic.write_json(CHILD/"local_lifts.json",dict(status="THREE_MARK_REGRESSION_PASSED",actual_control=C,
                                                   source_bindings=pins,**stats))
    conic.write_json(CHILD/"family.json",dict(family_id="compact_h9_true_maximum_perpendicular_to_diameter",
        parameter_domain="Exactly dimension nine, all facet counts, all vertex links and unbounded Coxeter labels, with the registered parent diameter premises.",
        uniform_lift_argument=ext.NOTE,source_references=sorted(sources),implementation_modules=sorted(sources),
        local_lift_receipt=str((CHILD/"local_lifts.json").relative_to(ROOT)),
        moment_registry="One joint law for both diameter ends and the same farthest transverse vertex in each parent pair cell; subset projections use that law.",
        rank_conditions_treatment="Actual basis expansions and all specified scalar products are quadratic identities; pointwise rank-one moment evaluations relax to PSD.",
        independence_status="Third-mark geometry absent from the parent registry; feasible-point separation is not asserted. Geometric review pending."))
    with open(os.devnull,"w") as quiet,redirect_stdout(quiet):
        register(BASE/"model.json",CHILD/"model.json",CHILD)
    reg=read(CHILD/"registration/result.json")
    assert reg["all_parent_constraints_retained"] and reg["parent_input_sha256"]==parhash
    conic.write_json(CHILD/"result.json",dict(status="REGISTERED_FIXED_H9_TRANSVERSE_MAXIMUM",
        model_sha256=reg["new_input_sha256"],parent_sha256=parhash,free_feature_potentials=26,**stats,**counts))
    print("registered",counts,stats,flush=True)


def extended_point(old,ext,conic):
    result=dict(old)
    for types,cell,(names,_,__,zdefs) in ext.cells():
        pos=cell["coord"]
        mass=old[pos(0,0)]
        if mass==0:
            result.update(dict.fromkeys(names,Q(0)))
            continue
        assert mass==1 and types==("D9","D9")
        r=old[pos(0,1)]
        assert r==Q(1,10000)
        a=(1+r)/2
        c=2*a*a
        W=2*a*a/r-c-1+r*r
        var=r/(2*(1+r))
        const={"a":a,"b":a,"c":c,"W":W,"u":r*r,"reciprocal_W":1/W}
        const.update({z:conic.value(row,old) for z,row in zdefs.items()})
        assert W>1 and all(0<=const[z]<=1-r*r for z in zdefs)
        bonds={(0,1),(1,2),(2,3),(3,4),(3,5)}
        for i in range(9):
            for j in range(i+1,9):
                e=int((i,j) in bonds)
                const[f"c{i}_{j}"]=Q(e,2)
                const[f"s{i}_{j}"]=const[f"e{i}_{j}"]=Q(e)
        # Isolated normals 6,7,8 span a common direction and two remaining
        # tangent directions. Average over exchange of the ordered endpoints.
        law=[]
        chance=r*(1-r)/(a*a)
        assert 0<chance<1
        for chance_active,active in ((chance,True),(1-chance,False)):
            for one,two in ((7,8),(8,7)):
                st={}
                for i in range(9):
                    for si,frame in (("l",one),("m",two),("x",one),("y",two)):
                        st[f"{si}{i}"]=(1-r)/2 if i==6 else a if active and i==frame else Q(0)
                law.append((chance_active/2,st))
        def factor(x):
            if isinstance(x,int):
                return x,0,None,Q(1)
            if x in const:
                return 0,0,None,const[x]
            if x[0] in "hk":
                return (cell["f"] if x[0]=="h" else cell["g"])[int(x[1:])],1,None,Q(1)
            assert x[0] in "lmxy"
            return 0,0,x,Q(1)
        independent={}
        for key,(s,t) in names.items():
            i,m,x,scale=factor(s)
            j,n,y,power=factor(t)
            if (x,y) not in independent:
                independent[x,y]=sum(weight*(st[x] if x else 1)*(st[y] if y else 1) for weight,st in law)
            noise=(1,Q(1,2),Q(1,4)+var)[m+n]
            result[key]=old[pos(i,j)]*scale*power*noise*independent[x,y]
    return result


def verify(ext,conic,gate,mode):
    from flint import fmpq
    import numpy as np
    from verify_compact_endpoint_primal_and_price import rat,psd
    digest=gate.file_digest(CHILD/"model.json")
    gate.check_registered_input(digest,CHILD/"registration/result.json")
    source=BASE/mode/"original_point.exact.json"
    out=CHILD/("lift_"+mode)
    if out.exists():
        raise ValueError("Use a fresh output; an existing decision is retained.")
    raw=read(source)
    prior=read(BASE/mode/"result.json")
    assert prior["point_sha256"]==conic.digest_bytes(conic.canonical(raw))
    assert prior["model_sha256"]==gate.file_digest(BASE/"model.json")
    old={k:Q(v) for k,v in raw.items()}
    point=extended_point(old,ext,conic)
    unscaled=conic.read_model(CHILD/"model.json")
    assert set(point)==set(unscaled["variables"]) and all(point[k]==v for k,v in old.items())
    x={k:rat(v) for k,v in point.items()}
    x[""]=fmpq(1)
    def val(e):
        return sum((x[k] if a==1 else -x[k] if a==-1 else rat(a)*x[k] for k,a in e.items()),fmpq(0))
    for lab,e in zip(unscaled["metadata"]["equality_labels"],unscaled["equations"],strict=True):
        assert val(e)==0,lab
    counts=Counter()
    minimum=None
    for blk in unscaled["blocks"]:
        M=blk["entries"]
        if len(M)==1:
            v=val(M[0][0]);assert v>=0,blk["name"]
            if blk["name"].startswith("tubemark_D9_D9_maximum_") and (minimum is None or v<minimum):
                minimum=v
            counts["scalar"]+=1
        else:
            try:
                counts[psd([[val(e) for e in row] for row in M],np)]+=1
            except AssertionError as exc:
                raise AssertionError(blk["name"]) from exc
    out.mkdir()
    conic.write_json(out/"original_point.exact.json",point)
    conic.write_json(out/"result.json",dict(status="EXACT_FEASIBLE_FULL_FIXED_H9_TRANSVERSE_MARK_SDP",
        source_model=prior["model_sha256"],source_point=prior["point_sha256"],
        model_sha256=digest,point_sha256=conic.digest_bytes(conic.canonical(point)),variables=len(point),
        equations=len(unscaled["equations"]),cones=len(unscaled["blocks"]),methods=dict(counts),
        active_cell="D9,D9",minimum_active_projection_slack=str(minimum),accepted_bounds_changed=False))
    print("exact full replay",len(point),len(unscaled["equations"]),sum(counts.values()),flush=True)


if __name__=="__main__":
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.set_int_max_str_digits(300000)
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import compact_diameter_transverse_mark as ext,conic,solver_gate as gate
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("register","primal1","sphereSupported1"))
    args=parser.parse_args()
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    if args.action=="register":
        generate(ext,conic,gate)
    else:
        verify(ext,conic,gate,args.action)
