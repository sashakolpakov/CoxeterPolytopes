"""Realize bounded second-edge axial projections and replay the full endpoint-support child."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
import os
import sys

from check_compact_isotropic_endpoint_primal import ROOT,TARGET as BASE,inherited_lock,read
from register_compact_mixed_singleton_owners import full_replay

CHILD=BASE.parent/"endpointSupport1sdp"
NOTE="research/global_formulation/compact_interval_endpoint_primal.md"
ENVELOPE=ROOT/"results/compact_axial_fourth_envelope_20261226.json"


def supported_law(mu,second,fourth):
    """Try to retain the fourth moment as well as the measured mean and variance."""
    v=second-mu*mu
    assert v>0
    # Both rational endpoints are strictly within the axis aperture measured in
    # compact_axial_fourth_envelope.json for axis 1, after division by sqrt(C_11)=2.
    lo,hi=Q(627,1000),Q(199,200)
    assert lo<mu<hi and v<=(mu-lo)*(hi-mu)
    b=mu+v/(mu-lo)
    c=mu-v/(hi-mu)
    assert lo<=c<mu<b<=hi
    def two(u,w):
        return [(u,(w-mu)/(w-u)),(w,(mu-u)/(w-u))]
    lower,upper=two(lo,b),two(c,hi)
    def moment(cloud,n):
        return sum(weight*x**n for x,weight in cloud)
    low,high=moment(lower,4),moment(upper,4)
    assert high>=low
    if low<fourth<high:
        s=(fourth-low)/(high-low)
        atoms=[(x,w*(1-s)) for x,w in lower]+[(x,w*s) for x,w in upper]
    elif fourth<=low:
        atoms=lower
    else:
        atoms=upper
    assert all(w>0 and lo<=x<=hi for x,w in atoms)
    seq=[moment(atoms,n) for n in range(5)]
    assert seq[:3]==[1,mu,second]
    return seq,dict(physical_interval=[lo,hi],atoms=[dict(x=x,weight=w) for x,w in atoms],
                    old_fourth_retained=seq[4]==fourth,sharp_lower_fourth=low,sharp_upper_fourth=high)


def candidate(old, envelope):
    from research.global_formulation import conic,compact_endpoint_bessel as bes,compact_isotropic_endpoint_repair as isotropic
    from research.global_formulation.compact_nine_traces import trace_forms
    _,_,m=bes.schema(("D9","D9"))
    value=lambda i: conic.value(m[(bes.U,)*i],old)
    X,law=supported_law(value(1),value(2),value(4))
    ref=isotropic.law(old)
    E,k,noise=ref["E"],ref["k"],ref["V"]/8
    xy={}
    for i in range(5):
        xy[i,0]=X[i]
        if i<=3: xy[i,1]=k*X[i+1]
        if i<=2: xy[i,2]=k*k*X[i+2]+noise*(X[i]-X[i+2]/E)
        if i<=1: xy[i,3]=k**3*X[i+3]+3*k*noise*(X[i+1]-X[i+3]/E)
    xy[0,4]=k**4*X[4]+6*k*k*noise*(X[2]-X[4]/E)+Q(12,5)*noise**2*(1-2*X[2]/E+X[4]/E**2)
    out=dict(old)
    for typ in bes.CELLS:
        _,_,registry=bes.schema(typ)
        mass=conic.value(registry[()],old)
        assert mass==int(typ==("D9","D9"))
        for powers,row in registry.items():
            observation=mass*ref["r"]**powers.count(bes.R)*ref["a"]**(powers.count(bes.A)+powers.count(bes.B))
            observation*=xy[powers.count(bes.U),powers.count(bes.V)]
            if len(powers)<=2:
                assert conic.value(row,old)==observation
            else:
                label,=row
                assert row[label]==1
                out[label]=observation
    pref="tubemark_D9_D9_m_"
    z="z0_"+str(511-(1<<1))
    h=old[pref+"0_"+z]
    square=pref+z+"_"+z
    assert h==E-X[2]
    out[square]=X[4]-2*E*X[2]+E*E
    assert out[square]>=h*h
    assert law["old_fourth_retained"]==(out[square]==old[square])
    W=old[pref+"0_W"]
    u=ref["r"]**2
    for atom in law["atoms"]:
        sigma=E-atom["x"]**2
        assert 0<=sigma<=E and (u+sigma)*W>=sigma*(E-sigma)
    assert envelope["excluded_marginals"]==["axial6"]
    C=trace_forms()[2]["D9"]
    changed_faces=[]
    for index in range(9):
        for kind,mask in (("height",1<<index),("axial",511-(1<<index))):
            name=kind+str(index)
            record=envelope["records"][name]
            zkey="z0_"+str(mask)
            zsq=pref+zkey+"_"+zkey
            zmean=old[pref+"0_"+zkey]
            c=C[index][index]
            def fourth_of(point):
                return point[zsq] if kind=="height" else c*c*(E*E-2*E*zmean+point[zsq])
            assert fourth_of(old)==Q(record["fourth"])
            low,high=Q(record["minimum_fourth"]),Q(record["maximum_fourth"])
            if name=="axial6":
                chosen=(low+high)/2
                out[zsq]=chosen/(c*c)-E*E+2*E*zmean
                assert low<fourth_of(out)<high and out[zsq]>=zmean*zmean
                assert (u+zmean)*W-zmean*E+out[zsq]>=0
            else:
                assert low<=fourth_of(out)<=high
            if old[zsq]!=out[zsq]:
                changed_faces.append(mask)
    law.update(second_edge_complement_mask=509,changed_projection_masks=changed_faces,
               seventh_edge_axial_fourth=(Q(envelope["records"]["axial6"]["minimum_fourth"])+Q(envelope["records"]["axial6"]["maximum_fourth"]))/2,
               original_second_edge_fourth=value(4),updated_second_edge_fourth=X[4],
               changed_existing_coordinates=sum(out[j]!=v for j,v in old.items()),
               all_remaining_face_marginals_preserved=True,common_52_atom_axial_law=False)
    return out,law


def main():
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT))
    sys.set_int_max_str_digits(300000)
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    from research.global_formulation import conic,solver_gate as gate
    from price_compact_bessel_support import prices
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    out=(ROOT/parser.parse_args().out).resolve()
    assert out.parent==ROOT/"results" and not out.exists()
    model,reg=CHILD/"model.json",CHILD/"registration/result.json"
    sha=gate.file_digest(model)
    gate.check_registered_input(sha,reg)
    seed=BASE/"isotropicFaceAtoms1"
    raw,rc=read(seed/"original_point.exact.json"),read(seed/"result.json")
    assert conic.digest_bytes(conic.canonical(raw))==rc["point_sha256"]
    assert rc["model_sha256"]==gate.file_digest(BASE/"model.json")
    envelope=read(ENVELOPE)
    assert envelope["status"]=="EXACT_D9_SHARP_MARGINAL_FOURTH_ENVELOPES" and envelope["point_sha256"]==rc["point_sha256"]
    for src,hash_value in envelope["source_sha256"].items():
        assert gate.file_digest(ROOT/src)==hash_value
    trial,law=candidate({j:Q(v) for j,v in raw.items()},envelope)
    actual=prices(trial)
    full=conic.read_model(model)
    assert set(trial)==set(full["variables"])
    sources=[model,reg,BASE/"model.json",seed/"original_point.exact.json",seed/"result.json",Path(__file__).resolve(),ENVELOPE,
        ROOT/"scripts/price_compact_bessel_support.py",ROOT/"research/global_formulation/compact_bessel_support.md",
        ROOT/"research/global_formulation/compact_endpoint_bessel.py",ROOT/"research/global_formulation/compact_isotropic_endpoint_repair.py",
        ROOT/"scripts/verify_compact_endpoint_primal_and_price.py",ROOT/"scripts/register_compact_mixed_singleton_owners.py",ROOT/NOTE]
    pins={str(p.relative_to(ROOT)):gate.file_digest(p) for p in sources}
    common=dict(law=law,additional_support=actual,seed_sha256=rc["point_sha256"],point_sha256=conic.digest_bytes(conic.canonical(trial)),
                model_sha256=sha,source_sha256=pins,accepted_bounds_changed=False)
    try:
        methods=full_replay(full,trial)
    except AssertionError as err:
        conic.write_json(out,dict(common,status="EXACT_REPAIRED_ENDPOINT_SUPPORT_TRIAL_REJECTED",first_failure=str(err)))
        print("Repaired bounded-axis trial rejected",str(err),flush=True)
        return
    directory=CHILD/"boundedAxis1"
    directory.mkdir()
    result=dict(common,status="EXACT_FULL_FIXED_H9_BOUNDED_SECOND_EDGE_MOMENTS_FEASIBLE",methods=methods,
                variables=len(full["variables"]),equations=len(full["equations"]),cones=len(full["blocks"]))
    conic.write_json(directory/"original_point.exact.json",trial)
    conic.write_json(directory/"result.json",result)
    conic.write_json(out,dict(result,point_directory=str(directory.relative_to(ROOT))))
    print(result["status"],"retained old fourth",law["old_fourth_retained"],"additional negative minors",actual["negative_minor_count"],flush=True)


if __name__=="__main__":
    main()
