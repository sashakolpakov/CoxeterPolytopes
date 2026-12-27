"""Change the transverse vertex distances at fixed diameter and fixed spherical marked frame."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
import os
import sys

from check_compact_common_face_covariance import ROOT,NINE,inherited_lock,read
from register_compact_mixed_singleton_owners import full_replay


SOURCE=NINE/"singletonRotationSphere1sdp"
SAVED=SOURCE/"changedEnergy1"
PARAMETERS=(Q(1,3),Q(17,50),Q(31,100),Q(3,10),Q(1,4))


@lru_cache(None)
def active_mark_names():
    from research.global_formulation import compact_diameter_transverse_mark as mark
    for typ,d,(names,_,__,___) in mark.cells():
        if typ==("D9","D9"):
            return names
    raise AssertionError("Missing D9,D9 marked cell")


def candidate(original,lam=Q(1,3),K=589):
    from research.global_formulation.compact_rotated_d6_mark import special
    prefix="tubemark_D9_D9_m_0_"
    r=original["diameter_D9_D9_0_1"]
    r2=r*r
    assert r==Q(1,10000) and 0<lam<=1
    old_a=original[prefix+"a"]
    assert old_a==(1+r)/2
    old_t=(1-r)/2
    a=(lam+r/lam)/2
    t=(lam-r/lam)/2
    assert t>0 and a*a-t*t==r
    scale_t=t/old_t
    scale_a=a/old_a
    scale_hh=(a*a-r2)/(old_a*old_a-r2)
    old_W=2*old_a**2*(1/r-1)-1+r2
    W=2*a*a*(1/r-1)-1+r2
    assert W>0 and old_W==original[prefix+"W"]
    approx=(a/(1+r))**2
    noise=(a*a-r2)/(1-r2)-approx
    assert noise>0
    factors={"a":scale_a,"b":scale_a,"c":scale_a**2,
             "W":W/old_W,"reciprocal_W":old_W/W}
    def old_end_height(v):
        return isinstance(v,str) and len(v)==2 and v[0] in "hk" and v[1].isdigit()
    def mult(v):
        if special(v):return scale_t
        if old_end_height(v):return scale_a
        return factors.get(v,Q(1))
    def marked_mean(v):
        tag="l" if v[0] in "lm" else "x"
        return original[prefix+tag+v[1]]
    out=dict(original)
    names=active_mark_names()
    for key,(v,w) in names.items():
        if special(v) and special(w):
            # The signed residuals carry gamma=r(1-r), independent of lam.
            out[key]=original[key]+(scale_t**2-1)*marked_mean(v)*marked_mean(w)
        elif old_end_height(v) and old_end_height(w):
            out[key]=original[key]*scale_hh
        else:
            m=mult(v)*mult(w)
            if m!=1:out[key]=original[key]*m
    assert out[prefix+"W"]==W and out[prefix+"reciprocal_W"]==1/W
    assert out[prefix+"a"]==a and out[prefix+"c"]==2*a*a
    # Angle/window test of all relabelled cuts in a deterministic D6+3A1 frame.
    assert K>0
    numerator=W-K*(1-r2)
    ideal_b=W/(1-r2+W)
    assert (numerator<0)==(ideal_b<Q(K,1+K))
    law=dict(time_parameter=lam,reciprocal_diameter_cosh=r,scaled_endpoint_distances=a,
             common_spatial_mean_length=t,unchanged_singleton_noise=r*(1-r),
             scaled_squared_tube_sine=W,line_b=ideal_b,gate_coefficient=K,raw_gate_observable=numerator,
             endpoint_noise_variance=noise,old_endpoint_mean_factor=a/(1+r),
             changed_parent_coordinates=sum(v!=original[k] for k,v in out.items()))
    return out,law


def main():
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.set_int_max_str_digits(300000)
    sys.path.insert(0,str(ROOT))
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    from research.global_formulation import conic,solver_gate as gate
    flags=ArgumentParser(description=__doc__)
    flags.add_argument("--out",required=True,type=Path)
    args=flags.parse_args()
    dest=(ROOT/args.out).resolve()
    assert dest.is_relative_to(ROOT/"results") and not dest.exists()
    ph=gate.file_digest(SOURCE/"model.json")
    gate.check_registered_input(ph,SOURCE/"registration/result.json")
    rc,raw=read(SAVED/"result.json"),read(SAVED/"original_point.exact.json")
    assert rc["status"]=="EXACT_FULL_FIXED_H9_SINGLETON_ROTATION_SPHERE_SDP_FEASIBLE"
    assert ph==rc["model_sha256"] and conic.digest_bytes(conic.canonical(raw))==rc["point_sha256"]
    point={k:Q(v) for k,v in raw.items()}
    baseline,original_law=candidate(point,Q(1))
    assert baseline==point and original_law["raw_gate_observable"]>0
    model=conic.read_model(SOURCE/"model.json")
    tries=[]
    for lam in PARAMETERS:
        trial,law=candidate(point,lam)
        assert law["raw_gate_observable"]<0 and law["changed_parent_coordinates"]>0
        methods=None
        failure=None
        try:
            methods=full_replay(model,trial)
        except AssertionError as err:
            failure=str(err) or repr(err)
        tries.append(dict(law=law,first_failure=failure,methods=methods,
                          point_sha256=conic.digest_bytes(conic.canonical(trial))))
        if failure is None:break
    files=[Path(__file__),SAVED/"result.json",SAVED/"original_point.exact.json",SOURCE/"model.json",
           SOURCE/"registration/result.json",ROOT/"scripts/register_compact_mixed_singleton_owners.py",
           ROOT/"scripts/register_compact_transverse_mark.py",ROOT/"research/global_formulation/compact_diameter_transverse_mark.md",
           ROOT/"research/global_formulation/compact_diameter_transverse_mark.py"]
    conic.write_json(dest,dict(status="CHANGED_TRANSVERSE_DISTANCES_EXACT_PARENT_POINT_TEST",original_law=original_law,
        attempts=tries,parent_model_sha256=ph,parent_point_sha256=rc["point_sha256"],
        source_sha256={str(p.resolve().relative_to(ROOT)):gate.file_digest(p) for p in files},accepted_bounds_changed=False))
    print("changed mark distances, exact parent test",[(r["law"]["time_parameter"],r["first_failure"]) for r in tries],flush=True)


if __name__=="__main__":
    main()
