"""A D9 second wall that closes no third edge has a stronger half-length floor."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
import os
import sys

from check_compact_common_face_covariance import ROOT, inherited_lock, read

BASE=ROOT/"results/compact_distance_20261223/n9/endpointSupport1sdp"
NOTE="research/global_formulation/compact_d9_finite_unshared_axis.md"
MASS="flow_D9_wall_2_0_mass"


def floors():
    # Taylor lower bound for cos(pi/7), using pi < 22/7.
    z=Q(22,49)
    gamma=1-z*z/2+z**4/24-z**6/720
    assert gamma>Q(9008,10000)
    # For long-tip gamma at m>=7, rho^2=1/[2(2gamma+1)^2].
    # For the fork, gamma>=sqrt(2)/2>7/10 and rho^2=(1/8)/[4(gamma+1/4)^2].
    bounds={"long_tip":1/(2*(2*gamma+1)**2),
            "fork_leaf":1/(32*(Q(7,10)+Q(1,4))**2)}
    # w=(1-rho)^(1/2)/(1+rho)^(1/2); all quantities being squared are positive.
    grid=10**7
    def root_floor(upper):
        lo,hi=0,grid
        while hi-lo>1:
            m=(lo+hi)//2
            x=Q(m,grid)
            if ((1-x*x)/(1+x*x))**2>upper:
                lo=m
            else:
                hi=m
        return Q(lo,grid)
    thresholds={name:root_floor(v) for name,v in bounds.items()}
    threshold=min(thresholds.values())
    assert threshold>Q(7725,10000) and thresholds["fork_leaf"]>Q(82,100)
    return threshold,dict(cosine_seven_lower=gamma,sech_squared_upper=bounds,half_tangent_lower=thresholds)


def row(C, lower):
    return {MASS:-lower,**{f"flow_D9_wall_2_0_height_{i}":v/2 for i,v in enumerate(C[1])}}


def main():
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT))
    sys.set_int_max_str_digits(300000)
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    from research.global_formulation import conic,solver_gate as gate
    from research.global_formulation.compact_nine_traces import trace_forms
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    out=(ROOT/args.out).resolve()
    assert out.parent==ROOT/"results" and not out.exists()
    model=gate.file_digest(BASE/"model.json")
    gate.check_registered_input(model,BASE/"registration/result.json")
    threshold,proof=floors()
    C=trace_forms()[2]["D9"]
    assert C[1][1]==4
    # Positive pivots for the path n1--n2--W on finite orders four and five.
    # At order six the determinant vanishes exactly; all its proper minors are positive.
    assert 1-Q(1,4)-Q(1,2)>0
    assert Q(3,4)>Q(3,8)+Q(224,100)/8 and Q(224,100)**2>5
    assert 1-Q(1,4)-Q(3,4)==0
    expr=row(C,threshold)
    seed=BASE/"boundedAxis1"
    raw,rc=read(seed/"original_point.exact.json"),read(seed/"result.json")
    assert model==rc["model_sha256"] and conic.digest_bytes(conic.canonical(raw))==rc["point_sha256"]
    point={k:Q(raw[k]) for k in expr}
    slack=conic.value(expr,point)
    assert point[MASS]>0
    conditional=slack/point[MASS]+threshold
    files=[Path(__file__).resolve(),ROOT/NOTE,ROOT/"research/global_formulation/compact_d9_opening_rows.md",
           ROOT/"research/global_formulation/compact_walls/joint_returns.md",
           ROOT/"research/global_formulation/compact_nine_traces.py",
           ROOT/"research/global_formulation/compact_d9_compulsory_face_probe.md",
           BASE/"model.json",BASE/"registration/result.json",seed/"result.json",seed/"original_point.exact.json"]
    conic.write_json(out,dict(status="EXACT_D9_UNSHARED_FINITE_SECOND_EDGE_FLOOR",
        cutoff=threshold,geometric_controls=proof,row=expr,branch_mass=point[MASS],conditional_axial_mean=conditional,
        slack=slack,all_half_edge_changes_at_fixed_branch_masses_and_heights_excluded=slack<0,
        model_sha256=model,point_sha256=rc["point_sha256"],
        source_sha256={str(p.relative_to(ROOT)):gate.file_digest(p) for p in files},accepted_bounds_changed=False))
    print("Finite unshared branch: physical w floor",float(threshold),"conditional x",float(conditional),
          "exact slack sign",(slack>0)-(slack<0),flush=True)


if __name__=="__main__":
    main()
