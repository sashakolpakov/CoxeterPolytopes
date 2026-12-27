"""Certify the obstruction to lifting the mixed point, and test the radius-only repair."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path
import gc
import os
import sys

from register_compact_edge_dominance import ROOT, inherited_lock, read

BASE = ROOT/"results/compact_distance_20261223/n9"
FULL = BASE/"contactJung1sdp"
PROJ = BASE/"scalarGramProjection1sdp"
FIXTURE = PROJ/"coneDistanceCheck1"
RADIUS = "strict_cosh_squared_radius"
TYPES = ("D9","E8_1")
CELLS = ((0,0),(0,1),(1,1))


def force_arrow(full,conic):
    blocks = {b["name"]:b["entries"] for b in full["blocks"]}
    eqs = dict(zip(full["metadata"]["equality_labels"],full["equations"],strict=True))
    mats = [[{} for _ in range(3)] for _ in range(3)]
    def add(i,j,c,f):
        mats[i][j]=conic.plus(mats[i][j],conic.times(c,f))
    sources=[]
    for i,j in CELLS:
        tag="diameter_"+TYPES[i]+"_"+TYPES[j]
        name=tag+"_reciprocal"
        a=blocks[name]
        assert len(a)==3
        assert (a[0][0],a[0][2],a[2][2])==tuple({tag+s:1} for s in ("_cosh_squared","_0_0","_1_1"))
        # Congruence sends (x,y_D,y_E) to (x,0,y_type) in the
        # actual source block, with one half for each endpoint.
        for k in (i,j):
            add(0,0,Q(1,2),a[0][0])
            add(0,k+1,Q(1,2),a[0][2])
            add(k+1,0,Q(1,2),a[2][0])
            add(k+1,k+1,Q(1,2),a[2][2])
        sources.append(name)
    eq_names=["diameter_mean_squared_cosh"]
    add(0,0,-1,eqs[eq_names[0]])
    assert mats[0][0]=={RADIUS:1}
    for i,kind in enumerate(TYPES,1):
        frame="flow_"+kind+"_"
        mass_name="diameter_marginal_"+frame+"mass"
        energy_name="diameter_marginal_"+frame+"energy"
        eq_names.extend((mass_name,energy_name))
        add(0,i,-1,eqs[mass_name]);add(i,0,-1,eqs[mass_name])
        add(i,i,-1,eqs[mass_name]);add(i,i,1,eqs[energy_name])
        assert mats[0][i]==mats[i][0]=={frame+"mass":1}
        assert mats[i][i]=={frame+"mass":1,frame+"energy":-1}
    assert not mats[1][2] and not mats[2][1]
    return mats,sources,eq_names


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog with --parent-lock")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT)); sys.set_int_max_str_digits(300000)
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    out=(ROOT/args.out).resolve()
    assert out.parent==ROOT/"results" and not out.exists()
    from research.global_formulation import conic,solver_gate as gate
    hashes={}
    def bind(path):
        digest=gate.file_digest(path)
        hashes[str(path.relative_to(ROOT))]=digest
        return digest
    for folder in (FULL,PROJ):
        sha=bind(folder/"model.json")
        gate.check_registered_input(sha,folder/"registration/result.json")
        bind(folder/"registration/result.json")
    cert=read(FIXTURE/"result.json")
    assert cert["status"]=="EXACT_ORIGINAL_SDP_FEASIBLE" and not cert["failed"]
    assert cert["source_sha256"][str((PROJ/"model.json").relative_to(ROOT))]==hashes[str((PROJ/"model.json").relative_to(ROOT))]
    bind(FIXTURE/"result.json")
    file=FIXTURE/"original_point.exact.json"
    assert bind(file)==cert["original_point_sha256"]
    pt={k:Q(v) for k,v in read(file).items()}
    full=conic.read_model(FULL/"model.json")
    arrow,cones,eqs=force_arrow(full,conic)
    del full
    gc.collect()
    matrix=[[conic.value(f,pt) for f in row] for row in arrow]
    T,mD,mE=matrix[0];dD,dE=matrix[1][1],matrix[2][2]
    assert mD==pt["N_D9"] and mE==pt["N_A1"] and mD+mE==1
    assert dD==mD-pt["E_D9"] and dE==mE-pt["E_E8"]-pt["E_A1"]
    assert min(dD,dE)>0
    s=1024
    direction=[1,0,-s]
    form=conic.plus(*(conic.times(direction[i]*direction[j],arrow[i][j]) for i in range(3) for j in range(3)))
    price=conic.value(form,pt)
    floor=mD*mD/dD+mE*mE/dE
    assert price==T-2*s*mE+s*s*dE<0 and T*dE<mE*mE and T<floor
    new_T=Q(max(T,floor).__floor__()+1)
    assert new_T>max(T,floor)
    changed=dict(pt);changed[RADIUS]=new_T
    repaired=[[conic.value(f,changed) for f in row] for row in arrow]
    assert min(conic.psd_pivots(repaired))>0
    projection=conic.read_model(PROJ/"model.json")
    assert set(projection["variables"])==set(pt)
    assert not any(RADIUS in e for e in projection["equations"])
    occurrences=[]
    for block in projection["blocks"]:
        M=block["entries"]
        if not any(RADIUS in f for row in M for f in row):
            continue
        coefficient=[[f.get(RADIUS,Q(0)) for f in row] for row in M]
        pivots=conic.psd_pivots(coefficient)
        occurrences.append(dict(block=block["name"],coefficient=coefficient,exact_psd_pivots=pivots))
    assert occurrences
    cap=Q(100,1101)
    speed={}
    for kind,m,d,U in (("D9",mD,dD,2*pt["time_product_D9_0_0"]-mD),
                       ("E8_1",mE,dE,pt["time_product_A1_0_0"])):
        rsq=d/m
        slack=4*U*U-m*d
        speed[kind]=dict(mass=m,deficit=d,squared_speed_integral=U,constant_r_squared=rsq,
                         strict_cap=0<rsq<cap**2,speed_square_slack=slack,
                         pure_constant_radius_speed_compatible=U>=0 and 0<rsq<cap**2 and slack>=0)
    # The two pure-type radius laws realize T=floor, whereas any larger T is
    # merely admitted by the projected reciprocal Gram and the old projection.
    bind(Path(__file__).resolve())
    for n in ("compact_diameter_reciprocal.md","compact_diameter_pair.md"):
        bind(ROOT/"research/global_formulation"/n)
    conic.write_json(out,dict(status="EXACT_TYPED_RECIPROCAL_SDP_NONCOMPLETION_AND_RADIUS_REPAIR",
        input_point_sha256=cert["original_point_sha256"],source_sha256=hashes,
        source_psd_blocks=cones,source_original_equalities=eqs,arrow_affine=arrow,arrow_at_point=matrix,
        single_type_E_determinant=T*dE-mE*mE,negative_direction=direction,
        original_projected_coordinate_row=form,negative_slack=price,no_full_completion_with_fixed_T=True,
        denominator_floor_for_T=floor,repaired_T=new_T,repaired_arrow=repaired,
        projected_radius_occurrences=occurrences,repair_preserves_all_original_projected_cones=True,
        scalar_coordinates_other_than_T_unchanged=True,
        hypothetical_pure_type_radius_and_speed=speed,full_completion_after_freeing_T_verified=False,
        accepted_bounds_changed=False))
    print("Original typed reciprocal row",price,"raising only T to",new_T,"clears the obstruction.",
          "Pure-type speed controls",{k:v["pure_constant_radius_speed_compatible"] for k,v in speed.items()},flush=True)


if __name__=="__main__":
    main()
